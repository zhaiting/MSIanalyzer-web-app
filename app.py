# app.py
import io
import os
import json
import tempfile
import threading
import shutil
import subprocess
import sys
import base64
import html
import time
import zipfile
from pathlib import Path
from typing import BinaryIO, Dict, List, Optional, Tuple

import pandas as pd
import streamlit as st
from streamlit.runtime.scriptrunner import get_script_run_ctx


@st.cache_resource(show_spinner=False)
def import_lock():
    """One for all visitors, so that two of them do not load the modules at the same time."""
    return threading.Lock()


# After an update of the website, the server goes on running. It reads the new app.py, but can still have the old modules in its memory.
# So the modules are loaded again if one of their files has changed.
with import_lock():
    changed = {name: Path(__file__).resolve().with_name(f"{name}.py").stat().st_mtime_ns for name in ("closed_pages", "look", "emast_page")}
    if any(getattr(sys.modules.get(name), "file_time", None) != saved for name, saved in changed.items()):
        for name in changed:
            sys.modules.pop(name, None)
    import closed_pages
    import look
    from emast_page import EXAMPLE_ONE, EXAMPLE_PAIR, MSI_PART, current_run, emast_page, end_measurement, open_example, plain
    for name, saved in changed.items():
        sys.modules[name].file_time = saved


# -------------------------------------------------------------------
# 1. Marker definitions
# -------------------------------------------------------------------
MARKERS: Dict[str, Dict[str, str]] = {
    "BAT25": {
        "seq1": "TCGCCTCCAAGAATGTAA",
        "seq2": "ACTATGGCTCTAAAATGCTCTGT",
        "motif": "T",
    },
    "BAT26": {
        "seq1": "TGACTACTTTTGACTTCAGCC",
        "seq2": "AACCATTCAACATTTTTAACC",
        "motif": "A",
    },
    "D2S123": {
        "seq1": "AAACAGGATGCCTGCCTTTA",
        "seq2": "GGACTTTCCACCTATGGGAC",
        "motif": "AC",
    },
    "D5S346": {
        "seq1": "ACTCACTCTAGTGATAAATCGGG",
        "seq2": "AGCAGATAAGACAGTATTACTAGTT",
        "motif": "CA",
    },
    "D17S250": {
        "seq1": "GGAAGAATCAAATAGACAAT",
        "seq2": "GCTGGCCATATATATATTTAAACC",
        "motif": "AC",
    },
}


# -------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------
def infer_stub_from_filename(filename: str) -> str:
    """
    Infer a 'stub' ID from a FASTQ filename, e.g.
    BVSBWG_3_500x.fastq.gz -> BVSBWG_3
    """
    base = os.path.basename(filename)

    # Strip common FASTQ extensions
    for ext in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break

    parts = base.split("_")
    if len(parts) > 1:
        return "_".join(parts[:-1])
    return base


def infer_stub(filename: str, reads: BinaryIO) -> str:
    """
    The sample that a FASTQ file belongs to. MSIanalyzer takes it from the read names, so the page does the same: the reads
    0_BVSBWG_3, 1_BVSBWG_3, ... belong to BVSBWG_3. The file name decides only if the reads do not name one single sample.
    """
    stub = infer_stub_from_filename(filename)
    samples = set()
    for i, line in enumerate(reads):
        if i % 4 or not line.strip():
            continue
        if not line.startswith(b"@"):
            return stub
        read = (line[1:].split() or [b""])[0].decode("utf-8", "replace")
        sample = read.split("_", 1)[1] if "_" in read else read
        if sample == stub:
            return stub
        samples.add(sample)
    return samples.pop() if len(samples) == 1 and "" not in samples else stub


def stub_of_path(path: str) -> str:
    with open(path, "rb") as reads:
        return infer_stub(path, reads)


def stub_of_upload(file) -> str:
    """Looked up once per file."""
    known = st.session_state.setdefault("msi_stubs", {})
    if file.file_id not in known:
        known[file.file_id] = infer_stub(file.name, io.BytesIO(file.getvalue()))
    return known[file.file_id]


def parse_group_map_text(text: str) -> Dict[str, str]:
    """
    Parse mapping like:

        BVSBWG_3 = Sample1
        BVSBWG_5 = Sample2

    into {"BVSBWG_3": "Sample1", "BVSBWG_5": "Sample2"}.
    """
    mapping: Dict[str, str] = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if "=" in line:
            stub, name = line.split("=", 1)
            stub = stub.strip()
            name = name.strip()
            if stub and name:
                mapping[stub] = name
    return mapping


def build_runtime_config(
    marker: str,
    fastq_paths: List[str],
    min_similarity: float,
    anchor_units: int,
    user_group_map_text: str,
) -> Dict:
    """
    Build the marker JSON config in memory based on:
    - selected marker
    - uploaded FASTQ files
    - numeric parameters
    - optional user-specified group_map
    """
    if marker not in MARKERS:
        raise ValueError(f"Marker '{marker}' is not defined in MARKERS dict.")

    marker_def = MARKERS[marker]

    # Parse optional user-specified mapping text
    user_map = parse_group_map_text(user_group_map_text or "")

    # Build group_map based on the samples in the read names
    group_map: Dict[str, str] = {}
    for fq in fastq_paths:
        stub = stub_of_path(fq)
        sample_name = user_map.get(stub, stub)
        group_map[stub] = sample_name

    cfg = {
        "markers": {
            marker: {
                "seq1": marker_def["seq1"],
                "seq2": marker_def["seq2"],
                "motif": marker_def["motif"],
                "group_map": group_map,
                "fastq_files": fastq_paths,
            }
        },
        "min_similarity": float(min_similarity),
        "anchor_units": int(anchor_units),
        "fastq_files": fastq_paths,
    }

    return cfg


def page_state() -> Dict:
    """
    What the MSI page remembers. A click ends the script that is still running at its next use of st.session_state. So everything is
    in one dict: functions get it once and then change it without interruption.
    """
    if "msi" not in st.session_state:
        st.session_state["msi"] = {
            "results": None,        # the last run, see new_run()
            "own": None,            # results of the user that the example has set aside
            "view": "input",        # or "results"
            "field": 0,             # number of the upload field, see upload_key()
            "cleared": False,       # see forget_downloads()
        }
    return st.session_state["msi"]


def new_run(marker: str, belongs_to: str, fastq_files, settings: Dict) -> Dict:
    """
    A run that has not started yet, with a new temporary folder. run_msianalyzer_once() fills in the results. belongs_to: the input as
    text.
    """
    return {
        "folder": tempfile.mkdtemp(prefix="msianalyzer_"),
        "lock": threading.Lock(),   # so that the folder is not deleted while its files are being packed for the download
        "deleted": False,
        "waiting": {"fastq_files": fastq_files, **settings},        # for run_msianalyzer_once()
        "running": True,
        "problem": "The run did not finish. Please run the analysis again.",
        "stdout": "",
        "stderr": "",
        "returncode": None,
        "files": [],
        "fastq_paths": [],          # full paths for pileup
        "marker": marker,
        "command": "",
        "names": {},
        "stubs": [],
        "input": belongs_to,
        "uploads": [f.file_id for f in fastq_files if hasattr(f, "file_id")],       # the files of the example have none
    }


def delete_run(res: Dict):
    """Delete the folder of a run from the server, with the reads and the results in it."""
    res["deleted"] = True           # if MSIanalyzer is still running, it can write new files. They are deleted when it ends
    with res["lock"]:
        shutil.rmtree(res["folder"], ignore_errors=True)


def delete_all_runs(state: Dict, emast: Dict):
    """For a page that was closed. emast: see current_run() in emast_page.py"""
    end_measurement(emast)
    runs = [res for res in (state["results"], state["own"]) if res]
    state.update(results=None, own=None, view="input")
    for res in runs:
        delete_run(res)


def upload_key(state: Dict) -> str:
    """The key of the upload field. Streamlit has no command that empties the field, but a field with a new key is empty."""
    return f"msi_files_{state['field']}"


def clear_results(folder: str):
    """
    Clear a run: delete its results and its reads from the server, also in the upload field. Results of the user that the example had
    set aside come back. folder: the run that the button belongs to. The second click of a double click finds another run or none.
    """
    state, session = page_state(), get_script_run_ctx()
    uploads = st.session_state.get(upload_key(state)) or []
    res = state["results"]
    if not res or res["folder"] != folder:
        return
    state.update(results=state["own"], own=None, view="input", cleared=True)
    if {f.file_id for f in uploads} & set(res["uploads"]):
        state["field"] += 1
        for f in uploads:
            session.uploaded_file_mgr.remove_file(session_id=session.session_id, file_id=f.file_id)
    delete_run(res)


@st.fragment(run_every=5)
def forget_downloads(since: float):
    """
    After "Clear results". Streamlit keeps a file that was downloaded in its memory until the script has ended twice. So run the page
    again after 5 seconds, when the browser has fetched a download that was clicked just before. A click does the same, and then the
    page does not call this function any more. since: when the page was run after "Clear results".
    """
    if time.monotonic() - since > 3:        # not the first call, which is part of that run
        st.rerun()


def back_to_input(folder: str):
    """Show the input again. Results of the user that the example had set aside come back. folder: see clear_results()."""
    state = page_state()
    res = state["results"]
    if not res or res["folder"] != folder:
        return
    state["view"] = "input"
    if state["own"]:
        state.update(results=state["own"], own=None)
        delete_run(res)


def show_results():
    page_state()["view"] = "results"


# The example of MSIanalyzer (examples/example_marker.json): two files of BAT25, with the settings that the page starts with
MSI_EXAMPLE = {
    "marker": "BAT25",
    "belongs_to": "example",
    "settings": {
        "min_similarity": 0.85,
        "anchor_units": 3,
        "run_tests": False,
        "skip_variant_summary": False,
        "threads": 4,
        "group_map_text": "BVSBWG_3 = Sample1\nBVSBWG_5 = Sample2",
    },
}


def example_files() -> List[io.BytesIO]:
    """The reads of the example, like uploaded files."""
    files = []
    for path in sorted((Path(__file__).resolve().parent / "msi_example").glob("*.fastq")):
        files.append(io.BytesIO(path.read_bytes()))
        files[-1].name = path.name
    return files


def open_msi_example():
    """Show the MSI example and run it. Results of the user are set aside until they go back to the input."""
    state = page_state()
    last = state["results"]
    if not last or last["input"] != MSI_EXAMPLE["belongs_to"]:
        state.update(results=new_run(fastq_files=example_files(), **MSI_EXAMPLE), own=last)
    state["view"] = "results"


def embed_figure(path: str, caption: str):
    """
    Show a figure as part of the page. st.image() sends it as a separate file, and Streamlit Community Cloud answered these
    requests with an error (December 2026).
    """
    kind = {".svg": "svg+xml", ".png": "png"}.get(Path(path).suffix.lower(), "jpeg")
    try:
        data = base64.b64encode(Path(path).read_bytes()).decode("ascii")
    except OSError:
        return
    st.markdown(f'<img src="data:image/{kind};base64,{data}" alt="{html.escape(caption)}" />', unsafe_allow_html=True)


# Local hg38 reference directory, vendored into this repo
EXAMPLES_HG38_DIR = Path(__file__).resolve().parent / "hg38"


def get_reference_for_marker(marker: str) -> str:
    """
    Return the path to the reference FASTA for the given marker,
    by searching in the local hg38/ directory.
    """
    if not EXAMPLES_HG38_DIR.is_dir():
        raise FileNotFoundError(
            f"Reference directory not found: {EXAMPLES_HG38_DIR}. "
            "Make sure the hg38 folder is included in your repo."
        )

    marker_lower = marker.lower()

    for filename in os.listdir(EXAMPLES_HG38_DIR):
        if filename.lower().endswith((".fa", ".fasta")):
            if marker_lower in filename.lower():
                return str(EXAMPLES_HG38_DIR / filename)

    raise FileNotFoundError(
        f"No reference FASTA found in {EXAMPLES_HG38_DIR} for marker '{marker}'."
    )


# -------------------------------------------------------------------
# Core runner (does the heavy work once, stores in session_state)
# -------------------------------------------------------------------
def run_msianalyzer_once(
    res: Dict,
    fastq_files,
    min_similarity: float,
    anchor_units: int,
    run_tests: bool,
    skip_variant_summary: bool,
    threads: int,
    group_map_text: str,
):
    """
    Run MSIanalyzer in the folder of this run (see new_run) and store the results in `res`. No Streamlit command in here, so that the
    run is not lost when the user changes something on the page.
    """
    try:
        cmd = prepare_run(res, fastq_files, min_similarity, anchor_units, run_tests, skip_variant_summary, threads, group_map_text)
    except Exception as e:
        res["problem"] = f"The run could not be prepared: {plain(e)}"
        end_run(res, "running")
        return

    # 5) Run MSIanalyzer
    try:
        result = subprocess.run(
            cmd,
            cwd=res["folder"],
            capture_output=True,
            text=True,
            timeout=3600,  # 1 hour; adjust if needed
        )
    except FileNotFoundError:
        res["problem"] = "Failed to run `msianalyzer`. Make sure it is installed and in PATH (via `requirements.txt`)."
    except subprocess.TimeoutExpired:
        res["problem"] = "MSIanalyzer run timed out."
    else:
        # 6) Collect logs and files into the results
        res.update(
            stdout=result.stdout or "",
            stderr=result.stderr or "",
            returncode=result.returncode,
            files=files_in(res["folder"]),
            problem=error_text(result) if result.returncode else "",
        )
    finally:
        end_run(res, "running")


def end_run(res: Dict, which: str):
    """After MSIanalyzer has ended. which: "running" or "pileup_running"."""
    if res["deleted"]:
        delete_run(res)             # what it has written after the first deletion
    res[which] = False


def prepare_run(res: Dict, fastq_files, min_similarity: float, anchor_units: int, run_tests: bool, skip_variant_summary: bool,
                threads: int, group_map_text: str) -> List[str]:
    """Write the reads and the config into the folder of the run. Returns the command."""
    marker, tmpdir = res["marker"], res["folder"]

    # 1) Save FASTQs into a subfolder
    fastq_dir = os.path.join(tmpdir, "fastq")
    os.makedirs(fastq_dir, exist_ok=True)

    fastq_paths: List[str] = []
    for fobj in fastq_files:
        fq_path = os.path.join(fastq_dir, os.path.basename(fobj.name))
        with open(fq_path, "wb") as fh:
            fh.write(fobj.read())
        fastq_paths.append(fq_path)

    if not fastq_paths:
        raise ValueError("No FASTQ files were saved. Please re-upload your FASTQ files.")

    # 2) Build runtime config in memory
    cfg = build_runtime_config(
        marker=marker,
        fastq_paths=fastq_paths,
        min_similarity=min_similarity,
        anchor_units=anchor_units,
        user_group_map_text=group_map_text,
    )

    # 3) Write config to JSON in temp dir
    manifest_path = os.path.join(tmpdir, "manifest_runtime.json")
    with open(manifest_path, "w") as f:
        json.dump(cfg, f, indent=2)

    # 4) Build command
    cmd = ["msianalyzer", "run-marker", marker, manifest_path]
    if run_tests:
        cmd.append("--run-tests")
    if skip_variant_summary:
        cmd.append("--skip-variant-summary")
    if threads and threads > 1:
        cmd.extend(["--threads", str(threads)])

    res.update(
        fastq_paths=fastq_paths,
        command=" ".join(cmd),
        names=cfg["markers"][marker]["group_map"],
        stubs=[stub_of_path(path) for path in fastq_paths],
    )
    return cmd


def files_in(tmpdir: str) -> List[Dict[str, str]]:
    files_info = []
    for root, dirs, files in os.walk(tmpdir):
        rel_root = os.path.relpath(root, tmpdir)
        for name in files:
            path = os.path.join(root, name)
            relpath = os.path.join(rel_root, name) if rel_root != "." else name
            files_info.append(
                {
                    "path": path,
                    "relpath": relpath,
                    "name": name,
                }
            )
    return files_info


def error_text(result: subprocess.CompletedProcess) -> str:
    """What MSIanalyzer said about the error."""
    said = [line.strip().lstrip("❌ ").replace('"group_map" gives the label', 'the field "Sample names" gives the name')
            .replace("its own label", "its own name")
            for line in (result.stderr or "").splitlines() if line.strip().startswith("❌")]
    return " ".join([*map(plain, said), f"MSIanalyzer exited with non-zero code: {result.returncode}. The details are in the log below."])


def run_pileup(res: Dict, fastq_path: str):
    """
    Run the `msianalyzer pileup` command for the given FASTQ and reference.
    Uses the folder of the main analysis and updates its results.
    """

    tmpdir = res["folder"]
    if not os.path.isdir(tmpdir):
        st.error("No working directory found. Please run the main analysis first.")
        return

    try:
        # Use the marker stored with the results (in case user changed marker in UI)
        ref_path = get_reference_for_marker(res["marker"])
    except FileNotFoundError as e:
        st.error(str(e))
        return

    if not os.path.isfile(fastq_path):
        st.error(f"FASTQ file not found on disk for pileup: {fastq_path}")
        return

    # Build the pileup command
    cmd = ["msianalyzer", "pileup", fastq_path, ref_path]

    # Execute the pileup. The result goes into `res` without any Streamlit command, so it is not lost when the user opens another part
    res["pileup_running"] = True
    try:
        result = subprocess.run(
            cmd,
            cwd=tmpdir,
            capture_output=True,
            text=True,
            timeout=1800,
        )
    except FileNotFoundError:
        st.error("Failed to run `msianalyzer pileup`. Make sure it’s installed in PATH.")
        return
    except subprocess.TimeoutExpired:
        st.error("Pileup command timed out.")
        return
    finally:
        end_run(res, "pileup_running")

    res["pileup"] = {
        "fastq": os.path.basename(fastq_path),
        "command": " ".join(cmd),
        "stdout": result.stdout or "",
        "stderr": result.stderr or "",
        "returncode": result.returncode,
    }

    # Update the files list in results, so that the new files can be downloaded, too
    res["files"] = files_in(tmpdir)


# -------------------------------------------------------------------
# Results (no heavy work)
# -------------------------------------------------------------------
FIGURES = (".png", ".jpg", ".jpeg", ".svg")
TABLES = (".csv", ".tsv")

# what a table has in its name, its title on the page
TITLES = (("genotype_", "Genotypes"), ("summary_", "Reads per repeat length"), ("_dm_stats_", "Tests of the variant signatures"),
          ("variant_signatures_", "Reads per variant signature"), ("hierarchical_tests", "Tests"))

# title of the tab, what its files have in their name
SECTIONS = (
    ("Repeat lengths", ("repeat_units_bar", "genotype_", "summary_")),
    ("Interruptions", ("repeat_interruptions",)),
    ("Variant signatures", ("variant_signature",)),
    ("Tests", ("hierarchical_tests", "proportion_diff")),
)

# group, what the file has in its name, what is in it
FILES = (
    ("Figures", "_bar.svg", "Reads per repeat length"),
    ("Figures", "proportion_diff.svg", "Difference between the groups"),
    ("Figures", "repeat_interruptions.png", "Interruptions inside the repeat"),
    ("Figures", "variant_signature_summary.png", "Variant signatures per sample"),
    ("Figures", ".svg", "Figure"),
    ("Figures", ".png", "Figure"),
    ("Tables", "genotype_", "Genotype of every sample"),
    ("Tables", "summary_", "Reads per repeat length"),
    ("Tables", "_dm_stats_", "Tests of the variant signatures"),
    ("Tables", "variant_signatures_", "Reads per variant signature"),
    ("Tables", "hierarchical_tests", "Tests"),
    ("Tables", ".csv", "Table"),
    ("Reads", ".feather", "One line per read, for R or Python"),
    ("Pileup", "aln", "Figure or alignment of the pileup"),
    ("Input", "manifest_runtime.json", "Marker, settings and files of this run"),
    ("Input", ".f", "Your reads"),
    ("Other files", "", ""),
)


def is_pileup(finfo: Dict) -> bool:
    return finfo["relpath"].startswith("pileup_tmp")


def files_of_run(res: Dict, words: Tuple[str, ...]) -> List[Dict]:
    """Files that MSIanalyzer wrote, in the order of the words in their names."""
    files = sorted((f for f in res["files"] if not is_pileup(f) and f["path"] not in res["fastq_paths"]), key=lambda f: f["name"])
    return [f for word in words for f in files if word in f["name"]]


def show_figure(finfo: Dict):
    """A figure as MSIanalyzer made it."""
    embed_figure(finfo["path"], caption=finfo["name"])


def read_table(finfo: Dict) -> Optional[pd.DataFrame]:
    """A table as MSIanalyzer wrote it."""
    tab = "\t" if finfo["name"].endswith(".tsv") else ","
    two_titles = "_dm_stats_" in finfo["name"]                          # this one has two title lines
    try:
        data = pd.read_csv(finfo["path"], sep=tab, header=[0, 1] if two_titles else 0, keep_default_na=False, na_values=[""],
                           dtype=None if two_titles else {"group_id": str, "KO": str, "WT": str})     # names such as 01 and NA
    except (OSError, ValueError):
        return None
    if two_titles:
        data.columns = [" · ".join(str(part) for part in column) for column in data.columns]
    return data


def genotypes(res: Dict) -> List[Tuple[str, str, str]]:
    """What MSIanalyzer wrote to its genotype table, in words: (sample name, repeat units, number of reads)."""
    table = next((read_table(f) for f in files_of_run(res, ("genotype_",)) if f["name"].endswith(".tsv")), None)
    if table is None or not {"group_id", "n_reads", *(f"allele{i}_{what}" for i in (1, 2) for what in ("units", "support"))} <= set(table):
        return []
    found = []
    for row in table.to_dict("records"):
        alleles = [(f"{row[f'allele{i}_units']:.0f}", f"{row[f'allele{i}_support']:.0f}") for i in (1, 2)
                   if pd.notna(row[f"allele{i}_units"])]
        name = str(res["names"].get(str(row["group_id"]), row["group_id"]))
        units = f"{' and '.join(u for u, _ in alleles)} repeat units" if alleles else "no genotype"
        reads = f"seen in {' and '.join(n for _, n in alleles)} of " if alleles else ""
        reads += f"{row['n_reads']} usable reads"
        found.append((name, units, reads))
    return found


def headline(res: Dict) -> str:
    """The genotypes in one sentence."""
    found, count = genotypes(res), len(res["names"])
    if not has_results(res):
        return f"{res['marker']}: no results"
    if not 1 <= len(found) <= 4:
        return f"{res['marker']}: {count} sample{'' if count == 1 else 's'} analyzed."
    return f"{res['marker']}: {', '.join(f'{units} in {name}' for name, units, _ in found)}."


def has_results(res: Dict) -> bool:
    """Whether MSIanalyzer wrote more than what it was given: the reads and the config file."""
    return any(f["path"] not in res["fastq_paths"] and f["name"] != "manifest_runtime.json" and not is_pileup(f) for f in res["files"])


CHECK_NAMES = (
    "Check that the reads belong to this marker. Check also the read names: all reads of a sample need the same name after the first "
    "`_`, for example `0_BVSBWG_3`, `1_BVSBWG_3` and so on.")


def show_remarks(res: Dict):
    """The warnings of MSIanalyzer from its log, and the samples that are missing in its genotype table."""
    if not has_results(res):
        st.warning(f"MSIanalyzer finished, but it wrote no tables and no figures. This happens when no read could be used. {CHECK_NAMES}")
        return                                                          # the log is open in this case
    found = genotypes(res)
    missing = [str(name) for name in dict.fromkeys(res["names"].values()) if name not in {n for n, _, _ in found}] if found else []
    said = [line.strip().lstrip("⚠️ ") for line in res["stdout"].splitlines() if line.strip().startswith("⚠")]
    if missing or said:
        st.warning("\n".join([*([f"- **No genotype for {plain(', '.join(missing))}**, because no read could be used. {CHECK_NAMES}"]
                                if missing else []), *(f"- MSIanalyzer: {plain(line)}" for line in dict.fromkeys(said))]))


def zip_of(res: Dict) -> bytes:
    archive = io.BytesIO()
    with res["lock"], zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
        if res["deleted"]:
            raise FileNotFoundError("These results were deleted.")
        for finfo in res["files"]:
            if finfo["path"] not in res["fastq_paths"] and os.path.isfile(finfo["path"]):
                z.write(finfo["path"], f"{res['marker']}_results/{finfo['relpath']}")
    return archive.getvalue()


def show_downloads(res: Dict):
    """Everything in one file, except the uploaded reads."""
    st.download_button(
        "Download all results (.zip)",
        data=lambda: zip_of(res),
        file_name=f"{res['marker']}_results.zip",
        mime="application/zip",
        key="msi_zip",
        type="secondary" if res["problem"] else "primary",
        icon=":material/download:",
        help="All tables and figures of this run, without your reads.",
    )


def show_files(res: Dict):
    """Every file with a download button, sorted by kind."""
    def place(finfo: Dict) -> int:
        name = "aln" if is_pileup(finfo) else ".fastq" if finfo["path"] in res["fastq_paths"] else finfo["name"]
        return next(i for i, (_, word, _) in enumerate(FILES) if word in name)

    def content(path: str) -> bytes:
        with open(path, "rb") as fh:
            return fh.read()

    group = ""
    for finfo in sorted((f for f in res["files"] if os.path.isfile(f["path"])), key=lambda f: (place(f), f["relpath"])):
        title, _, about = FILES[place(finfo)]
        if title != group:
            group = title
            st.markdown(f"**{title}**")
        look.file_row(plain(finfo["name"]), about, os.path.getsize(finfo["path"]), lambda path=finfo["path"]: content(path),
                      key=finfo["path"], file_name=finfo["relpath"])


def table_title(name: str) -> str:
    return next((title for word, title in TITLES if word in name), "Table")


def show_section(res: Dict, words: Tuple[str, ...]):
    files = files_of_run(res, words)
    figures = [f for f in files if f["name"].lower().endswith(FIGURES)]
    found = genotypes(res) if "genotype_" in words else []
    left, right = st.columns([3, 2], gap="large", vertical_alignment="center" if len(found) <= 4 else "top") if found and figures else (
        st.container(), st.container())
    with left:
        for finfo in figures:
            with st.container(key=f"figure_{finfo['name']}"):
                show_figure(finfo)
    with right:
        for name, units, reads in found:
            st.markdown(f"**{plain(name)}**  \n{units}, {reads}")
    for finfo in files:
        if finfo["name"].endswith(TABLES):
            data = read_table(finfo)
            if data is None:
                continue
            if finfo["name"].startswith("genotype_"):
                st.markdown(f"**{table_title(finfo['name'])}** :gray[{plain(finfo['name'])}]")
                st.dataframe(data, hide_index=True, placeholder="")
            else:
                with st.expander(f"{table_title(finfo['name'])} :gray[({plain(finfo['name'])})]"):
                    st.dataframe(data, hide_index=True, placeholder="")


def show_pileup(res: Dict):
    fastq_paths = res["fastq_paths"]
    fastq_basenames = [os.path.basename(p) for p in fastq_paths]

    with st.container(horizontal=True, vertical_alignment="bottom"):
        pileup_fastq = st.selectbox(
            "Select a FASTQ file to generate pileup",
            options=fastq_basenames,
            key="msi_pileup_file",
            width=360,
        )
        clicked = st.button("Generate pileup plot", key="msi_pileup")

    if clicked:
        try:
            idx = fastq_basenames.index(pileup_fastq)
            fq_full_path = fastq_paths[idx]
        except (ValueError, IndexError):
            st.error("Selected FASTQ not found. Please rerun the analysis.")
        else:
            with st.spinner("Running `msianalyzer pileup`..."):
                run_pileup(res, fastq_path=fq_full_path)
    elif res.get("pileup_running"):                 # started before something on the page was changed
        with st.spinner("Running `msianalyzer pileup`..."):
            while res["pileup_running"]:
                time.sleep(0.3)

    pileup = res.get("pileup")
    if not pileup:
        return
    if pileup["returncode"] != 0:
        st.error(f"`msianalyzer pileup` exited with code {pileup['returncode']}. The details are in the log below.")
    else:
        st.markdown(f"**Pileup of {plain(pileup['fastq'])}**")
        for finfo in res["files"]:
            if is_pileup(finfo) and finfo["name"].lower().endswith(FIGURES):
                with st.container(key=f"figure_pileup_{finfo['name']}"):
                    show_figure(finfo)
    with st.expander("Log of the pileup"):
        show_log(pileup)


def show_log(run: Dict):
    st.markdown("**Command**")
    st.code(run["command"], language=None, wrap_lines=True)
    st.markdown("**Messages (stdout)**")
    st.code(run["stdout"] or "(no stdout)", language=None, wrap_lines=True)
    st.markdown("**Warnings and errors (stderr)**")
    st.code(run["stderr"] or "(no stderr)", language=None, wrap_lines=True)


def render_results(res: Dict, changed: bool):
    """Render figures, tables, files and logs."""
    if changed:
        st.info("You changed the input after this run. What you see here still belongs to the earlier input.",
                icon=":material/history:")
    if res["problem"]:
        st.header("MSIanalyzer stopped with an error", anchor=False)
        st.error(res["problem"])
    else:
        st.header(plain(headline(res)), anchor=False)
        show_remarks(res)

    sections = [s for s in SECTIONS if files_of_run(res, s[1])]
    known = [f["path"] for s in sections for f in files_of_run(res, s[1])]
    other = [f for f in res["files"] if f["name"].lower().endswith(FIGURES) and f["path"] not in known and not is_pileup(f)]
    titles = [title for title, _ in sections] + (["Other figures"] if other else []) + ["Pileup"]
    tabs = st.tabs(titles, key="msi_tabs")
    for tab, (_, words) in zip(tabs, sections):
        with tab:
            show_section(res, words)
    if other:
        with tabs[-2]:
            show_section({**res, "files": other}, tuple(f["name"] for f in other))
    with tabs[-1]:
        show_pileup(res)

    st.subheader("Files and log", anchor=False)
    with st.expander("Download single files"):
        show_files(res)
    with st.expander("Log", expanded=bool(res["problem"]) or not has_results(res)):
        show_log(res)


# -------------------------------------------------------------------
# MSI page
# -------------------------------------------------------------------
@st.cache_data
def reference_sequence(marker: str) -> str:
    with open(get_reference_for_marker(marker), encoding="utf-8") as fh:
        return fh.read()


def draw_marker(marker: str):
    """The PCR product of the marker, for orientation. It is not used in the analysis."""
    try:
        product = look.product({**MARKERS[marker], "reference_seq": reference_sequence(marker)})
    except OSError:
        product = None
    if product:
        st.html(look.picture(product, f"{MARKERS[marker]['motif']} repeat"))
        st.caption("Drawn to scale from the human genome (hg38), not from your reads.")


def with_name(stub: str, names: Dict[str, str]) -> str:
    """The name from the reads and, if there is one, the name that the user gave."""
    return stub if names.get(stub, stub) == stub else f"{stub} = {names[stub]}"


def read_status(file) -> look.Status:
    """Like look.read_status, but MSIanalyzer reads only unzipped files for these markers."""
    if file.getvalue()[:2] == b"\x1f\x8b":
        return look.Status("zipped file, please unzip it first", bad=True)
    return look.read_status(file)


def to_check(fastq_files, group_map_text: str) -> List[str]:
    """What looks wrong with the files and names. Only a hint: the run can always be started."""
    status = [(f.name, read_status(f)) for f in fastq_files]
    wrong = [f"{name}: {s.text}" for name, s in status if s.bad]
    files = [f.name for f in fastq_files]
    wrong += [f"{files.count(name)} files are called {name}. Only the last one is used. Give every file its own name"
              for name in dict.fromkeys(files) if files.count(name) > 1]
    names = parse_group_map_text(group_map_text or "")
    samples = [names.get(stub, stub) for stub in dict.fromkeys(stub_of_upload(f) for f in fastq_files)]
    wrong += [f"two samples have the name {name}" for name in dict.fromkeys(samples) if samples.count(name) > 1]
    return [plain(text) for text in wrong]


def list_samples(fastq_files, group_map_text: str):
    """The uploaded files, with the sample names that the run will use."""
    names = parse_group_map_text(group_map_text or "")
    samples: Dict[str, List[Tuple[str, look.Status]]] = {}
    for f in fastq_files:
        stub = stub_of_upload(f)
        samples.setdefault(with_name(stub, names), []).append((plain(f.name), read_status(f)))
    for name, files in samples.items():
        look.sample_line(plain(name), files, short=len(samples) > 3)
    unused = sorted(set(names) - {stub_of_upload(f) for f in fastq_files})
    if unused and fastq_files:
        st.caption(f"No file for these names: {plain(', '.join(unused))}")


def msi_page():
    state = page_state()

    bench = st.container(key="bench_msi")
    results_place = st.container(key="results_msi")
    inputs, side = bench.columns([3, 2], gap="medium")

    with inputs.container(border=True, key="card_msi_marker"):
        st.subheader("Marker", anchor=False, help="Marker name passed to `msianalyzer run-marker`.")
        marker = st.pills(
            "Marker",
            options=list(MARKERS.keys()),
            default=list(MARKERS.keys())[0],
            required=True,
            key="msi_marker",
            label_visibility="collapsed",
        )
        st.markdown("The five markers of the Bethesda panel, with repeat units of 1 or 2 bases. Measured with engine v1, the "
                    "published method.")

    with inputs.container(border=True, key="card_msi_reads"):
        st.subheader("Reads", anchor=False)
        st.caption(look.UPLOAD_NOTE)
        fastq_files = st.file_uploader(
            "Upload FASTQ file(s) for this marker",
            type=["fastq", "fq", "fastq.gz", "fq.gz"],
            accept_multiple_files=True,
            help="Nanopore reads of this marker. You can select multiple FASTQ files at once (e.g. multiple samples or replicates).",
            key=upload_key(state),
        )
        with st.expander("Sample names (optional)", type="compact"):
            st.markdown(
                "The name of a sample comes from its reads: `0_BVSBWG_3`, `1_BVSBWG_3` and so on belong to `BVSBWG_3`. To see "
                "another name in the figures, write one line per sample. The tables keep the name from the reads."
            )
            stubs = list(dict.fromkeys(stub_of_upload(f) for f in fastq_files or []))
            group_map_text = st.text_area(
                "Name from the reads = sample name",
                value="",
                height=100,
                placeholder="\n".join(f"{stub} = Sample{i}" for i, stub in enumerate(stubs or ["BVSBWG_3"], 1)),
                key="msi_names",
            )

    with inputs.expander("**Settings** (optional)"):
        st.markdown("Everything is already set. Most runs need no change.")
        left, right = st.columns(2)
        min_similarity = left.number_input(
            "Minimum similarity (`min_similarity`)",
            min_value=0.0,
            max_value=1.0,
            value=0.85,
            step=0.01,
            help="Similarity threshold for anchor-extension matching.",
        )
        anchor_units = right.number_input(
            "Anchor units (`anchor_units`)",
            min_value=1,
            max_value=20,
            value=3,
            step=1,
            help="Number of repeat units used as the anchor.",
        )
        threads = left.number_input(
            "Threads (`--threads`)",
            min_value=1,
            max_value=32,
            value=4,
            step=1,
            help="Number of threads to use for MSIanalyzer (if >1, `--threads` is used).",
        )
        run_tests = st.checkbox(
            "Run MSIanalyzer tests (`--run-tests`)",
            value=False,
            help="Statistical tests that compare every other sample with the first one. They need at least two samples. Adds "
                 "`--run-tests` to the command.",
        )
        skip_variant_summary = st.checkbox(
            "Skip variant summary (`--skip-variant-summary`)",
            value=False,
            help="If checked, `--skip-variant-summary` is added to the command.",
        )

    input_now = json.dumps([marker, min_similarity, anchor_units, threads, run_tests, skip_variant_summary, group_map_text,
                            [f.file_id for f in fastq_files or []]])

    with side.container(border=True, key="panel_msi"):
        st.subheader("Your run", anchor=False)
        st.markdown(f"**{marker}** · repeat unit {MARKERS[marker]['motif']}")
        draw_marker(marker)
        list_samples(fastq_files or [], group_map_text)
        now = {"min_similarity": (min_similarity, 0.85), "anchor_units": (anchor_units, 3), "threads": (threads, 4),
               "run-tests": (run_tests, False), "skip-variant-summary": (skip_variant_summary, False)}
        changed = [name for name, (value, usual) in now.items() if value != usual]
        if changed:
            st.markdown(f":material/tune: Changed settings: {plain(', '.join(changed))}")
        status_place = st.empty()
        with status_place.container():
            look.missing_line([] if fastq_files else ["at least one FASTQ file"], to_check(fastq_files or [], group_map_text),
                              "Ready to run")
        run_clicked = st.button("Run analysis", type="primary" if fastq_files else "secondary", key="msi_run", width="stretch")
        if run_clicked and not fastq_files:
            status_place.empty()
            st.error("Please upload at least one FASTQ file.")
        last = state["results"]
        if last and state["view"] == "input":
            st.button("Back to the running analysis" if last["running"] else "Show the last results", key="msi_show", width="stretch",
                      on_click=show_results)

    if run_clicked and fastq_files:
        settings = {"min_similarity": float(min_similarity), "anchor_units": int(anchor_units), "run_tests": run_tests,
                    "skip_variant_summary": skip_variant_summary, "threads": int(threads), "group_map_text": group_map_text}
        replaced = [old for old in (last, state["own"]) if old]
        state.update(results=new_run(marker, input_now, fastq_files, settings), own=None, view="results")
        for old in replaced:
            delete_run(old)
    res = state["results"]
    if not res or state["view"] == "input":
        return

    with results_place:
        look.results_instead_of("bench_msi")
        bar = st.container(horizontal=True, vertical_alignment="center")
        with bar:
            st.button("Back to the input", key="back_msi", icon=":material/arrow_back:", on_click=back_to_input, args=(res["folder"],))
            st.space("stretch")
            st.button("Clear results", key="msi_clear", type="tertiary", on_click=clear_results, args=(res["folder"],),
                      help="Deletes the results and the reads of this run from the server."
                           + (" The upload field is emptied, too." if res["uploads"] else ""))
        if res["running"]:
            with st.spinner(
                "Running MSIanalyzer... this may take a few minutes depending on input size."
            ):
                waiting = res.pop("waiting", None)
                if waiting:
                    run_msianalyzer_once(res, **waiting)
                while res["running"]:       # started before something on the page was changed
                    time.sleep(0.3)
                    page_state()            # after another click, the script ends here

        st.markdown(" · ".join([f"**{res['marker']}**"] + [
            f"{plain(with_name(stub, res['names']))}: {plain(os.path.basename(p))}" for stub, p in zip(res["stubs"], res["fastq_paths"])]))
        # Always render results if present (survive download button clicks)
        render_results(res, changed=res["input"] not in (input_now, MSI_EXAMPLE["belongs_to"]))
        if has_results(res) or any(is_pileup(f) for f in res["files"]):
            with bar:
                show_downloads(res)


# -------------------------------------------------------------------
# Main UI
# -------------------------------------------------------------------
PARTS = [MSI_PART, "**EMAST** and your own markers"]


# what the menu shows, and what a click opens: the part of the page and a function
EXAMPLES = {
    "MSI: two samples (BAT25)": (PARTS[0], open_msi_example),
    "EMAST: tumor and normal (D20S82)": (PARTS[1], lambda: open_example(EXAMPLE_PAIR)),
    "EMAST: one sample (D20S82)": (PARTS[1], lambda: open_example(EXAMPLE_ONE)),
}


def show_example():
    part, open_it = EXAMPLES[st.session_state["example"]]
    st.session_state["part"] = part
    open_it()


def main():
    st.set_page_config(page_title="MSIanalyzer Web App", page_icon=":material/straighten:", layout="wide")
    st.html(look.STYLE)
    state, emast = page_state(), current_run()
    closed_pages.watch(lambda: delete_all_runs(state, emast))

    with st.container(horizontal=True, horizontal_alignment="distribute", vertical_alignment="center", key="head"):
        with st.container(horizontal=True, vertical_alignment="center", width="content", key="name"):
            look.sign()
            st.title("MSIanalyzer", anchor=False, width="content")
        with st.container(horizontal=True, vertical_alignment="center", width="content", key="links"):
            st.menu_button("Examples", list(EXAMPLES), key="example", type="tertiary", on_click=show_example)
            st.markdown("[Help and questions](https://github.com/NagelLabHub/MSIanalyzer)", width="content")
    st.markdown("Measures the length of short DNA repeats in nanopore reads of PCR products. **Which markers did you amplify?**")

    msi_tab, emast_tab = st.tabs(PARTS, key="part", on_change="rerun")
    with emast_tab:             # first in the code, so that a long run on the MSI page does not hold it up
        try:
            emast_page()
        except Exception as error:      # an error here must not empty the MSI tab
            st.exception(error)
    with msi_tab:
        msi_page()
    if page_state()["cleared"]:
        page_state()["cleared"] = False
        forget_downloads(time.monotonic())


if __name__ == "__main__":
    main()

# emast_page.py
"""
The page for EMAST markers and markers that users describe themselves. It runs engine v2 of MSIanalyzer.

emast_marker.json and the folder emast/ are copies of the files in the folder examples/ of the MSIanalyzer repository.
"""
import gzip
import io
import json
import os
import re
import signal
import subprocess
import tempfile
import time
import traceback
import zipfile
import zlib
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional, Tuple

import pandas as pd
import streamlit as st

import look

HERE = Path(__file__).resolve().parent
GUIDE = "https://github.com/NagelLabHub/MSIanalyzer/blob/main/docs/EMAST_GUIDE.md"

LISTED, OWN, EXAMPLE = "EMAST marker from the list", "My own marker", "Example with synthetic reads"
SHORT = {LISTED: "EMAST marker", OWN: "My own marker", EXAMPLE: "Example"}
EXAMPLE_MARKER = "D20S82"
FILES = (                       # how a file name begins, and what is in the file
    (r"^lengths_.*\.png$", "Figure of all samples"), (r"^lengths_.*\.svg$", "The same figure, for editing or printing"),
    (r"^samples_", "One line per sample: reads, most common length, notes"), (r"^comparison_", "Each sample compared with the first one"),
    (r"^lengths_.*\.csv$", "Reads at every length"), (r"^reads_", "One line per read"),
    (r"^interruptions_", "Other bases inside the repeat"), (r"^run_parameters", "Settings and versions used"),
)
FASTQ_ENDING = re.compile(r"\.(fastq|fq)(\.gz)?$", re.IGNORECASE)
MSI_PART = "**MSI** (Bethesda panel)"          # the title of the other part of the page
EXAMPLE_FILES = {"Normal": "synthetic_normal_D20S82.fastq", "Tumor": "synthetic_tumor_D20S82.fastq"}
EXAMPLE_PAIR, EXAMPLE_ONE = "Tumor and normal", "One sample"
EXAMPLES = {EXAMPLE_PAIR: ("Normal", "Tumor"), EXAMPLE_ONE: ("Tumor",)}         # the samples of each example, the first one first
MAX_SAMPLES = 8
MAX_READS = 200_000             # per run. MSIanalyzer keeps the reads in memory (about 4 kB per read), and all users share the server
MAX_BYTES = 500_000_000         # per run, unpacked
MAX_SECONDS = 3600
THREADS = 2

# name, text, lowest value, highest value, normal value, help
SETTINGS = (
    ("anchor_len", "Bases of known sequence used on each side of the repeat (anchor_len)", 15, 40, 25,
     "A smaller value (18 or more) keeps more reads when a primer is close to the repeat."),
    ("max_edits", "Differences allowed in each of these two sequences (max_edits)", 0, 13, None,
     "Better left empty. With more differences, a sequence can fit inside the repeat, and the length is wrong."),
    ("min_read_q", "Drop reads with an average quality below this value (min_read_q)", 0, 50, 0, "0 keeps all reads."),
    ("max_tract_bp", "Drop results longer than this number of bases (max_tract_bp)", 1, None, None,
     "Normally set from the reference."),
    ("min_depth", "Mark samples with fewer measured reads as \"low depth\" (min_depth)", 0, None, 50, None),
    ("min_reads", "Mark lengths seen in fewer reads as \"low support\" (min_reads)", 0, None, 5, None),
)

DROPPED = {
    "dropped_empty": "Empty reads",
    "dropped_low_quality": "Quality below the value in the settings",
    "dropped_no_anchors": "Neither side of the repeat found (often reads of another marker)",
    "dropped_no_left_anchor": "Side of primer 1 not found",
    "dropped_no_right_anchor": "Side of primer 2 not found",
    "dropped_wrong_order": "The two sides in the wrong order",
    "dropped_multiple_copies": "More than one copy of the marker in the read",
    "dropped_too_long": "Repeat longer than the limit",
}


# What messages say about the config file, and the same in the words of this page
WORDS = (
    ('use engine v1: write "engine": "v1"', 'use the tab "MSI"'),
    ('Write a file name under "reference".', "Paste the sequence itself."),
    ('Add "reference" (a FASTA file with one sequence that contains both primers) or "reference_seq" (the sequence itself).',
     "Paste one sequence that contains both primers."),
    ('"repeat_region": [start, end]', "the two fields for its first and last base (repeat_region)"),
)

KEPT = ("emast_marker", "emast_example", "emast_number", "emast_own_", "emast_name_", "emast_set_")      # keys of the fields people fill in


class Marker(NamedTuple):
    name: str
    entry: dict                     # motif, seq1, seq2, reference_seq and maybe repeat_region, as in a config file
    settings: dict                  # recommended settings


# -------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------
def plain(text) -> str:
    """Text from users or files, so that Streamlit does not read any of its signs as formatting."""
    return re.sub(r"([\\`*_{}\[\]()#+\-.!|<>~$:])", r"\\\1", str(text))


@st.cache_data
def listed_markers() -> Dict[str, dict]:
    data = json.loads((HERE / "emast_marker.json").read_text(encoding="utf-8"))
    markers = {}
    for name, m in data["markers"].items():
        lines = (HERE / m["reference"]).read_text(encoding="utf-8").splitlines()
        entry = {key: m[key] for key in ("motif", "seq1", "seq2", "repeat_region")}
        entry["reference_seq"] = "".join(line.strip() for line in lines if not line.startswith(">"))
        markers[name] = {"entry": entry, "settings": {**data["settings"], **m["settings"]}, "note": m["note"],
                         "source": m["source"]}
    return markers


def listed_marker(name: str) -> Marker:
    m = listed_markers()[name]
    return Marker(name, m["entry"], m["settings"])


def safe_name(text: str, otherwise: str) -> str:
    """A name that can be part of a file name."""
    return re.sub(r"[^A-Za-z0-9.-]+", "_", text).strip("._-")[:60] or otherwise


def without_spaces(text: str) -> str:
    return "".join(text.split())


def for_this_page(message: str) -> str:
    for theirs, ours in WORDS:
        message = message.replace(theirs, ours)
    return re.sub(r' \(as an entry: "repeat_region": \[\d+, \d+\]\)', "", message)


def problems_in(output: str) -> List[str]:
    """The error messages of msianalyzer: from a line with ❌ to the next empty line."""
    problems: List[str] = []
    inside = False
    for line in (line.strip() for line in output.splitlines()):
        inside = bool(line) and (inside or line.startswith("❌")) and not line.startswith(("⚠️", "✅", "ℹ️"))
        if inside:
            problems.append(re.sub(r" Every read is listed in \S+$", "", for_this_page(re.sub(r"^(❌|-) *", "", line))))
    return problems


def warnings_in(output: str) -> List[str]:
    return [for_this_page(line.strip().lstrip("⚠️ ")) for line in output.splitlines() if line.strip().startswith("⚠️")]


def facts_in(output: str) -> List[str]:
    """What "msianalyzer check" found out about the marker."""
    starts = ("Repeat unit:", "Repeat in the reference:", "Primers:", "Place of the repeat:", "Anchor left", "Anchor right")
    return [for_this_page(line.strip()) for line in output.splitlines() if line.strip().startswith(starts)]


# -------------------------------------------------------------------
# Running MSIanalyzer
# -------------------------------------------------------------------
class Stopped(Exception):
    """The user started another run or cleared the results."""


def run_command(args: List[str], folder: str, run: dict) -> subprocess.CompletedProcess:
    process = subprocess.Popen(["msianalyzer", *args], cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding="utf-8",
                               errors="replace", env={**os.environ, "PYTHONIOENCODING": "utf-8"}, start_new_session=True)
    end = time.monotonic() + MAX_SECONDS
    while True:
        try:
            out, err = process.communicate(timeout=0.5)
            return subprocess.CompletedProcess(args, process.returncode, out, err)
        except subprocess.TimeoutExpired:
            if run["stop"] or time.monotonic() > end:
                _end(process)
                if run["stop"]:
                    raise Stopped from None
                raise


def _end(process: subprocess.Popen) -> None:
    """End msianalyzer and the processes it has started."""
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except (AttributeError, OSError):                   # Windows, or already ended
        process.kill()
    process.communicate()


def new_run(marker: Marker, files: Dict[str, List[str]], only_check: bool, own_choice: bool, belongs_to: str) -> dict:
    """The results of one run. It stays in the session state, so that a change on the page during the run does not lose it."""
    return {"marker": marker.name, "samples": files, "only_check": only_check, "own_choice": own_choice, "input": belongs_to,
            "running": True, "stop": False, "facts": [], "warnings": [], "read_warnings": [], "problems": [], "log": "", "files": {}}


def fill_run(run: dict, marker: Marker, samples: Dict[str, list], settings: dict) -> None:
    """Run MSIanalyzer and write everything into ``run``. No Streamlit commands here: they would end the run when the user changes
    something on the page."""
    try:
        _measure(run, marker, samples, settings)
    except Stopped:
        pass
    except FileNotFoundError:
        run["problems"] = ["MSIanalyzer is not installed on this server."]
    except subprocess.TimeoutExpired:
        run["problems"] = ["The run took longer than one hour and was stopped. Try again with fewer reads."]
    except Exception:
        run["problems"] = ["The run stopped with an unexpected error. The details are in the log below."]
        run["log"] += traceback.format_exc()
    finally:
        run["running"] = False


def _measure(run: dict, marker: Marker, samples: Dict[str, list], settings: dict) -> None:
    """
    Check the marker and, if it is fine, measure the reads. samples: {name: [(file name, content), ...]}.

    The files are written to a temporary folder, which is deleted at the end. The results are kept as bytes.
    """
    with tempfile.TemporaryDirectory(prefix="msianalyzer_emast_") as folder:
        paths: Dict[str, List[str]] = {}
        uploaded = {}                                       # {path in the temporary folder: name for messages}
        for number, (sample, files) in enumerate(samples.items(), 1):
            paths[sample] = []
            for i, (name, content) in enumerate(files, 1):
                ending = FASTQ_ENDING.search(name)[0]
                path = f"sample_{number}/{i}_{safe_name(name[:-len(ending)], 'reads')}{ending.lower()}"
                Path(folder, path).parent.mkdir(exist_ok=True)
                Path(folder, path).write_bytes(content)
                paths[sample].append(path)
                uploaded[path] = f"{name} ({sample})"

        def with_names(messages: List[str]) -> List[str]:
            for path, name in uploaded.items():
                messages = [message.replace(path, name) for message in messages]
            return messages

        entry = {"engine": "v2", **marker.entry, "samples": paths, "settings": {**marker.settings, **settings}}
        Path(folder, "config.json").write_text(json.dumps({"schema_version": 2, "markers": {marker.name: entry}}, indent=2),
                                               encoding="utf-8")
        check = run_command(["check", "config.json"], folder, run)
        run["log"] = check.stdout + check.stderr
        run["facts"], run["warnings"] = facts_in(check.stdout), warnings_in(check.stdout)
        run["problems"] = with_names(problems_in(check.stdout)) or _other_problem(check)
        if run["only_check"] or run["problems"]:
            return
        result = run_command(["run-marker", marker.name, "config.json", "--threads", str(THREADS)], folder, run)
        run["log"] = result.stdout + result.stderr
        run["read_warnings"] = with_names([w for w in warnings_in(result.stdout) if w not in run["warnings"]])
        run["files"] = {path.name: path.read_bytes() for path in sorted(Path(folder, "output").glob("*/*"))}
        if result.returncode:
            run["problems"] = with_names(problems_in(result.stderr)) or _other_problem(result)


def _other_problem(result: subprocess.CompletedProcess) -> List[str]:
    if not result.returncode:
        return []
    if "No such command" in result.stderr:
        return ["The installed version of MSIanalyzer does not have the EMAST engine yet. It needs version 2.0.0 or newer."]
    if result.returncode < 0 or result.returncode == 137:
        return ["The server stopped the run, probably because there was not enough memory. Try again with fewer reads."]
    return ["MSIanalyzer stopped with an unexpected error. The details are in the log below."]


# -------------------------------------------------------------------
# Input
# -------------------------------------------------------------------
def choose_marker(kind: str) -> Marker:
    if kind == EXAMPLE:
        st.session_state.setdefault("emast_example", EXAMPLE_PAIR)
        example = st.pills("Example", list(EXAMPLES), key="emast_example", required=True, label_visibility="collapsed")
        st.markdown(f"Computer-made reads of the marker {EXAMPLE_MARKER}, 300 per sample. Nothing to upload.")
        reads = {"Normal": "all molecules have a repeat of 96 bp.",
                 "Tumor": "50% of the molecules have 96 bp, 30% have 92 bp (one unit shorter) and 20% have 104 bp (two units longer)."}
        st.markdown("\n".join(f"- **{name}:** {reads[name]}" for name in EXAMPLES[example]))
        st.caption("The bars in the result are lower than these shares, because sequencing errors make some reads 1 or 2 bp shorter "
                   "or longer.")
        return listed_marker(EXAMPLE_MARKER)

    if kind == LISTED:
        st.session_state.setdefault("emast_marker", list(listed_markers())[0])
        name = st.pills("Marker", list(listed_markers()), key="emast_marker", required=True, label_visibility="collapsed")
        m = listed_markers()[name]
        st.markdown(plain(listed_note(m["note"])))
        with st.expander("Primers and reference", type="compact"):
            st.text(f"Repeat unit (motif): {m['entry']['motif']}\nPrimer 1 (seq1):     {m['entry']['seq1']}\n"
                    f"Primer 2 (seq2):     {m['entry']['seq2']}")
            st.caption(plain(m["source"]))
        return listed_marker(name)

    st.markdown("Describe your marker as it was ordered for the PCR. The names in brackets are the ones used in messages.")
    left, right = st.columns(2)
    name = left.text_input("Name of the marker", key="emast_own_name", placeholder="for example MyMarker")
    motif = right.text_input("Repeat unit, 2 to 6 bases (motif)", key="emast_own_motif", placeholder="for example AAAG")
    seq1 = left.text_input("Primer 1, 5' to 3' (seq1)", key="emast_own_seq1",
                           help="Only the part that binds the DNA. Leave out tails and barcodes.")
    seq2 = right.text_input("Primer 2, 5' to 3' (seq2)", key="emast_own_seq2",
                            help="Only the part that binds the DNA. Leave out tails and barcodes.")
    reference = st.text_area("Reference sequence of the PCR product, from primer to primer (reference_seq)",
                             key="emast_own_reference", height=100,
                             help="For example from the UCSC Genome Browser (In-Silico PCR). A title line that starts with "
                                  "\">\" is left out.")
    left, right = st.columns(2)
    start = left.number_input("First base of the repeat, optional (repeat_region, start)", min_value=1, value=None, step=1,
                              key="emast_own_start", placeholder="empty: found by the software",
                              help="Counted in the reference sequence above. Its first base is 1.")
    end = right.number_input("Last base of the repeat, optional (repeat_region, end)", min_value=1, value=None, step=1,
                             key="emast_own_end", placeholder="empty: found by the software")
    entry = {"motif": without_spaces(motif), "seq1": without_spaces(seq1), "seq2": without_spaces(seq2),
             "reference_seq": reference.replace("\ufeff", "").replace("\u200b", "").strip()}
    if start or end:
        entry["repeat_region"] = [int(start or 0), int(end or 0)]
    return Marker(safe_name(name, "my_marker"), entry, {})


def listed_note(note: str) -> str:
    """The note of a listed marker, in the words of this page."""
    note = re.sub(r"\bseq([12])\b", r"primer \1", note.replace("repeat_region covers", "The measured region covers"))
    return note.replace("anchor_len 18 keeps", "The setting anchor_len 18, already chosen for this marker, keeps")


def choose_samples() -> List[Tuple[str, list]]:
    """[(name, uploaded files), ...]"""
    st.caption(look.UPLOAD_NOTE)
    st.markdown(":material/straighten: **At least 50 measured reads** per sample are needed (200 for MYCL1), and more if only some of "
                "the reads have changed, as in most tumor samples.")
    with st.expander("More about the reads", type="compact"):
        st.markdown(
            f"""
            - **Reads:** nanopore reads that cover the whole PCR product, with the primers still in them. An average quality of Q20
              or better is recommended. A file may hold several markers: only the reads of the chosen marker are measured.
            - **How many:** at least 50 measured reads per sample (200 for MYCL1), and more if only some of the reads have changed.
              See [How many reads?]({GUIDE}#1-what-you-need)
            """
        )
    st.session_state.setdefault("emast_number", 2)
    left, right = st.columns([1, 2], vertical_alignment="bottom")
    number = left.number_input("Number of samples", min_value=1, max_value=MAX_SAMPLES, step=1, key="emast_number")
    right.markdown("The others are compared with the **first sample**. Usually it is the normal tissue.")
    rows = []
    for i in range(int(number)):
        left, right = st.columns([1, 2])
        st.session_state.setdefault(f"emast_name_{i}", ("Normal", "Tumor")[i] if i < 2 else f"Sample {i + 1}")
        name = left.text_input(f"Name of sample {i + 1}", key=f"emast_name_{i}")
        files = right.file_uploader(f"FASTQ file(s) of sample {i + 1}", type=["fastq", "fq", "gz"], accept_multiple_files=True,
                                    key=f"emast_files_{i}")
        rows.append((name.strip(), files or []))
    return rows


def marker_problems(marker: Marker) -> List[str]:
    """Only what MSIanalyzer cannot say in the words of this page. It checks everything else itself."""
    first, last = marker.entry.get("repeat_region", (1, 1))
    if not first or not last:
        return ["Give both the first and the last base of the repeat, or leave both empty."]
    if first > last:
        return [f"The first base of the repeat ({first}) comes after the last base ({last})."]
    return []


def sample_problems(rows: List[Tuple[str, list]]) -> List[str]:
    names = [name for name, _ in rows]
    problems = []
    if not all(names):
        problems.append("Give every sample a name.")
    twice = sorted({name for name in names if name and names.count(name) > 1})
    if twice:
        problems.append(f"Two samples have the same name: {', '.join(twice)}.")
    missing = [name or f"sample {i}" for i, (name, files) in enumerate(rows, 1) if not files]
    if missing:
        problems.append(f"Choose a FASTQ file for: {', '.join(missing)}. Or lower the number of samples.")
    files = [f for _, files in rows for f in files]
    problems += [f"{f.name} is not a FASTQ file: the name must end in .fastq, .fq, .fastq.gz or .fq.gz."
                 for f in files if not FASTQ_ENDING.search(f.name)]
    if not problems and too_large([f.getvalue() for f in files]):
        problems.append(f"These files are too large for the website. The limit for one run is {MAX_READS:,} reads or "
                        f"{MAX_BYTES // 1_000_000} MB, unpacked and for all samples together. A few hundred to a few thousand reads "
                        "per sample are enough. Use fewer reads, or run MSIanalyzer on your own computer.")
    return problems


def too_large(contents: List[bytes]) -> bool:
    lines = size = 0
    for content in contents:
        stream = gzip.GzipFile(fileobj=io.BytesIO(content)) if content[:2] == b"\x1f\x8b" else io.BytesIO(content)
        try:
            while True:
                chunk = stream.read(1 << 20)
                lines, size = lines + chunk.count(b"\n"), size + len(chunk)
                if lines > 4 * MAX_READS or size > MAX_BYTES:
                    return True
                if not chunk:
                    break
        except (OSError, EOFError, zlib.error):             # a damaged file: MSIanalyzer has a message for it
            pass
    return False


def settings_of(kind: str) -> str:
    """One set of settings per marker."""
    return {OWN: "own", EXAMPLE: "example"}.get(kind) or st.session_state["emast_marker"]


def choose_settings(marker: Marker, kind: str) -> dict:
    changed = {}
    whose = settings_of(kind)
    with st.expander("**Settings** (optional)"):
        st.markdown("Everything is already set. Change a setting only if a message suggests it. Empty fields use the recommended value. "
                    f"The names in brackets are the ones used in messages and in the [EMAST guide]({GUIDE}).")
        columns = st.columns(2)
        for i, (name, text, low, high, normal, help_text) in enumerate(SETTINGS):
            value = marker.settings.get(name, normal)
            changed[name] = columns[i % 2].number_input(
                text, min_value=low, max_value=high, value=None, step=1, help=help_text,
                placeholder="automatic" if value is None else f"automatic: {value}",
                key=f"emast_set_{whose}_{name}")
    return {name: value for name, value in changed.items() if value is not None}


# -------------------------------------------------------------------
# The panel "Your run"
# -------------------------------------------------------------------
def draw_marker(kind: str, marker: Marker, facts: List[str]) -> None:
    """The PCR product of the chosen marker. facts: what a check of this marker has found, or nothing."""
    place = re.search(r"bases (\d+)-(\d+) of your reference", " ".join(facts))
    p = look.product(marker.entry, place and (int(place[1]), int(place[2])))
    if p is None:
        st.html(look.empty_picture("The picture of your PCR product appears here when its sequence is filled in."))
        return
    motif = marker.entry["motif"].upper()
    st.html(look.picture(p, f"Repeat, {p.repeat[1] - p.repeat[0]} bp" if p.repeat else ""))
    text = ""
    if p.repeat:
        same = {motif[i:] + motif[:i] for i in range(len(motif))}
        text = f"Repeat: {look.structure(p)}" + ("" if p.unit in same else f" ({motif} on the other strand)") + ". "
    if kind != OWN:
        st.caption(text + "Drawn to scale from the human genome (hg38), not from your reads.")
        return
    lost = [f"primer {n}" for n in (1, 2) if n not in p.primers and marker.entry[f"seq{n}"]]
    text += "Drawn to scale from your sequence. " + ("" if facts else "This is only a preview: check the marker to be sure. ")
    if lost:
        text += f"Not found in the sequence as typed: {' and '.join(lost)}. "
    if motif and not p.repeat:
        text += "No repeat of this unit found. "
    st.caption(text)


def still_missing(kind: str, marker: Marker, rows: List[Tuple[str, list]], check_failed: bool) -> Tuple[List[str], List[str]]:
    """What is missing, and what looks wrong. Only a hint: the main button can always be used."""
    if kind == EXAMPLE:
        return [], []
    missing, wrong = [], []
    if kind == OWN:
        fields = (("motif", "repeat unit"), ("seq1", "primer 1"), ("seq2", "primer 2"), ("reference_seq", "reference sequence"))
        missing = [text for name, text in fields if not marker.entry[name]]
        if check_failed:
            wrong.append("the check of your marker found a problem")
        found = look.product(marker.entry)
        wrong += [f"primer {n} is not in the reference sequence as typed" for n in (1, 2)
                  if found and marker.entry[f"seq{n}"] and n not in found.primers]
    names = [name or f"sample {i}" for i, (name, _) in enumerate(rows, 1)]
    without = [name for name, (_, files) in zip(names, rows) if not files]
    if without:
        missing.append(f"FASTQ file for {', '.join(without)}")
    fewest = 200 if marker.name == "MYCL1" and kind == LISTED else 50
    for name, (_, files) in zip(names, rows):
        status = [look.read_status(f) for f in files]
        wrong += [f"{name}: {s.text}" for s in status if s.bad]
        reads = sum(s.reads for s in status)
        if files and not any(s.bad for s in status) and reads < fewest:
            wrong.append(f"{name} has fewer than {fewest} reads")
    return missing, wrong


def list_samples(kind: str, rows: List[Tuple[str, list]]) -> None:
    for i, (name, files) in enumerate(rows):
        if kind == EXAMPLE:
            path = HERE / "emast" / "synthetic" / EXAMPLE_FILES[name]
            shown = [(path.name, look.example_status(str(path)))]
        else:
            shown = [(plain(f.name), look.read_status(f)) for f in files]
        look.sample_line(plain(name or f"Sample {i + 1}"), shown, "first sample" if i == 0 and len(rows) > 1 else "", short=len(rows) > 3)
    changed = [name for name, *_ in SETTINGS if st.session_state.get(f"emast_set_{settings_of(kind)}_{name}") is not None]
    if changed:
        st.markdown(f":material/tune: Changed settings: {plain(', '.join(changed))}")


# -------------------------------------------------------------------
# Results
# -------------------------------------------------------------------
def table(run: dict, name: str) -> Optional[pd.DataFrame]:
    content = run["files"].get(f"{name}_{run['marker']}.csv")
    return None if content is None else pd.read_csv(io.BytesIO(content), dtype={"sample": str, "compared_with": str},
                                                    keep_default_na=False, na_values=[""])


def points(difference: float, chance: float) -> List[str]:
    """Difference and chance limit as text. Two decimals only where one would show the same number for both."""
    digits = 2 if abs(difference) > chance and f"{abs(difference):.1f}" == f"{chance:.1f}" else 1
    return [f"{difference:+.{digits}f} points", f"up to {chance:.{digits}f} points"]


def comparison_table(row) -> pd.DataFrame:
    """The two measures of one comparison, in words."""
    lines = []
    for title, name, length in (("Clearest gain", "clearest_gain", "{:.0f} bp"), ("Balance", "balance", "{:.0f} bp or shorter")):
        difference, chance = row[f"{name}_points"], row[f"chance_{'gain' if name == 'clearest_gain' else name}_points"]
        if pd.isna(difference) or pd.isna(chance):
            lines.append([title, "no difference", "", "", "", "", ""])
            continue
        lines.append([title, length.format(row[f"{name}_bp"]), f"{row[f'{name}_percent_first_sample']:.1f}%",
                      f"{row[f'{name}_percent']:.1f}%", *points(difference, chance), "yes" if abs(difference) > chance else "no"])
    return pd.DataFrame(lines, columns=["Measure", "Repeat length", f"Reads of {row['compared_with']}", f"Reads of {row['sample']}",
                                        "Difference", "Chance alone", "Larger than chance?"])


def show_problems(problems: List[str]) -> None:
    """All problems in one red box."""
    if len(problems) == 1:
        st.error(plain(problems[0]))
    elif problems:
        title = [plain(problems[0])] if problems[0].endswith(":") else []
        st.error("\n\n".join(title + ["\n".join(f"- {plain(p)}" for p in problems[len(title):])]))


def show_marker_facts(run: dict, warnings_only: bool = False, facts_only: bool = False) -> None:
    if run["own_choice"] and not facts_only and run["warnings"]:
        texts = [plain(warning) for warning in run["warnings"]]
        st.warning(texts[0] if len(texts) == 1 else "\n".join(f"- {text}" for text in texts))
    if warnings_only:
        return
    with st.expander("What the software found in this marker"):
        st.code("\n".join(run["facts"]), language=None, wrap_lines=True)
        if run["warnings"] and not run["own_choice"]:
            for warning in run["warnings"]:
                st.markdown(f"- {plain(warning)}")


def show_check(run: dict, reads_missing: bool) -> None:
    """The result of "Only check my marker"."""
    show_problems(run["problems"])
    if not run["problems"]:
        text = "This marker can be measured, but read the yellow remarks first." if run["warnings"] else "The marker is fine."
        st.success(text + (" Next: choose the reads below, then click **Measure the reads**." if reads_missing else ""),
                   icon=":material/check:")
    if run["facts"]:
        show_marker_facts(run)
    if run["problems"] and run["log"]:
        with st.expander("Log of the check", type="compact"):
            st.code(run["log"], language=None)


def show_sample_notes(run: dict, samples: pd.DataFrame) -> None:
    for warning in run["read_warnings"]:
        st.warning(plain(warning))
    already_said = ("no measured reads", "no reads in the files", "reads that are also in", "repeated reads")
    for row in samples[samples["notes"].notna()].to_dict("records"):
        notes = [note for note in row["notes"].split("; ") if not note.startswith(already_said)]
        if notes:
            st.warning(f"**{plain(row['sample'])}:** " + "; ".join(plain(drop_reason(note)) for note in notes))


def drop_reason(note: str) -> str:
    """The note on dropped reads, with words instead of a code."""
    code = note.rpartition(" ")[2]
    if not note.startswith("most reads were dropped") or f"dropped_{code}" not in DROPPED:
        return note
    return f"most reads were dropped. Main reason: {DROPPED[f'dropped_{code}'].lower()}"


def show_comparison(row, with_name: bool) -> None:
    sample, first = row["sample"], row["compared_with"]
    empty = [s for s, n in ((first, row["measured_reads_first_sample"]), (sample, row["measured_reads"])) if not n]
    if empty:
        st.markdown(f"**{plain(sample)}:** no comparison possible, because no reads of {plain(' and '.join(empty))} could be measured.")
        return
    if with_name:
        st.markdown(f"**{plain(sample)}**")
    show_table(comparison_table(row))
    # The other notes in this row are also notes of the samples, which are shown above, or they are in the table
    quality = re.search(r"different read quality \([^)]*\)", "" if pd.isna(row["notes"]) else row["notes"])
    if quality:
        st.warning(plain(f"{sample} and {first}: {quality[0]}"))


def show_table(data: pd.DataFrame) -> None:
    """A small table as plain text on the page. Names of samples can be in its cells and in its titles."""
    cells = data.astype(str).apply(lambda column: column.map(plain))
    st.table(cells.rename(columns=plain), hide_index=True, border="horizontal")


def larger_than_chance(row, name: str) -> bool:
    """The same rule as in comparison_table()."""
    difference, chance = row[f"{name}_points"], row[f"chance_{'gain' if name == 'clearest_gain' else name}_points"]
    return not (pd.isna(difference) or pd.isna(chance)) and abs(difference) > chance


def show_figure(run: dict, samples: pd.DataFrame, comparison: Optional[pd.DataFrame], lengths: pd.DataFrame) -> None:
    """One chart per sample, all with the same axes. The figure made by MSIanalyzer can be downloaded beside it."""
    measured = samples[samples["measured_reads"] > 0].to_dict("records")
    if not measured:
        return
    fact = re.search(r"Repeat unit: (\w+)", " ".join(run["facts"]))
    unit = len(fact[1]) if fact else 1
    reference = int((lengths["length_bp"] - lengths["diff_from_reference_bp"]).iloc[0])
    axis = look.lengths_to_show(lengths, [reference], unit)
    percent = [f"percent_{s['sample']}" for s in measured]
    first = samples["sample"].iloc[0]
    outline = first if len(measured) > 1 and measured[0]["sample"] == first else None
    gains = {} if comparison is None else {row["sample"]: int(row["clearest_gain_bp"]) for _, row in comparison.iterrows()
                                           if larger_than_chance(row, "clearest_gain")}
    with st.container(border=True, key="figure_emast"):
        with st.container(horizontal=True, horizontal_alignment="distribute", vertical_alignment="center"):
            st.subheader("Share of the measured reads by repeat length", anchor=False, width="content")
            for name, content in run["files"].items():
                if name.endswith(".png"):
                    st.download_button("Figure (PNG)", content, file_name=name, key="emast_figure", icon=":material/download:",
                                       type="tertiary")
        st.html(look.chart_key(outline, f"reference, {reference} bp",
                               any(gains.get(s["sample"]) not in (None, int(s["most_common_bp"])) for s in measured)))
        for i, s in enumerate(measured):
            st.altair_chart(look.length_chart(
                lengths, s["sample"], outline if s["sample"] != first else None, int(s["most_common_bp"]), gains.get(s["sample"]),
                reference, unit, axis,
                top=lengths[percent].to_numpy().max() * 1.25, reads=f"{s['measured_reads']} of {s['total_reads']} reads measured",
                last=i == len(measured) - 1))
        outside = lengths[(lengths["length_bp"] < axis[0]) | (lengths["length_bp"] > axis[1])]
        hidden = int(outside[[f"reads_{s['sample']}" for s in measured]].to_numpy().sum())
        if hidden:
            st.caption(f"{hidden} reads with rare lengths are outside this part of the axis. They are in the table of all lengths.")


def zip_of(run: dict) -> bytes:
    archive = io.BytesIO()
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
        for name, content in run["files"].items():
            z.writestr(f"{run['marker']}_engine_v2/{name}", content)
    return archive.getvalue()


def show_downloads(run: dict) -> None:
    st.download_button("Download all results (.zip)", lambda: zip_of(run), file_name=f"{run['marker']}_engine_v2.zip",
                       mime="application/zip", key="emast_zip", type="secondary" if run["problems"] else "primary",
                       icon=":material/download:", help="All tables and figures of this run, without your reads.")


def show_files(run: dict) -> None:
    for name, content in run["files"].items():
        about = next((text for start, text in FILES if re.search(start, name)), "")
        look.file_row(name, about, len(content), content, key=f"emast_file_{name}")


def show_results(run: dict, changed: bool) -> None:
    if changed:
        st.info("You changed the input after this run. What you see here still belongs to the earlier input.",
                icon=":material/history:")
    samples, comparison, lengths = (table(run, name) for name in ("samples", "comparison", "lengths"))
    complete = samples is not None and not run["problems"]
    if complete:
        show_sample_notes(run, samples)
    else:
        st.header("The reads were not measured", anchor=False)
        show_problems(run["problems"])

    if run["own_choice"]:
        show_marker_facts(run, warnings_only=True)
    if complete:
        if lengths is not None and len(lengths):
            show_figure(run, samples, comparison, lengths)
        st.subheader("What was measured", anchor=False)
        show_table(measured_table(samples))
        if comparison is not None and len(comparison):
            st.subheader(f"Compared with {plain(comparison['compared_with'].iloc[0])}", anchor=False)
            for _, row in comparison.iterrows():
                show_comparison(row, with_name=len(comparison) > 1)

    st.subheader("Details", anchor=False)
    if complete:
        if lengths is not None:
            with st.expander("Lengths seen in at least 1% of the reads of a sample"):
                percent = [c for c in lengths.columns if c.startswith("percent_")]
                view = lengths.loc[lengths[percent].max(axis=1) >= 1,
                                   ["length_bp", "units", "diff_from_reference_bp", *percent, "low_support"]].round(1)
                st.dataframe(view.rename(columns={
                    "length_bp": "Length (bp)", "units": "In repeat units", "diff_from_reference_bp": "Difference from reference (bp)",
                    "low_support": "Low support", **{c: f"% of {c[len('percent_'):]}" for c in percent}}), hide_index=True)
    if samples is not None:
        with st.expander("Reads that were not measured, and why"):
            counts = samples.set_index("sample")[list(DROPPED)].T
            counts.index = [DROPPED[name] for name in counts.index]
            if counts.to_numpy().any():
                st.dataframe(counts[counts.sum(axis=1) > 0])
            else:
                st.markdown("All reads were measured.")
    if run["facts"]:
        show_marker_facts(run, facts_only=True)
    if run["files"]:
        with st.expander("Download single files"):
            show_files(run)
    if run["log"]:
        with st.expander("Log"):
            st.code(run["log"], language=None)


def measured_table(samples: pd.DataFrame) -> pd.DataFrame:
    def text(value, form: str) -> str:
        return "" if pd.isna(value) else form.format(value)

    def units(value) -> str:                    # 24, or "24+1bp". With an empty cell in the column, pandas reads 24 as 24.0
        return text(value, "{:.0f}" if isinstance(value, float) else "{}")

    return pd.DataFrame([[s["sample"], f"{s['measured_reads']} of {s['total_reads']}", text(s["most_common_bp"], "{:.0f} bp"),
                          units(s["most_common_units"]), text(s["most_common_percent"], "{:.1f}%"),
                          text(s["second_bp"], "{:.0f} bp"), text(s["second_percent"], "{:.1f}%")] for _, s in samples.iterrows()],
                        columns=["Sample", "Measured reads", "Most common length", "In repeat units", "Share of measured reads",
                                 "Second length", "Share of measured reads "])


# -------------------------------------------------------------------
# The page
# -------------------------------------------------------------------
def current_run() -> dict:
    """{"run": the last run}, or empty. For end_measurement(), which has no page any more and so cannot use st.session_state."""
    return st.session_state.setdefault("emast_current", {})


def end_measurement(current: dict) -> None:
    """For a page that was closed. If its run is still going on, this ends it and deletes its folder."""
    run = current.pop("run", None)
    if run:
        run["stop"] = True


def stop_run() -> None:
    """Forget the last run. If it is still going on, end it."""
    current = current_run()
    current["run"] = st.session_state.pop("emast_run", None)
    end_measurement(current)


def clear_run() -> None:
    stop_run()
    look.set_view("emast_view", "input")


def example_of(run: dict) -> Optional[str]:
    """Which example this run has measured, if any."""
    return next((title for title, names in EXAMPLES.items() if run["samples"] == {name: [EXAMPLE_FILES[name]] for name in names}), None)


def open_example(example: str) -> None:
    """For the buttons at the top of the page: show the example and measure its reads, unless this would replace results of the user."""
    st.session_state["emast_kind"] = EXAMPLE
    st.session_state["emast_example"] = example
    run = st.session_state.get("emast_run")
    if not run or run["only_check"] or example_of(run) not in (None, example):
        st.session_state["emast_go"] = True
    else:
        look.set_view("emast_view", "results" if example_of(run) else "input")


def emast_page() -> None:
    for key in list(st.session_state):                      # Streamlit forgets a field while it is not on the page
        if str(key).startswith(KEPT):
            st.session_state[key] = st.session_state[key]

    bench = st.container(key="bench_emast")
    results_place = st.container(key="results_emast")
    inputs, side = bench.columns([3, 2], gap="medium")

    with inputs.container(border=True, key="card_emast_marker"):
        with st.container(horizontal=True, horizontal_alignment="distribute", vertical_alignment="center"):
            st.subheader("Marker", anchor=False, width="content", help="EMAST: elevated microsatellite alterations at selected "
                         "tetranucleotide repeats. These markers have a repeat unit of 4 bases, such as AAAG. Your own marker can have "
                         "a unit of 2 to 6 bases.")
            st.markdown(f"[EMAST guide]({GUIDE})", width="content")
        st.session_state.setdefault("emast_kind", LISTED)
        kind = st.segmented_control("What do you want to measure?", [LISTED, OWN, EXAMPLE], required=True,
                                    format_func=SHORT.get, key="emast_kind", label_visibility="collapsed")
        marker = choose_marker(kind)
        check = kind == OWN and st.button("Only check my marker", key="emast_check", help="The check needs no reads.")
        check_place = st.container()

    with inputs.container(border=True, key="card_emast_reads"):
        st.subheader("Reads", anchor=False)
        rows: List[Tuple[str, list]] = [(name, []) for name in EXAMPLES[st.session_state.get("emast_example", EXAMPLE_PAIR)]]
        if kind != EXAMPLE:
            rows = choose_samples()
        else:
            st.markdown(f"The example has its own reads: {' and '.join(f'*{name}*' for name, _ in rows)}.")
            if any(st.session_state.get(f"emast_files_{i}") for i in range(MAX_SAMPLES)):       # otherwise Streamlit drops them
                with st.expander("Your own files (not used by the example)", type="compact"):
                    choose_samples()

    with inputs:
        settings = choose_settings(marker, kind)

    marker_now = json.dumps([kind, marker, settings])
    input_now = json.dumps([marker_now, [(name, [(f.name, f.size, f.file_id) for f in files]) for name, files in rows]])

    last = st.session_state.get("emast_run")
    checked = last if last and last["only_check"] and last["input"] == marker_now else {}

    with side.container(border=True, key="panel_emast"):
        st.subheader("Your run", anchor=False)
        name = marker.name if kind != OWN or st.session_state.get("emast_own_name") else "My own marker"
        st.markdown(f"**{plain(name)}**" + (f" · repeat unit {plain(marker.entry['motif'].upper())}" if marker.entry["motif"] else ""))
        picture_place = st.empty()
        with picture_place.container():
            draw_marker(kind, marker, checked.get("facts", []))
        list_samples(kind, rows)
        status_place = st.empty()

        def show_status(check_failed: bool) -> bool:
            """Returns whether everything is there."""
            missing, wrong = still_missing(kind, marker, rows, check_failed)
            with status_place.container():
                look.missing_line([plain(text) for text in missing], [plain(text) for text in wrong], "Ready to measure")
            return not missing

        complete = show_status(check_failed=bool(checked.get("problems")))
        measure = st.button("Measure the reads", type="primary" if complete else "secondary", key="emast_measure", width="stretch")
        measure = st.session_state.pop("emast_go", False) or measure
        problem_place = st.container()
        show_place = st.empty()
        if last and not last["only_check"] and st.session_state.get("emast_view") == "input":
            show_place.button("Back to the running measurement" if last["running"] else "Show the last results", key="emast_show",
                              width="stretch", on_click=look.set_view, args=("emast_view", "results"))

    reads = None
    if measure or check:
        problems = marker_problems(marker) + (sample_problems(rows) if measure and kind != EXAMPLE else [])
        if problems:
            if measure:
                status_place.empty()
            with check_place if check else problem_place:
                show_problems(problems)
        else:
            stop_run()
            if check:
                show_place.empty()                          # the check takes the place of the last results
                reads = {}
            elif kind == EXAMPLE:
                reads = {s: [(EXAMPLE_FILES[s], (HERE / "emast" / "synthetic" / EXAMPLE_FILES[s]).read_bytes())] for s, _ in rows}
            else:
                reads = {name: [(f.name, f.getvalue()) for f in files] for name, files in rows}
            current = current_run()
            new = new_run(marker, {s: [name for name, _ in files] for s, files in reads.items()}, bool(check),
                          kind == OWN or bool(settings), marker_now if check else input_now)
            st.session_state["emast_run"] = current["run"] = new
            look.set_view("emast_view", "input" if check else "results")

    run = st.session_state.get("emast_run")
    if not run or not run["only_check"] and st.session_state.get("emast_view") == "input":
        return
    with check_place if run["only_check"] else results_place:
        if not run["only_check"]:
            look.results_instead_of("bench_emast")
            bar = st.container(horizontal=True, vertical_alignment="center")
            with bar:
                st.button("Back to the input", key="back_emast", icon=":material/arrow_back:", on_click=look.set_view,
                          args=("emast_view", "input"))
                st.space("stretch")
                st.button("Clear results", key="emast_clear", type="tertiary", on_click=clear_run)
            st.markdown(f"**{plain(run['marker'])}** · " + " · ".join(f"{plain(s)}: {plain(', '.join(names))}"
                                                                    for s, names in run["samples"].items()))
        if run["running"] and reads is None and st.session_state.get("part") == MSI_PART:
            st.caption("The measurement is still running.")     # opening this part draws the page again and waits below
            return
        if run["running"]:
            with st.spinner("Checking the marker ..." if run["only_check"] else "Measuring the reads. Large files take a few minutes. "
                            "Please do not change anything on this page until the results appear ..."):
                if reads is not None:
                    fill_run(run, marker, reads, settings)
                while run["running"]:                       # started before something on the page was changed
                    time.sleep(0.3)
        if not run["only_check"]:
            if run["files"]:
                with bar:
                    show_downloads(run)
            show_results(run, changed=run["input"] != input_now)
        elif run["input"] == marker_now:
            show_check(run, reads_missing=not all(files for _, files in rows))
            if check and run["problems"]:                   # the panel was drawn before the check
                show_status(check_failed=True)
            if kind == OWN and run["facts"]:
                with picture_place.container():
                    draw_marker(kind, marker, run["facts"])

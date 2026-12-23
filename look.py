# look.py
"""
How the pages look: the style sheet, the picture of a PCR product, the list of samples and the chart of lengths.

Nothing here changes an analysis. Colours and fonts are in .streamlit/config.toml. The page also works without the style sheet.
"""
import gzip
import html
import io
import itertools
import re
import zlib
from typing import Dict, List, NamedTuple, Optional, Tuple

import altair as alt
import pandas as pd
import streamlit as st

STYLE = """<style>
.stApp {--accent:#00707F; --line:#86959A; --panel:#F3F6F7}
@supports (color:light-dark(#000,#fff)) {
  .stApp {--accent:light-dark(#00707F,#45B9C7); --line:light-dark(#86959A,#64747A); --panel:light-dark(#F3F6F7,#1C2427)}
  .stApp :is([role="radio"][aria-checked="true"],[role="tab"][aria-selected="true"]) p {color:var(--accent)}
  .stApp [data-testid="stBaseButton-tertiary"]:is(:hover,:active,:focus-visible) {color:var(--accent)}
  .stApp .st-key-example button:is(:hover,:active,:focus-visible,[aria-expanded="true"]) {color:var(--accent)}
}
[data-testid="stMainBlockContainer"] {max-width:1200px; padding-top:3.9rem; padding-bottom:4rem}
.stApp :is(button,a,summary,[role="tab"]):focus-visible {outline:2px solid var(--accent); outline-offset:1px}
.stApp [role="tab"]:focus-visible {outline-offset:-2px}
[data-testid="stTable"] td:not(:first-child), [data-testid="stTable"] td:not(:first-child) * {white-space:nowrap !important}
[data-testid="stTable"] :is(th,td):first-child {min-width:8rem}
[data-testid="stTable"] :is(th,td):first-child * {overflow-wrap:anywhere}
[class*="st-key-card_"] h3, [class*="st-key-panel_"] h3, [class*="st-key-figure_"] h3 {padding-top:0}
[class*="st-key-panel_"] {background:var(--panel)}
[class*="st-key-figure_"] img {background:#fff; padding:10px; border-radius:6px; max-width:100%; display:block; margin-bottom:1rem}
@media (max-width:640px) {
  [data-testid="stTable"] :is(th, td) {padding-left:.2rem; padding-right:.35rem; font-size:.875rem}
}
@media (min-width:641px) {
  .st-key-part > div > [role="tablist"] > [role="tab"] p {font-size:1.125rem}
  [data-testid="stColumn"]:has([class*="st-key-panel_"]) {position:sticky; top:4rem; align-self:flex-start; max-height:calc(100vh - 5rem);
    overflow-y:auto}
  .st-key-msi_run, .st-key-emast_measure {position:sticky; bottom:0; z-index:1; box-shadow:0 -10px 10px var(--panel)}
}
.pcr {margin:.25rem 0 .1rem; font-size:.875rem; line-height:1.3}
.pcr div {position:relative}
.pcr i {position:absolute; display:block}
.pcr-top {height:1.45rem}
.pcr-top span {position:absolute; transform:translateX(-50%); white-space:nowrap; font-weight:600}
.pcr-bar {height:24px}
.pcr-flank {left:0; right:0; top:10px; height:4px; background:var(--line)}
.pcr-hole {top:0; height:24px; background:var(--panel)}
.pcr-unit {top:0; height:24px; background:var(--accent)}
.pcr-other {top:6px; height:12px; background:var(--line)}
.pcr-one, .pcr-two {top:5px; height:14px; background:currentColor}
.pcr-one {clip-path:polygon(0 0,calc(100% - 6px) 0,100% 50%,calc(100% - 6px) 100%,0 100%)}
.pcr-two {clip-path:polygon(6px 0,100% 0,100% 100%,6px 100%,0 50%)}
.pcr-bottom {display:flex; justify-content:space-between; margin-top:.3rem}
.pcr-empty {border:1px dashed var(--line); border-radius:6px; padding:.9rem 1rem; font-size:.875rem}
.key {display:flex; flex-wrap:wrap; gap:.25rem 1.25rem; font-size:.875rem}
.key span {display:inline-flex; align-items:center; gap:.45rem}
.key i {display:inline-block; width:14px; height:12px}
.sign {display:flex; align-items:center; gap:2px; height:22px}
.sign b {width:12px; height:4px; background:var(--line)}
.sign i {width:5px; height:18px; background:var(--accent)}
.key .key-dash {width:2px; height:15px; background:repeating-linear-gradient(currentColor 0 4px,transparent 4px 7px)}
</style>"""


UPLOAD_NOTE = ("On the public website, uploads are processed on Streamlit Community Cloud. Please use codes instead of patient names, "
               "also in file names.")


def dark() -> bool:
    return getattr(getattr(st.context, "theme", None), "type", None) == "dark"


def set_view(key: str, view: str) -> None:
    st.session_state[key] = view


def results_instead_of(bench: str) -> None:
    """Show the results in the place of the input. The input stays on the page, but hidden, so that Streamlit keeps the uploaded
    files."""
    st.html(f"<style>.st-key-{bench} {{display:none}}</style>")


def sign() -> None:
    """The sign beside the name: a repeat between its two flanks."""
    st.html('<div class="sign" aria-hidden="true"><b></b><i></i><i></i><i></i><i></i><b></b></div>', width="content")


# -------------------------------------------------------------------
# The PCR product
# -------------------------------------------------------------------
class Product(NamedTuple):
    """Places are counted from 0 along the picture, which runs from primer 1 to primer 2."""
    length: int
    primers: Dict[int, Tuple[int, int]]             # {1: (first base, base after the last one), 2: ...}, only those that were found
    repeat: Optional[Tuple[int, int]]
    unit: str                                       # the repeat unit as it is written from primer 1 to primer 2
    parts: List[Tuple[int, int, bool, str]]         # the repeat: start, end, is a whole unit, bases


def other_strand(sequence: str) -> str:
    return sequence[::-1].translate(str.maketrans("ACGT", "TGCA"))


def parts_of(sequence: str, start: int, end: int, unit: str) -> List[Tuple[int, int, bool, str]]:
    """The repeat as whole units and the other bases between them."""
    parts: List[Tuple[int, int, bool, str]] = []
    place = start
    while place < end:
        whole = sequence.startswith(unit, place) and place + len(unit) <= end
        stop = place + (len(unit) if whole else 1)
        if not whole and parts and not parts[-1][2]:
            parts[-1] = (parts[-1][0], stop, False, parts[-1][3] + sequence[place])
        else:
            parts.append((place, stop, whole, sequence[place:stop]))
        place = stop
    return parts


def product(entry: dict, region: Optional[Tuple[int, int]] = None) -> Optional[Product]:
    """Where the primers and the repeat are. For the picture only: MSIanalyzer finds them itself. region: first and last base."""
    lines = entry["reference_seq"].splitlines()
    sequence = re.sub(r"\s", "", "".join(line for line in lines if not line.lstrip().startswith(">"))).upper()
    motif, primers = entry["motif"].upper(), [entry["seq1"].upper(), entry["seq2"].upper()]
    size = len(sequence)
    if not 20 <= size <= 20_000:
        return None

    def places(text: str) -> List[int]:                 # primer 2 binds the other strand
        return [text.find(p) if len(p) >= 8 else -1 for p in (primers[0], other_strand(primers[1]))]

    here, turned = places(sequence), places(other_strand(sequence))
    turn = sum(place >= 0 for place in turned) > sum(place >= 0 for place in here)
    if turn:
        sequence, here = other_strand(sequence), turned
    found = {n: (place, place + len(p)) for n, place, p in zip((1, 2), here, primers) if place >= 0}
    first, last = found[1][0] if 1 in found else 0, found[2][1] if 2 in found else size
    if first >= last:
        first, last = 0, size

    repeat, unit, parts = None, motif, []
    if re.fullmatch("[ACGT]{1,6}", motif):
        units = [m[i:] + m[:i] for i in range(len(motif)) for m in (motif, other_strand(motif))]
        region = region or entry.get("repeat_region")
        if region:
            if 0 < region[0] <= region[1] <= size:
                repeat = (size - region[1], size - region[0] + 1) if turn else (region[0] - 1, region[1])
        else:
            # The unit as the user wrote it is better than "the same repeat, read from its second base on", which can fit once more
            runs = [(run.end() - run.start() - (len(motif) if i > 1 else 0), -i, first + run.start(), first + run.end())
                    for i, u in enumerate(units) for run in re.finditer(f"(?:{u}){{3,}}", sequence[first:last])]
            repeat = max(runs)[2:] if runs else None
        if repeat and first <= repeat[0] < repeat[1] <= last:
            ways = [parts_of(sequence, repeat[0], repeat[1], u) for u in units]
            parts = max(ways, key=lambda way: sum(whole for _, _, whole, _ in way))
            unit = units[ways.index(parts)]
        else:
            repeat = None
    return Product(last - first, {n: (a - first, b - first) for n, (a, b) in found.items()},
                   repeat and (repeat[0] - first, repeat[1] - first), unit, [(a - first, b - first, *more) for a, b, *more in parts])


def structure(p: Product) -> str:
    """The repeat in words: 3 x AAAG, AA, 18 x AAAG, ..."""
    words = []
    for whole, group in itertools.groupby(p.parts, key=lambda part: part[2]):
        group = list(group)
        words.append(f"{len(group)} \u00d7 {p.unit}" if whole else group[0][3])
    if len(words) <= 6:
        return ", ".join(words)
    others = sum(not part[2] for part in p.parts)
    return f"{len(p.parts) - others} \u00d7 {p.unit} with other bases at {others} places between them"


def picture(p: Product, label: str) -> str:
    """The PCR product, drawn to scale. Every whole repeat unit is one box; other bases between the units are grey. Units that would be
    only 1 to 3 pixels wide are drawn as one box."""
    def at(span, gap: int = 0):
        return f"left:{100 * span[0] / p.length:.2f}%;width:calc({100 * (span[1] - span[0]) / p.length:.2f}% - {gap}px)"

    top = bar = ""
    if p.repeat:
        middle = min(max(50 * sum(p.repeat) / p.length, 27), 73)
        top = f'<span style="left:{middle:.1f}%">{html.escape(label)}</span>'
        bar = f'<i class="pcr-hole" style="{at(p.repeat)}"></i>'
        parts = p.parts if len(p.unit) / p.length > .012 else [(*p.repeat, True, "")]
        bar += "".join(f'<i class="pcr-{"unit" if whole else "other"}" style="{at((a, b), 1)}"></i>' for a, b, whole, _ in parts)
    for number, name in ((1, "one"), (2, "two")):
        if number in p.primers:
            bar += f'<i class="pcr-{name}" style="{at(p.primers[number])}"></i>'
    ends = [f"Primer {n}" if n in p.primers and len(p.primers) == 2 else "" for n in (1, 2)]
    text = f"PCR product of {p.length} bases, drawn to scale. {label}"
    return (f'<div class="pcr" role="img" aria-label="{html.escape(text)}"><div class="pcr-top">{top}</div>'
            f'<div class="pcr-bar"><i class="pcr-flank"></i>{bar}</div>'
            f'<div class="pcr-bottom"><span>{ends[0]}</span> <span>{p.length} bp</span> <span>{ends[1]}</span></div></div>')


def empty_picture(text: str) -> str:
    return f'<div class="pcr-empty">{html.escape(text)}</div>'


# -------------------------------------------------------------------
# The files
# -------------------------------------------------------------------
class Status(NamedTuple):
    """What a quick look into an uploaded file shows. MSIanalyzer reads the file itself and has the last word."""
    text: str
    reads: int = 0
    bad: bool = False


def read_status(file) -> Status:
    """Counted once per file."""
    known = st.session_state.setdefault("read_status", {})
    if file.file_id not in known:
        known[file.file_id] = count_reads(file.getvalue())
    return known[file.file_id]


@st.cache_data
def example_status(path: str) -> Status:
    with open(path, "rb") as f:
        return count_reads(f.read())


def count_reads(content: bytes, most: int = 200_000) -> Status:
    """most: stop counting here."""
    stream = gzip.GzipFile(fileobj=io.BytesIO(content)) if content[:2] == b"\x1f\x8b" else io.BytesIO(content)
    lines, start, end = 0, b"", b"\n"
    try:
        while lines <= 4 * most:
            chunk = stream.read(1 << 20)
            if not chunk:
                break
            start, end, lines = start or chunk[:1], chunk[-1:], lines + chunk.count(b"\n")
    except (OSError, EOFError, zlib.error):
        return Status("damaged file", bad=True)
    if not start:
        return Status("empty file", bad=True)
    if start != b"@":
        return Status("does not look like FASTQ", bad=True)
    if lines > 4 * most:
        return Status(f"more than {most:,} reads", most)
    reads = (lines + (end != b"\n")) // 4
    return Status(f"{reads:,} read{'' if reads == 1 else 's'}", reads)


def sample_line(name: str, files: List[Tuple[str, Status]], remark: str = "", short: bool = False) -> None:
    """One sample in the panel. files: [(file name, status), ...]. The names come from users: send them through plain() first.
    short: everything in one line, for many samples."""
    bad = any(status.bad for _, status in files)
    icon = ":orange[:material/warning:]" if bad else ":material/check_circle:" if files else ":material/radio_button_unchecked:"
    lines = [f"{icon} **{name}**" + (f" :gray[{remark}]" if remark else "")]
    lines += [f":gray[{file}] · {status.text}" for file, status in files] or [":gray[No file yet]"]
    st.markdown(" · ".join(lines) if short else "  \n".join(lines))


def missing_line(missing: List[str], wrong: List[str], ready: str) -> None:
    """What is still missing or wrong (without formatting signs), or that everything is there."""
    if missing:
        st.markdown(f":material/pending: **Still missing:** {'; '.join(missing)}")
    if wrong:
        st.markdown(f":orange[:material/warning:] **Please check:** {'; '.join(wrong)}")
    if not missing and not wrong:
        st.markdown(f":material/check: {ready}")


def file_row(name: str, about: str, size: int, data, key: str, file_name: Optional[str] = None) -> None:
    """One file: a download button with its name, and what is in it. data: the bytes, or a function that returns them."""
    left, right = st.columns([5, 7], vertical_alignment="center", gap="small")
    left.download_button(name, data, file_name=file_name or name, key=key, icon=":material/download:", type="tertiary")
    how_large = f"{size / 1e6:.1f} MB" if size >= 1e6 else f"{max(size / 1e3, .1):.1f} kB"
    right.markdown(f"{about + ' · ' if about else ''}:gray[{how_large}]")


# -------------------------------------------------------------------
# The chart of lengths
# -------------------------------------------------------------------
def lengths_to_show(lengths: pd.DataFrame, always: List[int], unit: int) -> Tuple[int, int]:
    """The part of the axis with every length that has at least 0.5% of the reads of a sample."""
    percent = [c for c in lengths.columns if c.startswith("percent_")]
    seen = lengths.loc[lengths[percent].max(axis=1) >= 0.5, "length_bp"].tolist() + always
    edge = max(2, round(.75 * unit))
    return max(int(min(seen) // unit * unit - edge), 0), int(-(-max(seen) // unit) * unit + edge)


def length_chart(lengths: pd.DataFrame, sample: str, first: Optional[str], common: int, gain: Optional[int], reference: Optional[int],
                 unit: int, axis: Tuple[int, int], top: float, reads: str, last: bool) -> alt.LayerChart:
    """The lengths of one sample. common: the most common one, gain: the clearest gain if it is larger than chance. Both are named.
    All samples share both axes."""
    ink, accent, grey, paper = (("#E4EAEB", "#45B9C7", "#64747A", "#12181A") if dark() else
                                ("#0E1517", "#00707F", "#86959A", "#FFFFFF"))
    of_length = lengths.set_index("length_bp")
    all_lengths = list(range(axis[0], axis[1] + 1))
    share = of_length[f"percent_{sample}"].reindex(all_lengths, fill_value=0.0)
    count = of_length[f"reads_{sample}"].reindex(all_lengths, fill_value=0)
    data = pd.DataFrame({"from": [n - .36 for n in all_lengths], "to": [n + .36 for n in all_lengths], "bp": all_lengths,
                         "percent": share.to_numpy(), "reads": count.to_numpy(),
                         "units": [f"{n // unit}" + (f" + {n % unit} bp" if n % unit else "") for n in all_lengths],
                         "color": [accent if n == common else ink if n == gain else grey for n in all_lengths]})
    step = unit * max(1, -(-(axis[1] - axis[0]) // unit // 8))
    ticks = [n for n in all_lengths if n % step == 0]
    x_axis = alt.Axis(values=ticks, title=None, grid=False, ticks=True, tickColor=grey, domain=True, domainColor=grey, labels=last,
                      labelExpr=f"[datum.value + ' bp', datum.value / {unit} + ' units']", labelColor=ink, labelFontSize=12,
                      labelOverlap=True, labelFlush=False)
    x = alt.X("from:Q", scale=alt.Scale(domain=[axis[0] - .5, axis[1] + .5], nice=False), axis=x_axis)
    y = alt.Y("percent:Q", scale=alt.Scale(domain=[0, top], nice=False),
              axis=alt.Axis(title=None, tickCount=3, labelExpr="datum.value + '%'", labelColor=ink, labelFontSize=12, domain=False,
                            minExtent=34, maxExtent=34))
    layers = [alt.Chart(data[data["percent"] > 0]).mark_bar(cornerRadiusTopLeft=2, cornerRadiusTopRight=2).encode(
        x=x, x2="to:Q", y=y, y2=alt.datum(0), color=alt.Color("color:N", scale=None),
        tooltip=[alt.Tooltip("bp:Q", title="Length (bp)"), alt.Tooltip("units:N", title="Repeat units"),
                 alt.Tooltip("percent:Q", title="% of measured reads", format=".1f"), alt.Tooltip("reads:Q", title="Reads")])]
    if first is not None:
        outline = of_length[f"percent_{first}"].reindex(all_lengths, fill_value=0.0)
        steps = pd.DataFrame({"from": [n - .5 for n in all_lengths] + [axis[1] + .5], "percent": [*outline, 0.0]})
        layers.append(alt.Chart(steps).mark_line(interpolate="step-after", color=ink, strokeWidth=1.25).encode(x=x, y=y))
    if reference is not None and axis[0] <= reference <= axis[1]:
        layers.append(alt.Chart(pd.DataFrame({"from": [reference]})).mark_rule(color=ink, strokeDash=[5, 4], strokeWidth=1.25,
                                                                               opacity=.75).encode(x=x))
    named = data[data["bp"].isin([common, gain])].copy()
    if first is not None:                                                   # above the outline, too
        named["percent"] = [max(p, outline[n]) for p, n in zip(named["percent"], named["bp"])]
    named["text"] = [f"{n} bp" for n in named["bp"]]
    named["from"] = named["bp"]
    for halo in ({"stroke": paper, "strokeWidth": 5}, {}):                  # so that the lines do not cross the text
        layers.append(alt.Chart(named).mark_text(dy=-9, fontSize=13, fontWeight=600, color=ink, **halo).encode(x=x, y=y, text="text:N"))
    title = alt.Title(sample, subtitle=reads, anchor="start", frame="group", fontSize=15, subtitleFontSize=13, color=ink,
                      subtitleColor=ink, offset=6)
    return alt.layer(*layers).properties(height=230 if last else 190, title=title)


def chart_key(first: Optional[str], reference: Optional[str], gain: bool) -> str:
    """What the colours and lines in the chart mean."""
    parts = ['<span><i style="background:var(--accent)"></i>most common length</span>',
             '<span><i style="background:var(--line)"></i>other lengths</span>']
    if gain:
        parts.insert(1, '<span><i style="background:currentColor"></i>clearest gain, larger than chance</span>')
    if first is not None:
        parts.append(f'<span><i style="border:1.5px solid currentColor;border-bottom:0"></i>outline: {html.escape(first)}</span>')
    if reference is not None:
        parts.append(f'<span><i class="key-dash"></i>{html.escape(reference)}</span>')
    return f'<div class="key">{" ".join(parts)}</div>'

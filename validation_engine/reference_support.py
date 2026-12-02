"""Each difference from the reference, described with the reads behind it.

The variant step lists where the delivered plasmid differs from the reference
(``12_variants/<barcode>.differences.tsv``); the support step counts, at every position of
the plasmid, the reads carrying each base, the reads deleting it and the reads with extra
bases after it (``13_support/<barcode>.base_support.tsv``). Together they say whether a
difference is the clone (nearly every read carries the plasmid's version), a mixture (a real
share carries the reference's) or possibly the reads' own error (a homopolymer both versions
can be miscalled in). Pure Python, shared by QC and the report.
"""

from __future__ import annotations

import csv
from pathlib import Path

_COMP = str.maketrans("ACGTN", "TGCAN")
_FINAL_DIRS = ("10b_polish", "10_reorient", "09_polish")


def _final_seq(run_dir: Path, barcode: str) -> str:
    for sub in _FINAL_DIRS:
        for folder in (run_dir, run_dir / "barcodes" / barcode):
            p = folder / sub / f"{barcode}.fasta"
            if p.exists():
                return "".join(line.strip() for line in p.read_text(encoding="utf-8").splitlines()
                               if not line.startswith(">")).upper()
    return ""


def design_seq(run_dir: Path, barcode: str) -> str:
    """The design the barcode was checked against (``10a_reference``; its longest record),
    upper case; empty when there is none."""
    for folder in (run_dir, run_dir / "barcodes" / barcode):
        p = folder / "10a_reference" / f"{barcode}.reference.fasta"
        if p.exists():
            records, cur = [], None
            for line in p.read_text(encoding="utf-8").splitlines():
                if line.startswith(">"):
                    cur = []
                    records.append(cur)
                elif cur is not None:
                    cur.append(line.strip())
            return max(("".join(r) for r in records), key=len, default="").upper()
    return ""


def _support(run_dir: Path, barcode: str) -> list[dict] | None:
    for folder in (run_dir, run_dir / "barcodes" / barcode):
        p = folder / "13_support" / f"{barcode}.base_support.tsv"
        if p.exists():
            with open(p, encoding="utf-8") as fh:
                return list(csv.DictReader(fh, delimiter="\t"))
    return None


def _int(row: dict, key: str) -> int:
    try:
        return int(row.get(key) or 0)
    except ValueError:
        return 0


def _run_around(seq: str, i: int) -> tuple[int, int]:
    lo = hi = i
    while lo > 0 and seq[lo - 1] == seq[i]:
        lo -= 1
    while hi < len(seq) - 1 and seq[hi + 1] == seq[i]:
        hi += 1
    return lo, hi


def _on_plasmid(row: dict, allele: str) -> str:
    """A VCF allele (anchor base first) read on the plasmid's strand: when the reference
    reads the other strand ("-"), the changed bases are reverse-complemented, anchor kept
    first so [1:] is still the change."""
    allele = allele.upper()
    if row.get("strand") != "-" or len(allele) < 2:
        return allele
    return allele[0] + allele[1:].translate(_COMP)[::-1]


def _read_backwards(seq: str, r: dict, i: int) -> bool:
    """*r* was placed reading the plasmid backwards: a reference on the plasmid's other
    strand, the plasmid turned onto it to compare (variants.orient), leaves an insertion at
    its last base here and a deletion at the base after the gap, with the reference's bases.
    Told from the bases about *i* (``plasmid_pos`` - 1): the reference's anchor base is the
    plasmid's base before the change, or its complement after it."""
    if r.get("strand") == "-":
        return False
    ref, alt = (r.get("ref") or "").upper(), (r.get("alt") or "").upper()
    if r.get("kind") == "DEL":
        return bool(ref) and seq[i] != ref[0] and seq[i] == ref[0].translate(_COMP)
    n = len(alt) - 1
    if n < 1 or (i >= 1 and seq[i - 1:i + n] == alt):
        return False
    return i - n + 1 >= 0 and seq[i - n + 1:i + 2] == alt.translate(_COMP)[::-1]


# How far (bases each way) an insertion or deletion is followed along a repeat it can slide in.
SLIDE_MAX = 50


def _slid(seq: str, kind: str, i: int, bases: str) -> tuple[int, int]:
    """The stretch an insertion or deletion can slide along without changing either sequence
    (a copy of a short repeat added or lost: "CAT" into TCATC): a read's alignment may put
    it anywhere there, so its length is measured over all of it. *i* is a deletion's base
    before the gap or an insertion's first base, *bases* the change on this strand; up to
    SLIDE_MAX bases each way. Empty (lo == hi + 1) for a deletion that can't slide."""
    L, n = len(seq), len(bases)
    if kind == "DEL":
        lo, m = i + 1, bases                    # the gap is before seq[lo]
        for _ in range(SLIDE_MAX):
            if lo < 1 or seq[lo - 1] != m[-1]:
                break
            m, lo = m[-1] + m[:-1], lo - 1
        hi, m = i + 1, bases
        for _ in range(SLIDE_MAX):
            if hi >= L or seq[hi] != m[0]:
                break
            m, hi = m[1:] + m[0], hi + 1
        return lo, hi - 1
    a, b = i, min(i + n - 1, L - 1)
    for _ in range(SLIDE_MAX):
        if a < 1 or seq[a - 1] != seq[b]:
            break
        a, b = a - 1, b - 1
    lo = a
    a, b = i, min(i + n - 1, L - 1)
    for _ in range(SLIDE_MAX):
        if b + 1 >= L or seq[b + 1] != seq[a]:
            break
        a, b = a + 1, b + 1
    return lo, b


def indel_spans(seq: str, rows: list[dict], *, slide: bool = True) -> list[tuple[int, int]]:
    """For each insertion or deletion in *rows* (a differences file), the stretch of the
    plasmid (0-based, inclusive; empty when lo == hi + 1) whose length tells the plasmid's
    version from the reference's: the homopolymer run the change sits in, else the change
    itself, and with *slide* all of the stretch it could equally sit at (:func:`_slid`).
    The support step measures that length in every read, between the bases either side.
    (Without *slide*, as the support step measured it before 1.3.3: a sample's stored
    lengths are found under it.)"""
    spans = []
    for r in rows:
        kind = r.get("kind")
        if kind not in ("DEL", "INS") or not r.get("plasmid_pos"):
            continue
        i = int(r["plasmid_pos"]) - 1
        if not (0 <= i < len(seq)):
            continue
        if _read_backwards(seq, r, i):
            # placed from the other strand: to the base before the change (a deletion) or its
            # first base (an insertion), its bases read on this strand
            i -= 1 if kind == "DEL" else len(r["alt"]) - 2
            r = {**r, "strand": "-"}
        if kind == "DEL":
            missing = _on_plasmid(r, r["ref"])[1:]
            b = missing[0] if missing and len(set(missing)) == 1 else None
            parts = [_run_around(seq, j) for j in (i, i + 1)
                     if b and j < len(seq) and seq[j] == b]
            if parts:
                lo, hi = min(p[0] for p in parts), max(p[1] for p in parts)
            else:
                lo, hi = i + 1, i
            change = missing
        else:
            extra = _on_plasmid(r, r["alt"])[1:]
            lo, hi = i, min(i + len(extra) - 1, len(seq) - 1)
            if extra and len(set(extra)) == 1 and seq[i] == extra[0]:
                lo, hi = _run_around(seq, i)
            change = extra
        if slide and change:
            a, b = _slid(seq, kind, i, change)
            lo, hi = min(lo, a), max(hi, b)
        spans.append((lo, hi))
    return spans


def read_runs(path: Path) -> dict[tuple[int, int], tuple[int, dict[int, int]]]:
    """A per-read length table the support step writes (indel_runs.tsv, homopolymers.tsv):
    (start, end) 1-based -> (reads, {length: reads}). Empty when the file is missing."""
    out: dict[tuple[int, int], tuple[int, dict[int, int]]] = {}
    if not Path(path).exists():
        return out
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            counts = {}
            for part in (r.get("lengths") or "").split(";"):
                if ":" in part:
                    k, v = part.split(":")
                    counts[int(k)] = int(v)
            out[(int(r["start"]), int(r["end"]))] = (int(r["reads"]), counts)
    return out


def _runs(run_dir: Path, barcode: str) -> dict[tuple[int, int], tuple[int, dict[int, int]]]:
    """The support step's per-read length counts: (start, end) 1-based -> (reads, counts)."""
    for folder in (run_dir, run_dir / "barcodes" / barcode):
        p = folder / "13_support" / f"{barcode}.indel_runs.tsv"
        if p.exists():
            return read_runs(p)
    return {}


def describe_differences(run_dir: Path, barcode: str) -> list[dict]:
    """The differences from the reference for *barcode*, each as a dict: ``plasmid_pos``,
    ``ref_pos``, ``kind``, ``change`` (in words, on the plasmid's strand), ``context``,
    ``likely_artifact``, ``feature``, ``frame``, ``depth`` and the shares of reads carrying
    the plasmid's version (``plasmid_share``) and the reference's (``reference_share``),
    None when there is no support track. Empty when there are no differences or no file."""
    run_dir = Path(run_dir)
    path = None
    for folder in (run_dir, run_dir / "barcodes" / barcode):
        p = folder / "12_variants" / f"{barcode}.differences.tsv"
        if p.exists():
            path = p
            break
    if path is None:
        return []
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return describe(rows, _final_seq(run_dir, barcode), _support(run_dir, barcode),
                    _runs(run_dir, barcode))


# A change's bases are spelled out in its sentence up to this many (a 861-base deletion
# listed every one in the QC reason); the differences table and downloads keep them all.
SPELL_OUT_MAX = 20


def _bases(seq: str) -> str:
    return f" ({seq})" if len(seq) <= SPELL_OUT_MAX else ""


def _removes(text: str) -> list[dict]:
    """The differences file's ``removes`` ("name:type:bases:length;..."), as dicts."""
    out = []
    for part in text.split(";"):
        bits = part.rsplit(":", 3)
        if len(bits) == 4 and bits[2].isdigit() and bits[3].isdigit():
            out.append({"name": bits[0], "type": bits[1], "bases": int(bits[2]),
                        "length": int(bits[3])})
    return out


def removes_text(d: dict) -> str:
    """What a long deletion takes out of the design, in words: "all of AmpR (861 bp) and 312
    of 1,200 bp of lacZα"; empty when it was not named."""
    parts = [f"all of {r['name']} ({r['length']:,} bp)" if r["bases"] >= r["length"]
             else f"{r['bases']:,} of {r['length']:,} bp of {r['name']}"
             for r in d.get("removes") or ()]
    return ", ".join(parts[:-1]) + " and " + parts[-1] if len(parts) > 1 else "".join(parts)


def describe(rows: list[dict], seq: str, track: list[dict] | None = None,
             runs: dict | None = None) -> list[dict]:
    """:func:`describe_differences` on rows already read: *rows* in the differences-file
    form (string values), *seq* the delivered plasmid, *track* its support rows (or None)
    and *runs* the per-read length counts (or None). Shared by the command line and the
    portal's reference validation, which has no run folder."""
    runs = runs or {}
    out = []
    for r in rows:
        kind, ref, alt = r["kind"], r["ref"].upper(), r["alt"].upper()
        pos = int(r["plasmid_pos"]) if r.get("plasmid_pos") else None
        d = {"ref_pos": int(r["ref_pos"]), "plasmid_pos": pos, "kind": kind,
             "context": r.get("context", ""), "likely_artifact": r.get("likely_artifact") == "yes",
             "feature": r.get("feature", ""), "frame": r.get("frame", ""),
             "removes": _removes(r.get("removes") or ""),
             "plasmid_share": None, "reference_share": None, "depth": None}
        i = pos - 1 if pos else None
        here = seq[i] if (seq and i is not None and 0 <= i < len(seq)) else ""
        # "plasmid" and "design" are the changed bases on the delivered plasmid's strand: the
        # plasmid's (a substitution's base, or the bases an insertion adds) and the
        # reference's (its base, or the bases a deletion lacks), for the report's reference
        # line in the read support
        if kind == "SNP":
            # the reference may be on the other strand from the delivered plasmid
            flip = here and here != alt and here == alt.translate(_COMP)
            ref_here = ref.translate(_COMP) if flip else ref
            d["change"] = f"{here or alt} here, {ref_here} in the reference"
            d["plasmid"], d["design"] = here or alt, ref_here
        elif kind == "DEL":
            missing = _on_plasmid(r, ref)[1:]
            d["change"] = (f"{len(missing):,} base{'s' if len(missing) > 1 else ''}"
                           f"{_bases(missing)} missing here that the reference has")
            d["plasmid"], d["design"] = "", missing
        else:
            extra = _on_plasmid(r, alt)[1:]
            d["change"] = (f"{len(extra):,} extra base{'s' if len(extra) > 1 else ''}"
                           f"{_bases(extra)} here that the reference lacks")
            d["plasmid"], d["design"] = extra, ""
        if kind == "SNP" and track and i is not None and 0 <= i < len(track):
            row = track[i]
            depth = _int(row, "depth")
            d["depth"] = depth
            if depth and here:
                d["plasmid_share"] = _int(row, here) / depth
                d["reference_share"] = _int(row, ref_here) / depth
        elif kind in ("DEL", "INS") and seq and i is not None:
            # a run's length in each read, measured by the support step; the base-count track
            # can't count a noisy run's reads fairly, so without it no share is given
            # all of the stretch it could sit at; a sample measured before that was, at the
            # change itself (indel_spans' slide)
            measured = None
            for span in dict.fromkeys(indel_spans(seq, [r]) + indel_spans(seq, [r], slide=False)):
                measured = runs.get((span[0] + 1, span[1] + 1))
                if measured and measured[0]:
                    break
            if measured and measured[0]:
                reads, counts = measured
                here_len = span[1] - span[0] + 1
                change = len(ref) - 1 if kind == "DEL" else -(len(alt) - 1)
                d["depth"] = reads
                d["plasmid_share"] = counts.get(here_len, 0) / reads
                d["reference_share"] = counts.get(here_len + change, 0) / reads
                # in a run of one base: its length here and in the reference, and how long
                # every read says it is, so the report can say "the reference has 24 A, the
                # reads show 22 to 28"
                run = seq[span[0]:span[1] + 1]
                if len(run) >= 2 and len(set(run)) == 1:
                    d["run_base"], d["run_here"] = run[0], here_len
                    d["run_reference"] = here_len + change
                    d["run_lengths"] = sorted(counts.items())
        out.append(d)
    return out


# A difference in the length of a run of one base this long or more (here or in the
# reference), where at least homopolymers.RANGE_SHARE of the reads show the reference's length,
# is a length the reads don't settle: consistent with the reference, so a warning, not a
# difference. (Nanopore reads of a 24-A tail spread over 22 to 28.)
UNRESOLVED_RUN_MIN = 8


def unresolved_run(d: dict) -> bool:
    """*d* (a :func:`describe` dict) is a long run's length that the reads don't settle. A
    clone whose reads mostly show another length (97% one base shorter) still differs."""
    from .homopolymers import RANGE_SHARE
    if d.get("kind") not in ("INS", "DEL") or not d.get("run_base"):
        return False
    if max(d.get("run_here") or 0, d.get("run_reference") or 0) < UNRESOLVED_RUN_MIN:
        return False
    share = d.get("reference_share")
    return share is not None and share >= RANGE_SHARE


def unresolved_text(d: dict) -> str:
    """One unresolved run length in a sentence, for a QC warning."""
    where = f"base {d['plasmid_pos']:,}" if d.get("plasmid_pos") else f"reference base {d['ref_pos']:,}"
    return (f"{where}: a run of {d['run_base']} whose length the reads don't settle "
            f"({d['run_here']} here, {d['run_reference']} in the reference; "
            f"{d['reference_share'] * 100:.0f}% of reads show the reference's length)")


def summarise(d: dict) -> str:
    """One difference in a sentence, for a QC reason."""
    where = f"base {d['plasmid_pos']:,}" if d.get("plasmid_pos") else f"reference base {d['ref_pos']:,}"
    text = f"{where}: {d['change']}"
    if d.get("plasmid_share") is not None:
        text += (f" ({d['plasmid_share'] * 100:.1f}% of reads as here, "
                 f"{d['reference_share'] * 100:.1f}% as the reference)")
    if d.get("removes"):
        text += f", removing {removes_text(d)}"
    elif d.get("feature"):
        text += f", in {d['feature']}" + (f" ({d['frame']})" if d.get("frame") else "")
    if d.get("context"):
        text += f", {d['context']}"
    return text


def _seriousness(d: dict) -> tuple:
    """Sort key, most serious first: a broken protein (nonsense, frameshift, a lost stop or
    start), a changed one (missense, in-frame), then a change in any other feature, a silent
    one, and one between features; a possible read error after a real change of the same kind."""
    frame = (d.get("frame") or "").lower()
    if any(r.get("type") == "CDS" for r in d.get("removes") or ()):
        rank = 0
    elif frame.startswith(("nonsense", "frameshift", "stop lost", "start lost")):
        rank = 0
    elif frame.startswith(("missense", "in-frame")):
        rank = 1
    elif frame.startswith("synonymous"):
        rank = 3
    elif d.get("feature"):
        rank = 2
    else:
        rank = 4
    return (rank, _doubtful(d), d.get("plasmid_pos") or d.get("ref_pos") or 0)


# Nanopore reads miscall a base or a few, not a stretch: a longer change is never put down
# to them, whatever sits at its edge.
_READ_ERROR_MAX = 3


def _doubtful(d: dict) -> bool:
    """*d* sits where nanopore reads often go wrong (and changes a base or a few), or is a
    long run's length the reads don't settle."""
    size = max(len(d.get("plasmid") or ""), len(d.get("design") or ""), 1)
    return bool((d.get("likely_artifact") and size <= _READ_ERROR_MAX) or unresolved_run(d))


# The share of reads carrying the clone's version at which they back it, whatever the
# context (interpret says "the reads agree with the delivered sequence" from here).
READS_BACK_IT = 0.9


def possible_read_error(d: dict) -> bool:
    """*d* changes a base or a few where nanopore reads often go wrong, and the reads don't
    back it (fewer than READS_BACK_IT of them carry it, or it wasn't measured). Validation
    (1.3.5) calls the clone a MATCH with a note for these, not DIFFERS. A long run's length
    the reads don't settle is :func:`unresolved_run`, counted apart."""
    if unresolved_run(d):
        return False
    size = max(len(d.get("plasmid") or ""), len(d.get("design") or ""), 1)
    if not (d.get("likely_artifact") and size <= _READ_ERROR_MAX):
        return False
    ps = d.get("plasmid_share")
    return ps is None or ps < READS_BACK_IT


def brief(d: dict) -> str:
    """One difference in a few words, for the run page: the protein change when it has one,
    with the bases and the share of reads carrying the clone's version ("MYB nonsense Tyr10*
    (T→G, 99.3%)"), otherwise the change and where ("+A at 4,175 in a run of 25 A (10.4%)",
    "T→G at 353 in p15A ori (99.8%)"). A share is given only where the reads were measured;
    a mixed clone shows as one (55.0%)."""
    pos = d.get("plasmid_pos") or d.get("ref_pos")
    at = f" at {pos:,}" if pos else ""
    share = d.get("plasmid_share")
    # rounded down, as the run page's table: 99.96% never reads "100.0%"
    from .reference_validation import _down
    pct = ((f"{_down(share * 100, 1):.1f}%" if share < 1 else "100.0%")
           if share is not None else "")
    bases = f"{d.get('design', '?')}→{d.get('plasmid', '?')}"
    if d.get("kind") == "SNP":
        core = f"{bases}{at}"
    else:
        sign = "+" if d.get("kind") == "INS" else "\u2212"
        bases = d.get("plasmid") if d.get("kind") == "INS" else d.get("design")
        bases = bases or ""
        core = (f"{sign}{bases}" if 0 < len(bases) <= 6 else f"{sign}{len(bases)} bp") + at
        if d.get("run_base") and d.get("run_reference"):
            core += f" in a run of {d['run_reference']} {d['run_base']}"
    feature, frame = d.get("feature") or "", d.get("frame") or ""
    if d.get("removes"):
        # a long deletion: what it takes out of the design says more than where it starts
        short = [r["name"] if r["bases"] >= r["length"] else f"part of {r['name']}"
                 for r in d["removes"]]
        text = f"{core} removing " + (", ".join(short[:-1]) + " and " + short[-1]
                                      if len(short) > 1 else short[0])
    elif feature and frame and d.get("kind") == "SNP":
        # the protein change first; its bases and reads in brackets
        text = f"{feature} {frame} ({bases}" + (f", {pct})" if pct else ")")
        pct = ""
    elif feature and frame:
        text = f"{feature} {frame}: {core}"
    else:
        text = f"{core} in {feature}" if feature else core
    if pct:
        text += f" ({pct})"
    # where nanopore reads often go wrong (a long run, a methylation site): say so, so a
    # clone whose only other change is one of these can still be picked at a glance; not
    # when the reads back it (1.3.5), as the Validation counts it then
    doubt = unresolved_run(d) or possible_read_error(d)
    return text + " (may be a read error)" if doubt else text


def table_row(d: dict) -> dict:
    """One difference as a row of the run page's Validation popover (1.3.5): ``{"pos",
    "change", "where", "reads", "doubt"}`` ("C→T", "GFP: missense Ala72Val", "98% of 184
    reads"; *doubt* "read_error" or "run" for one that doesn't count, else "")."""
    pos = d.get("plasmid_pos") or d.get("ref_pos")
    if d.get("kind") == "SNP":
        change = f"{d.get('design', '?')}→{d.get('plasmid', '?')}"
    else:
        sign = "+" if d.get("kind") == "INS" else "−"
        bases = (d.get("plasmid") if d.get("kind") == "INS" else d.get("design")) or ""
        change = f"{sign}{bases}" if 0 < len(bases) <= 6 else f"{sign}{len(bases)} bp"
    feature, frame = d.get("feature") or "", d.get("frame") or ""
    where = f"{feature}: {frame}" if feature and frame else feature
    if d.get("run_base") and d.get("run_reference"):
        where = (where + ", " if where else "") + f"in a run of {d['run_reference']} {d['run_base']}"
    if d.get("removes"):
        where = "removes " + ", ".join(r["name"] for r in d["removes"])
    share, depth = d.get("plasmid_share"), d.get("depth")
    # rounded down (one decimal from 99%), so 99.5% never reads "100%"
    from .reference_validation import _down
    pct = (f"{_down(share * 100, 1):.1f}%" if share < 1 else "100%") if share is not None else ""
    reads = (f"{pct} of {int(depth):,} reads" if pct and depth
             else f"{pct} of reads" if pct else "")
    doubt = "run" if unresolved_run(d) else ("read_error" if possible_read_error(d) else "")
    return {"pos": pos, "change": change, "where": where, "reads": reads, "doubt": doubt}


def briefs(diffs: list[dict]) -> list[str]:
    """:func:`brief` for each difference, most serious first."""
    return [brief(d) for d in sorted(diffs, key=_seriousness)]


def signature(diffs: list[dict]) -> str:
    """The differences as one key, the same for two clones carrying the same changes against
    the same reference (by reference position, so a rotated plasmid gives the same key).
    Those that may be read errors are left out, so clones alike but for a long run's
    miscount group together; "~" when they are all a sample has."""
    firm = [d for d in diffs if not _doubtful(d)]
    if diffs and not firm:
        return "~"
    return ";".join(sorted(f"{d.get('ref_pos')}:{d.get('kind')}:{d.get('design', '')}>"
                           f"{d.get('plasmid', '')}" for d in firm))


def interpret(d: dict) -> str:
    """What the reads suggest about one difference, in plain words for the report. It
    informs; the verdict is already set (a FAIL for any difference, a WARN for a long run's
    length the reads don't settle, :func:`unresolved_run`)."""
    ps, rs = d.get("plasmid_share"), d.get("reference_share")
    text = ""
    # reads spread over a run's lengths only speak to a change in its length
    in_run = (d.get("kind") in ("INS", "DEL") and bool(d.get("likely_artifact"))
              and "run of" in (d.get("context") or ""))
    if ps is not None and rs is not None:
        if in_run and max(ps, rs) < 0.6 and abs(ps - rs) < 0.1:
            text = (f"The reads are spread over several lengths of this run ({ps * 100:.0f}% as "
                    f"here, {rs * 100:.0f}% as the reference), as nanopore reads often are in "
                    f"long runs, so they don't settle it.")
        elif rs > ps:
            text = (f"More reads carry the reference's version ({rs * 100:.0f}%) than the "
                    f"delivered one ({ps * 100:.0f}%): the delivered sequence may be wrong here.")
        elif rs >= 0.2:
            text = (f"{rs * 100:.0f}% of reads carry the reference's version: the sample may "
                    f"hold both.")
        elif ps >= 0.9:
            text = "The reads agree with the delivered sequence: the clone carries this."
    lengths = d.get("run_lengths")
    if lengths and d.get("run_base"):
        total = sum(v for _, v in lengths) or 1
        shown = [k for k, v in lengths if v >= 0.05 * total] or [k for k, _ in lengths]
        mode, mode_n = max(lengths, key=lambda kv: kv[1])
        spread = (f"the reads show {min(shown)} to {max(shown)}" if min(shown) != max(shown)
                  else f"the reads show {mode}")
        text = (text + " " if text else "") + (
            f"The reference has {d['run_reference']} {d['run_base']} here and this sequence "
            f"{d['run_here']}; {spread}, most often {mode} ({mode_n / total * 100:.0f}%).")
    if d.get("likely_artifact") and d.get("context"):
        where = d["context"].split("; ")[0]
        why = ("where nanopore reads can miscount the length" if where.startswith("in a run")
               else "where nanopore reads can go wrong" if where.startswith("beside")
               else "where nanopore reads can miscall")
        text = (text + " " if text else "") + (
            f"It is {where}, {why}.")
    return text

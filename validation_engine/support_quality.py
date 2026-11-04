"""Read-support quality: how strongly the reads back each base of the delivered sequence.

Made from PlasValidate's own pileup on the delivered sequence (``13_support/<bc>.base_support.tsv``,
columns ``pos base depth A C G T md ins``), not from Medaka, so it is named "read-support
quality" wherever it appears and is never taken for Medaka's or EPI2ME's quality. Per position:

    d = depth (reads with A, C, G, T or a deletion there)
    s = reads with the delivered base
    x = ins (reads with extra bases between this base and the next)
    e = (d - s) + x               other bases, deletions, and insertions after the base
    p = min(1, (e + 1) / (d + 2))
    Q = clamp(floor(-10 log10 p + 0.5), 0, 60), and Q0 where d = 0 or the base isn't A/C/G/T

The +1 and +2 cap Q at 10 log10(d + 2): Q13 at 20 reads, Q33 at the 2,000x the pileup samples
to (``support_max_depth``). Q60 is only the FASTQ guard. The mean is taken over error
probabilities (``fastq.mean_quality``), the rule the reads' mean quality follows.

``<stem>.final.fastq`` (export) is one record, ``@<stem> quality=read-support``, holding exactly
the delivered bases and these qualities. It is written only when the track is of those bases.
"""

from __future__ import annotations

import math
from pathlib import Path

from .fastq import mean_quality
from .tsv import read_tsv

NAME = "read-support quality"
Q_CAP = 60
_BASES = "ACGT"
_TRACK_SUFFIX = "base_support.tsv"            # steps.support.TRACK_SUFFIX
_SUMMARY = "support_summary.tsv"              # steps.support.SUMMARY_FILENAME
_DIR = "13_support"


def base_quality(base: str, depth: int, count: int, ins: int) -> int:
    """Q for one base: *count* reads carry *base*, out of *depth*, and *ins* reads have extra
    bases after it."""
    base = base.upper()
    if depth <= 0 or base not in _BASES:
        return 0
    errors = (depth - count) + ins
    p = min(1.0, (errors + 1) / (depth + 2))
    return max(0, min(Q_CAP, math.floor(-10.0 * math.log10(p) + 0.5)))


def track_path(run_dir: Path, barcode: str) -> Path | None:
    """The barcode's support track: in ``run_dir/13_support`` (a barcode's subtree), else in
    ``run_dir/barcodes/<bc>/13_support`` (the command line's run folder doesn't publish it)."""
    for d in (Path(run_dir) / _DIR, Path(run_dir) / "barcodes" / barcode / _DIR):
        p = d / f"{barcode}.{_TRACK_SUFFIX}"
        if p.is_file():
            return p
    return None


def qualities(track: Path) -> tuple[str, list[int]]:
    """``(bases, Q per base)`` from a support track. A track written before the ``ins``
    column existed counts no insertions."""
    header, rows = read_tsv(track)
    col = {name: i for i, name in enumerate(header)}
    ib, idp = col["base"], col["depth"]
    ins = col.get("ins")
    bases: list[str] = []
    qs: list[int] = []
    for row in rows:
        if len(row) < len(header) or not row[0]:
            continue
        base = row[ib]
        depth = int(row[idp])
        count = int(row[col[base.upper()]]) if base.upper() in _BASES else 0
        x = int(row[ins]) if ins is not None and row[ins] else 0
        bases.append(base)
        qs.append(base_quality(base, depth, count, x))
    return "".join(bases), qs


def _support_ok(track: Path, barcode: str) -> bool:
    """The support step's summary row beside *track* says it ran and used reads."""
    summary = track.parent / _SUMMARY
    if not summary.is_file():
        return False
    header, rows = read_tsv(summary)
    for row in rows:
        rec = dict(zip(header, row))
        if rec.get("barcode") == barcode:
            try:
                used = int(rec.get("reads_used") or 0)
            except ValueError:
                used = 0
            return rec.get("status") == "ok" and used > 0
    return False


def quality_string(qs: list[int]) -> str:
    return "".join(chr(q + 33) for q in qs)


def for_sequence(run_dir: Path, barcode: str, seq: str) -> tuple[str, float] | None:
    """``(quality string, mean Q to one decimal place)`` for the delivered sequence *seq*, or
    None: no track, the support step didn't run or used no reads, or the track is of other
    bases (a stale or multi-record track is never written onto these)."""
    if not seq:
        return None
    track = track_path(run_dir, barcode)
    if track is None or not _support_ok(track, barcode):
        return None
    try:
        bases, qs = qualities(track)
    except (OSError, ValueError, KeyError, IndexError):
        return None
    if bases.upper() != seq.upper():
        return None
    qual = quality_string(qs)
    return qual, round(mean_quality(qual), 1)


def write_fastq(path: Path, name: str, seq: str, qual: str) -> None:
    """One record: ``@<name> quality=read-support``, the sequence on one line, ``+``, the
    qualities."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"@{name} quality=read-support\n{seq}\n+\n{qual}\n")

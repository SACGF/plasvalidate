"""Long homopolymers read by read: how long the reads say each run is, and what that does to
the recovered size.

Nanopore reads miscount long runs (a poly-A tail of 20+ is read anywhere over a few bases),
so two clones of one plasmid can come out a base or two apart in a long run, and their
recovered sizes differ although the plasmids may not. Users saw a 24-A tail called 22 to 28
across clones and asked whether that could be fixed. It can't be from the reads, but it can be
shown: the support step measures every run of 6 or more in every read (13_support/<barcode>.
homopolymers.tsv); this reads that table back as, for each long run, the length in the
sequence, the lengths most reads show, the reference's length when a reference covers it, and
whether the reads back the sequence's length (QC's own test, qc.uncertain_homopolymers). The
lengths a real share of the reads show give the range the recovered size could be in.

Pure Python, shared by the report and the portal.
"""

from __future__ import annotations

import csv
from pathlib import Path

# A run this long or longer is listed in the report (the support step measures from 6).
LIST_MIN = 8
# A length counts towards a run's range when this share of its reads shows it.
RANGE_SHARE = 0.15


def _rows(run_dir: Path, barcode: str) -> list[dict]:
    from .steps.support import HOMOPOLYMER_SUFFIX
    for folder in (run_dir, run_dir / "barcodes" / barcode):
        p = folder / "13_support" / f"{barcode}.{HOMOPOLYMER_SUFFIX}"
        if p.is_file():
            with open(p, encoding="utf-8") as fh:
                return list(csv.DictReader(fh, delimiter="\t"))
    return []


def _counts(row: dict) -> dict[int, int]:
    out = {}
    for part in (row.get("lengths") or "").split(";"):
        if ":" in part:
            k, v = part.split(":")
            try:
                out[int(k)] = int(v)
            except ValueError:
                continue
    return out


def _in_span(pos: int, span) -> bool:
    if not span:
        return False
    a, b = span
    return a <= pos <= b if a <= b else (pos >= a or pos <= b)


def table(run_dir: Path, barcode: str, *, min_length: int = LIST_MIN,
          differences: list[dict] | None = None, span=None) -> list[dict]:
    """Each run of *min_length* or more in the delivered sequence: ``start`` (1-based),
    ``base``, ``length`` (in the sequence), ``reads``, ``mode`` (the length most reads show)
    and its share, ``lo``/``hi`` (the lengths shown by RANGE_SHARE of the reads or more),
    ``backed`` (QC's test: no other length comes close to the sequence's), and
    ``reference`` (the reference's length, when *span*, the stretch a reference was compared
    over, covers the run; a difference from it inside the run, from *differences*, changes
    it)."""
    from .qc import HOMOPOLYMER_MIN_READS, uncertain_homopolymers

    rows = _rows(Path(run_dir), barcode)
    uncertain = {u.start for u in uncertain_homopolymers(rows)}
    out = []
    for r in rows:
        try:
            start, end, length = int(r["start"]), int(r["end"]), int(r["length"])
        except (KeyError, ValueError):
            continue
        if length < min_length:
            continue
        counts = _counts(r)
        n = sum(counts.values())
        item = {"start": start, "end": end, "base": r.get("base", ""), "length": length,
                "reads": n, "mode": None, "mode_share": None, "lo": None, "hi": None,
                "backed": None, "reference": None,
                "across_origin": end < start}      # runs over base 1: measured, report only
        if n:
            mode = max(counts, key=lambda k: (counts[k], -abs(k - length)))
            shown = [k for k, v in counts.items() if v >= RANGE_SHARE * n] or [mode]
            item.update(mode=mode, mode_share=counts[mode] / n, lo=min(shown), hi=max(shown))
            if n >= HOMOPOLYMER_MIN_READS:
                item["backed"] = start not in uncertain
        if _in_span(start, span):
            ref_len = length
            base = item["base"]
            for d in differences or ():
                p, kind = d.get("plasmid_pos"), d.get("kind")
                changed = (d.get("design") if kind == "DEL" else d.get("plasmid")) or ""
                if not p or kind not in ("INS", "DEL") or not changed or set(changed) != {base}:
                    continue
                # bases of this run's base that an insertion adds inside it, or a deletion
                # (placed on the base before its gap) takes from it
                if ((kind == "INS" and _in_span(p, (start, end)))
                        or (kind == "DEL" and _in_span(p, (start - 1, end)))):
                    ref_len += len(changed) if kind == "DEL" else -len(changed)
            item["reference"] = ref_len
        out.append(item)
    return out


def size_range(length: int | None, runs: list[dict]) -> tuple[int, int] | None:
    """The sizes the plasmid could be if each long run is as long as a real share of its
    reads say (each run's ``lo``/``hi``, from :func:`table` run with the support step's
    minimum), or None when every run's reads agree on one length."""
    if not length:
        return None
    down = sum(r["length"] - r["lo"] for r in runs if r.get("lo") is not None
               and r["lo"] < r["length"])
    up = sum(r["hi"] - r["length"] for r in runs if r.get("hi") is not None
             and r["hi"] > r["length"])
    if not down and not up:
        return None
    return (length - down, length + up)

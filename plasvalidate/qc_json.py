"""``qc.json``: a sample's QC record as JSON, for scripts and the API (1.3.1, P1b).

Written beside ``qc_summary.tsv`` in each sample's deliverables (so it is in the sample's
export and the run's zip too), from that same row: the same verdict, reasons and numbers, with
the reasons as a list and numbers as numbers. ``schema_version`` 1. Adding a key keeps the
version; renaming or removing one makes it 2. For samples finished before 1.3.1, the API reads
the same record from their ``qc_summary.tsv``.

    {"schema_version": 1, "barcode": "barcode01", "alias": "pMYB-3", "verdict": "PASS",
     "reasons": [], "expected_size": 5021,
     "measured": {"length": 5021, "circular": true, "coverage": 85, "features": 14,
                  "ref_identity": 100.0, "ref_variants": 0, "plasmid_purity": 0.991,
                  "non_plasmid_reads": 0.004, "ecoli_reads": 0.002},
     "second_plasmid_source": null, "same_plasmid_as": null, "control": null}

A sample run with the Fast preset also has ``"preset": "Fast"`` and ``"not_run"``, the checks
it did not run (``["minority-clone test", "second-plasmid assembly"]``).
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

SCHEMA_VERSION = 1
FILENAME = "qc.json"

_MEASURED = ("length", "circular", "coverage", "features", "ref_identity", "ref_variants",
             "plasmid_purity", "non_plasmid_reads", "ecoli_reads")
_OTHER = ("second_plasmid_source", "same_plasmid_as", "second_plasmid", "control")
_NOT_RUN = re.compile(r" not run \([^)]*\)$")


def _number(text: str):
    text = (text or "").strip().lstrip("'")
    if text == "":
        return None
    try:
        return int(text)
    except ValueError:
        try:
            return float(text)
        except ValueError:
            return text


def from_row(row: dict) -> dict:
    """The record from one ``qc_summary.tsv`` row."""
    measured = {}
    for key in _MEASURED:
        raw = row.get(key)
        if key == "circular":
            measured[key] = None if raw in (None, "") else raw.strip().lower() == "yes"
        else:
            measured[key] = _number(raw) if raw is not None else None
    reasons = [r.strip() for r in (row.get("reasons") or "").split("; ") if r.strip()]
    alias = row.get("alias") or ""
    if alias[:1] == "'" and alias[1:2] in ("=", "+", "-", "@"):
        alias = alias[1:]                # the spreadsheet guard of the downloadable copy
    out = {"schema_version": SCHEMA_VERSION,
           "barcode": row.get("barcode") or "",
           "alias": alias,
           "verdict": row.get("verdict") or None,
           "reasons": reasons,
           "expected_size": _number(row.get("expected_size") or ""),
           "measured": measured}
    for key in _OTHER:
        v = (row.get(key) or "").strip()
        out[key] = v or None
    # 1.3.1: a sample run with a preset other than the default (its table has the columns):
    # the preset's name, and the checks it did not run
    if "preset" in row:
        out["preset"] = (row.get("preset") or "").strip() or None
        out["not_run"] = [_NOT_RUN.sub("", x.strip()) for x in (row.get("not_run") or "")
                          .split("; ") if x.strip()]
    return out


def read_tsv(path: Path, barcode: str | None = None) -> dict | None:
    """The record of *barcode* (or the first row) in a ``qc_summary.tsv``; None without one."""
    try:
        with open(path, encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
    except (OSError, csv.Error, UnicodeDecodeError):
        return None
    for row in rows:
        if barcode is None or row.get("barcode") == barcode:
            return from_row(row)
    return None


def write(deliverables: Path, tsv: Path, barcode: str) -> Path | None:
    """Write ``qc.json`` beside the deliverables from the engine's ``qc_summary.tsv``.
    Best-effort: None when there is no row."""
    rec = read_tsv(tsv, barcode)
    if rec is None:
        return None
    out = Path(deliverables) / FILENAME
    out.write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
    return out


def load(deliverables: Path | None, barcode: str) -> dict | None:
    """The sample's record: its ``qc.json``, else (finished before 1.3.1) its
    ``qc_summary.tsv``."""
    if deliverables is None:
        return None
    try:
        rec = json.loads((Path(deliverables) / FILENAME).read_text(encoding="utf-8"))
        if isinstance(rec, dict):
            return rec
    except (OSError, ValueError):
        pass
    return read_tsv(Path(deliverables) / "qc_summary.tsv", barcode)

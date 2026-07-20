"""EPI2ME-style sample sheet parsing.

The sample sheet maps each barcode to a human-readable alias and the submitter's
expected plasmid size (``approx_size``). For now only ``approx_size`` is consumed
(as a fallback for read-length prediction on large plasmids); alias-based naming of
per-sample deliverables is a later step.

Format (EPI2ME wf-clone-validation): CSV with columns ``barcode,alias,approx_size``
(extra columns tolerated, header order-independent).
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class SampleEntry:
    barcode: str
    alias: str
    approx_size: int | None


def sanitize_alias(alias: str) -> str:
    """Filename-safe alias: EPI2ME replaces spaces with underscores (e.g. 'AA 1'->'AA_1').

    Path separators, NULs and ``..`` are also neutralised so a deliverable filename built from
    the alias can never escape its output directory (defence in depth vs a crafted alias)."""
    s = alias.strip().replace(" ", "_")
    for bad in ("/", "\\", "\x00"):
        s = s.replace(bad, "_")
    return s.replace("..", "_")


def load_sample_sheet(path: Path) -> list[SampleEntry]:
    entries: list[SampleEntry] = []
    with open(path, encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            barcode = (row.get("barcode") or "").strip()
            if not barcode:
                continue
            alias = (row.get("alias") or "").strip()
            raw = (row.get("approx_size") or "").strip()
            approx = int(raw) if raw.isdigit() else None
            entries.append(SampleEntry(barcode, alias, approx))
    return entries


def read_approx_sizes(path: Path) -> dict[str, int]:
    """Return {barcode: approx_size} for entries that have a size."""
    return {
        e.barcode: e.approx_size
        for e in load_sample_sheet(path)
        if e.approx_size is not None
    }

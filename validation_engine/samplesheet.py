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
import logging
import math
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class SampleEntry:
    barcode: str
    alias: str
    approx_size: int | None


def _parse_approx(raw: str) -> int | None:
    """Parse an operator-supplied ``approx_size`` cell into a whole number of bp.

    Accepts plain integers, thousands separators ('3,000') and integer-valued floats
    ('3000.0' from a spreadsheet export). Rejects (as "no size", with a warning) the
    empty string, non-numeric text, negatives, and genuine fractionals ('30.5'): an
    ``isdigit()`` gate silently dropped '3000.0'/'3,000', so a real expected size never
    reached the size-window QC and a halved/collapsed mis-assembly could pass.
    """
    s = raw.replace(",", "").strip()
    if not s:
        return None
    try:
        f = float(s)
    except ValueError:
        log.warning("approx_size %r is not numeric; treating as no size", raw)
        return None
    # isfinite first (short-circuit): int(nan) raises ValueError and int(inf) OverflowError,
    # so 'nan'/'inf' must be rejected before the int() comparison below.
    if not math.isfinite(f) or f < 0 or f != int(f):
        log.warning("approx_size %r is not a non-negative whole number; treating as no size", raw)
        return None
    return int(f)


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
            # Column matching must be case/whitespace-insensitive: a 'Barcode' or
            # 'approx_size ' header (common from spreadsheet exports) otherwise silently
            # dropped the field -- a capitalised barcode header dropped the WHOLE sheet.
            norm = {(k or "").strip().lower(): v for k, v in row.items()}
            barcode = (norm.get("barcode") or "").strip()
            if not barcode:
                continue
            alias = (norm.get("alias") or "").strip()
            approx = _parse_approx(norm.get("approx_size") or "")
            entries.append(SampleEntry(barcode, alias, approx))
    return entries


def read_approx_sizes(path: Path) -> dict[str, int]:
    """Return {barcode: approx_size} for entries that have a size."""
    return {
        e.barcode: e.approx_size
        for e in load_sample_sheet(path)
        if e.approx_size is not None
    }

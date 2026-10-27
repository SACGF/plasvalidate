"""EPI2ME-style sample sheet parsing.

The sample sheet maps each barcode to a human-readable alias and the submitter's
expected plasmid size (``approx_size``). For now only ``approx_size`` is consumed
(as a fallback for read-length prediction on large plasmids); alias-based naming of
per-sample deliverables is a later step.

Format (EPI2ME wf-clone-validation): CSV with columns ``barcode,alias,approx_size``
(extra columns tolerated, header order-independent). EPI2ME's ``type`` column marks a blank
well: ``negative_control`` or ``no_template_control`` (``ROLE_NEGATIVE``), whose reads are
matched against the run's plasmids instead of assembled; ``test_sample`` and
``positive_control`` are samples. Spreadsheet exports are accepted as
they come: comma, semicolon or tab delimited, UTF-8 (with or without a BOM) or cp1252.
"""

from __future__ import annotations

import csv
import io
import logging
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

log = logging.getLogger(__name__)

_BARCODE_NAME = re.compile(r"^barcode0*(\d+)$", re.IGNORECASE)
_THOUSANDS = re.compile(r"^\d{1,3}(,\d{3})+(\.\d+)?$")        # 3,000 / 12,345,678.0
_DECIMAL_COMMA = re.compile(r"^\d+,\d{1,2}$")                  # 4690,0 (European decimal)


def barcode_key(name: str) -> str:
    """Case- and zero-padding-insensitive identity of a barcode name, for matching a sheet
    against the folders: Barcode01, barcode1 and BARCODE001 are all ``barcode01``."""
    s = (name or "").strip()
    m = _BARCODE_NAME.match(s)
    return f"barcode{int(m.group(1)):02d}" if m else s.lower()


@dataclass(frozen=True)
class SampleEntry:
    barcode: str
    alias: str
    approx_size: int | None
    # the design this barcode is checked against (its name in --references), "none" for no
    # check, or empty for the default (named after it, or the closest); the portal's column
    reference: str = ""
    role: str = ""                # ROLE_NEGATIVE for a blank well, "" for a sample


ROLE_NEGATIVE = "negative_control"
# EPI2ME's ``type`` values: a blank is one with no template DNA, whichever word is used
_NEGATIVE_TYPES = {"negative_control", "no_template_control"}
_SAMPLE_TYPES = {"", "test_sample", "positive_control"}


def parse_role(raw: str) -> str:
    """A sheet ``type`` cell as a role: ROLE_NEGATIVE for a blank, "" for a sample (an unknown
    word is a sample, with a warning)."""
    t = (raw or "").strip().lower().replace(" ", "_").replace("-", "_")
    if t in _NEGATIVE_TYPES:
        return ROLE_NEGATIVE
    if t not in _SAMPLE_TYPES:
        log.warning("sample sheet type %r is not one of %s; treating it as a sample", raw,
                    ", ".join(sorted(_NEGATIVE_TYPES | _SAMPLE_TYPES - {""})))
    return ""


def _parse_approx(raw: str) -> int | None:
    """Parse an operator-supplied ``approx_size`` cell into a whole number of bp.

    Accepts plain integers, thousands separators ('3,000') and integer-valued floats
    ('3000.0' from a spreadsheet export), including a decimal comma ('4690,0', which a
    semicolon-delimited European export writes). Rejects (as "no size", with a warning) the
    empty string, non-numeric text, negatives, and genuine fractionals ('30.5'): an
    ``isdigit()`` gate silently dropped '3000.0'/'3,000', so a real expected size never
    reached the size-window QC and a halved/collapsed mis-assembly could pass. A comma is a
    thousands separator only in groups of three digits; stripping every comma turned
    '4690,0' into 46,900 bp.
    """
    s = raw.strip().replace(" ", "")
    if _THOUSANDS.match(s):
        s = s.replace(",", "")
    elif _DECIMAL_COMMA.match(s):
        s = s.replace(",", ".")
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


def _read_text(path: Path) -> str:
    """The sheet's text: UTF-8 (a BOM is dropped), else cp1252, the encoding Excel on
    Windows saves CSV in (it crashed the parser with UnicodeDecodeError), else latin-1,
    which decodes any byte."""
    raw = Path(path).read_bytes()
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        pass
    for encoding in ("cp1252", "latin-1"):
        try:
            text = raw.decode(encoding)
        except UnicodeDecodeError:
            continue
        log.warning("%s is not UTF-8; read it as %s", Path(path).name, encoding)
        return text
    return raw.decode("latin-1")            # unreachable: latin-1 decodes every byte


def _delimiter(text: str) -> str:
    """Comma, semicolon or tab, whichever splits the header row most."""
    header = next((ln for ln in text.splitlines() if ln.strip()), "")
    counts = {d: header.count(d) for d in (",", ";", "\t")}
    best = max(counts, key=counts.get)
    return best if counts[best] else ","


def load_sample_sheet(path: Path, barcodes: Iterable[str] | None = None) -> list[SampleEntry]:
    """Read a sample sheet.

    With *barcodes* (the run's barcode folder names), each sheet barcode is rewritten to
    the folder it names, ignoring case and zero-padding, so a sheet saying 'Barcode01' or
    'barcode1' matches the folder 'barcode01'. Without it the sheet is returned as written.
    A barcode listed twice (including 'barcode1' next to 'barcode01') raises ValueError:
    the last row used to win silently.
    """
    text = _read_text(path)
    entries: list[SampleEntry] = []
    rows_by_key: dict[str, list[str]] = {}
    for row in csv.DictReader(io.StringIO(text, newline=None), delimiter=_delimiter(text)):
        # Column matching must be case/whitespace-insensitive: a 'Barcode' or
        # 'approx_size ' header (common from spreadsheet exports) otherwise silently
        # dropped the field -- a capitalised barcode header dropped the WHOLE sheet.
        norm = {(k or "").strip().lower(): v for k, v in row.items()}
        barcode = (norm.get("barcode") or "").strip()
        if not barcode:
            continue
        alias = (norm.get("alias") or "").strip()
        approx = _parse_approx(norm.get("approx_size") or "")
        ref = (norm.get("reference") or norm.get("design") or norm.get("ref") or "").strip()
        entries.append(SampleEntry(barcode, alias, approx, ref,
                                   parse_role(norm.get("type") or norm.get("role") or "")))
        rows_by_key.setdefault(barcode_key(barcode), []).append(barcode)
    dupes = {k: v for k, v in rows_by_key.items() if len(v) > 1}
    if dupes:
        listed = "; ".join(f"{k} ({', '.join(v)})" for k, v in dupes.items())
        raise ValueError(f"{Path(path).name}: barcode listed on more than one row: {listed}")
    if barcodes is not None:
        folder_for = {barcode_key(b): b for b in barcodes}
        entries = [SampleEntry(folder_for.get(barcode_key(e.barcode), e.barcode),
                               e.alias, e.approx_size, e.reference, e.role) for e in entries]
    return entries


def write_sample_sheet(path: Path, entries: list[SampleEntry]) -> None:
    """Write *entries* as a plain UTF-8 ``barcode,alias,approx_size,reference,type`` CSV."""
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["barcode", "alias", "approx_size", "reference", "type"])
        for e in entries:
            w.writerow([e.barcode, e.alias, "" if e.approx_size is None else e.approx_size,
                        e.reference, e.role or "test_sample"])


def read_approx_sizes(path: Path, barcodes: Iterable[str] | None = None) -> dict[str, int]:
    """Return {barcode: approx_size} for entries that have a size."""
    return {
        e.barcode: e.approx_size
        for e in load_sample_sheet(path, barcodes)
        if e.approx_size is not None
    }


def read_roles(path: Path, barcodes: Iterable[str] | None = None) -> dict[str, str]:
    """Return {barcode: role} for the blank wells (ROLE_NEGATIVE)."""
    return {e.barcode: e.role for e in load_sample_sheet(path, barcodes) if e.role}

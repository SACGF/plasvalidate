#!/usr/bin/env python
"""Strict design scorer: how many assemblies reproduce their design sequence exactly.

For every sample in the sheet that has a design reference, compares PlasValidate's final
sequence and EPI2ME's with the design using validation_engine.benchmark.exact_match:
circular (any rotation, either strand), base for base, same length, so a missing, extra or
changed base all count as wrong. This is the scorer behind the published "correct vs
design" numbers (see scripts/benchmark/README.md).

usage:
  python scripts/benchmark/score_design.py RUN_DIR EPI2ME_DIR SAMPLE_SHEET REFERENCE_DIR

  RUN_DIR        a PlasValidate `auto` output directory
  EPI2ME_DIR     EPI2ME wf-clone-validation outputs for the same flow cell
  SAMPLE_SHEET   the EPI2ME sample sheet (barcode,alias,approx_size,...)
  REFERENCE_DIR  design references, one <alias>.full_reference.fasta per sample
                 (the file name pattern can be changed with --reference-pattern)
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

# Score with the code this script ships with: from a checkout (or an unpacked sdist) that is
# the validation_engine beside it, not whatever an environment happens to have installed.
_REPO = Path(__file__).resolve().parents[2]
if (_REPO / "validation_engine" / "__init__.py").is_file():
    sys.path.insert(0, str(_REPO))
from validation_engine import benchmark as B  # noqa: E402


def score(run_dir: Path, epi_dir: Path, sample_sheet: Path, ref_dir: Path,
          pattern: str = "{alias}.full_reference.fasta", label: str = "sup") -> str:
    samples = B.load_sample_sheet(sample_sheet)          # (barcode, alias, expected)
    n = our_prod = epi_prod = our_ok = epi_ok = 0
    rows = []
    for barcode, alias, _exp in samples:
        ref_f = ref_dir / pattern.format(alias=alias, barcode=barcode)
        ref = B._longest_seq(ref_f) if ref_f.exists() else None
        if ref is None:
            rows.append((barcode, alias, "NO_REF", "", "", ""))
            continue
        n += 1
        our_f = B._find_our_final(run_dir, barcode)
        epi_f = B._find_epi_final(epi_dir, alias)
        our = B._longest_seq(our_f) if our_f else None
        epi = B._longest_seq(epi_f) if epi_f else None
        our_prod += bool(our)
        epi_prod += bool(epi)
        oc = bool(our and ref) and B.exact_match(our, ref)
        ec = bool(epi and ref) and B.exact_match(epi, ref)
        our_ok += oc
        epi_ok += ec
        rows.append((barcode, alias, "yes" if our else "no", "yes" if epi else "no",
                     "CORRECT" if oc else "diff", "CORRECT" if ec else "diff"))
    lines = [
        f"=== DESIGN-CORRECTNESS SUMMARY ({label}) ===",
        f"samples with a design reference: {n}",
        f"PlasValidate assembled: {our_prod}/{n}   EPI2ME assembled: {epi_prod}/{n}",
        f"PlasValidate CORRECT vs design: {our_ok}/{n}",
        f"EPI2ME CORRECT vs design:       {epi_ok}/{n}",
        "",
        "barcode\talias\tour_asm\tepi_asm\tour_vs_design\tepi_vs_design",
    ]
    lines += ["\t".join(str(x) for x in r) for r in rows]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("epi2me_dir", type=Path)
    ap.add_argument("sample_sheet", type=Path)
    ap.add_argument("reference_dir", type=Path)
    ap.add_argument("--reference-pattern", default="{alias}.full_reference.fasta",
                    help="design file name inside REFERENCE_DIR; {alias} and {barcode} are "
                         "filled in (default: %(default)s)")
    ap.add_argument("--label", default="sup", help="basecalling model shown in the header")
    a = ap.parse_args(argv)
    for p in (a.run_dir, a.epi2me_dir, a.reference_dir):
        if not p.is_dir():
            ap.error(f"not a directory: {p}")
    if not a.sample_sheet.is_file():
        ap.error(f"no such sample sheet: {a.sample_sheet}")
    sys.stdout.write(score(a.run_dir, a.epi2me_dir, a.sample_sheet, a.reference_dir,
                           a.reference_pattern, a.label))
    return 0


if __name__ == "__main__":
    sys.exit(main())

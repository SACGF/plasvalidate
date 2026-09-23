"""A sequence made of two near-identical halves is only a concatemer if the reads say so.

The tandem check was built for an assembler artefact: a 12 kb dimer of a real 6 kb plasmid,
whose reads peak at 6 kb. barcode75 is the other case. Its design is two identical 2,325 bp
copies told apart by two 20 bp junctions, and ~7,000 full-length reads per flow cell show
whole 4,690 bp molecules. QC failed the exact design as a "2x tandem repeat, true size
~2,345 bp", and the portal would then re-run it at 2,345 bp and rank that above it.

Run:  python -m unittest tests.test_tandem_read_support -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine import qc

RND = random.Random(4690)


def _rand(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


UNIT = _rand(2325)
DESIGN = _rand(20) + UNIT + _rand(20) + UNIT        # barcode75's shape, 4,690 bp
DIMER = (_rand(20) + UNIT) * 2                      # a true 2x concatemer of a 2,345 bp unit


class TestReadSupportedTandem(unittest.TestCase):
    def test_design_is_a_tandem_by_sequence_alone(self):
        self.assertEqual(qc.detect_tandem(DESIGN), (2, 2345))

    def test_reads_at_full_length_clear_it(self):
        self.assertEqual(qc.read_supported_tandem(DESIGN, 4650), (1, 4690))

    def test_reads_at_the_unit_keep_it(self):
        self.assertEqual(qc.read_supported_tandem(DIMER, 2340), (2, 2345))

    def test_no_read_estimate_keeps_the_old_call(self):
        self.assertEqual(qc.read_supported_tandem(DIMER, None), (2, 2345))

    def test_a_non_repeat_is_untouched(self):
        seq = _rand(4690)
        self.assertEqual(qc.read_supported_tandem(seq, 2345), (1, 4690))


def _run_dir(seq: str, read_estimate: int) -> Path:
    run_dir = Path(tempfile.mkdtemp())
    for d in ("04_predict", "05_subsample", "08_reconcile", "09_polish"):
        (run_dir / d).mkdir()
    (run_dir / "04_predict" / "predicted_sizes.tsv").write_text(
        "barcode\tpredicted_size\tread_estimate\tsource\n"
        f"bc01\t{read_estimate}\t{read_estimate}\treads\n")
    (run_dir / "05_subsample" / "subsample_summary.tsv").write_text(
        "barcode\tachieved_coverage\tunique_coverage\nbc01\t60\t150\n")
    (run_dir / "08_reconcile" / "reconcile_summary.tsv").write_text(
        f"barcode\tconsensus_length\tcircular\tstatus\nbc01\t{len(seq)}\tyes\tok\n")
    (run_dir / "09_polish" / "polish_summary.tsv").write_text(
        f"barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\nbc01\t{len(seq)}\t0\tok\t\n")
    (run_dir / "09_polish" / "bc01.fasta").write_text(f">bc01\n{seq}\n")
    return run_dir


class TestQcRun(unittest.TestCase):
    def test_barcode75_shape_is_not_failed_as_a_concatemer(self):
        rec = qc.run(_run_dir(DESIGN, 4650))[0]
        self.assertEqual(rec.tandem_copies, 1)
        self.assertFalse(any("tandem" in r for r in rec.reasons))

    def test_a_real_concatemer_still_fails(self):
        rec = qc.run(_run_dir(DIMER, 2340))[0]
        self.assertEqual(rec.tandem_copies, 2)
        self.assertEqual(rec.verdict, "FAIL")

    def test_tandem_of_reads_the_subtree(self):
        self.assertEqual(qc.tandem_of(_run_dir(DESIGN, 4650), "bc01"), (1, 4690))
        self.assertEqual(qc.tandem_of(_run_dir(DIMER, 2340), "bc01"), (2, 2345))


if __name__ == "__main__":
    unittest.main()

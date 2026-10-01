"""Render-smoke for the report reflecting a fail-loud polish (Feature 02, web app).

Tool-free: `plasvalidate.report.generate_report` only needs `validation_engine.qc` + `samplesheet`
(both pure stdlib), so `extract()` runs under plain Windows Python. Verifies that a
`polish_failed` sample (Medaka failed, un-polished draft delivered):
  * is treated as ASSEMBLED (not the old contradictory "no assembly" body),
  * carries data["polish"]["failed"] + the note (for the banner),
  * gets an amber "Consensus polished" checklist row,
  * resolves to a WARN verdict.

Run:  python -m unittest tests.test_report_polish_reflect -v
"""

from __future__ import annotations

import random
import sys
import tempfile
import unittest
from pathlib import Path
from plasvalidate.report import generate_report as gr


def _build_run(status="polish_failed", note="Medaka exit 1: bcftools libgsl.so.25",
               assembler="miniasm", model="r1041_e82_400bps_bacterial_methylation",
               reads_sampled=0):
    run = Path(tempfile.mkdtemp())
    (run / "04_predict").mkdir()
    (run / "05_subsample").mkdir()
    (run / "08_reconcile").mkdir()
    (run / "09_polish").mkdir()
    (run / "04_predict" / "predicted_sizes.tsv").write_text(
        "barcode\tpredicted_size\tread_estimate\tsource\nbarcode01\t5000\t4950\treads\n")
    (run / "05_subsample" / "subsample_summary.tsv").write_text(
        "barcode\tachieved_coverage\tunique_coverage\treads_windowed\treads_in\tn_subsamples\n"
        "barcode01\t60\t150\t400\t800\t4\n")
    (run / "08_reconcile" / "reconcile_summary.tsv").write_text(
        "barcode\tconsensus_length\tcircular\tstatus\tassembler\n"
        f"barcode01\t5000\tyes\tok\t{assembler}\n")
    (run / "09_polish" / "polish_summary.tsv").write_text(
        "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\tmodel\treads_sampled\n"
        f"barcode01\t5000\t0\t{status}\t{note}\t{model}\t{reads_sampled}\n")
    rnd = random.Random(42)
    seq = "".join(rnd.choice("ACGT") for _ in range(5000))
    (run / "09_polish" / "barcode01.fasta").write_text(">barcode01\n" + seq + "\n")
    return run


class TestReportPolishReflect(unittest.TestCase):
    def test_polish_failed_renders_as_assembled_and_failed(self):
        data = gr.extract(_build_run(), "barcode01")
        # polish block feeds the "un-polished draft" banner
        self.assertTrue(data["polish"]["failed"])
        self.assertIn("libgsl", data["polish"]["note"])
        # delivered draft counts as assembled -> the assembly section renders
        self.assertTrue(data.get("assembly", {}).get("ready"))
        # a failed polish FAILs (it was a WARN), with a red checklist row
        self.assertEqual(data["verdict"]["status"], "FAIL")
        rows = {i[0]: i for i in data["checks"]["items"]}
        self.assertIn("Consensus polished", rows)
        self.assertEqual(rows["Consensus polished"][2], "fail")
        # provenance reflects the ACTUAL assembler + model used (Feature 01/02), not hardcoded.
        # No primary recorded, so miniasm is named plainly: it is the default primary too, and
        # calling every miniasm draft "(fallback)" misdescribed primary runs.
        self.assertEqual(data["assembler"], "miniasm + minipolish")
        self.assertEqual(data["polish"]["model"], "r1041_e82_400bps_bacterial_methylation")

    def test_ok_polish_has_green_row_no_banner(self):
        data = gr.extract(_build_run(status="ok", note="", assembler="flye",
                                     model="r1041_e82_400bps_sup_v5.0.0"), "barcode01")
        self.assertFalse(data["polish"]["failed"])
        rows = {i[0]: i for i in data["checks"]["items"]}
        self.assertEqual(rows["Consensus polished"][2], "pass")
        self.assertEqual(data["assembler"], "Flye (nano-hq)")
        self.assertEqual(data["polish"]["model"], "r1041_e82_400bps_sup_v5.0.0")


    def test_a_depth_capped_polish_says_how_many_reads_it_used(self):
        """The report must not imply a deeper pileup than the one that made the sequence."""
        data = gr.extract(_build_run(status="ok", note="", assembler="flye",
                                     reads_sampled=601), "barcode01")
        self.assertEqual(data["polish"]["reads_sampled"], 601)

    def test_an_uncapped_polish_says_nothing(self):
        data = gr.extract(_build_run(status="ok", note="", assembler="flye"), "barcode01")
        self.assertFalse(data["polish"]["reads_sampled"])


if __name__ == "__main__":
    unittest.main(verbosity=2)

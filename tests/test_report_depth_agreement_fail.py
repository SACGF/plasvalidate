"""A dash in the depth / agreement checklist rows must read FAIL, not pass/warn.

When the read-anchored consensus depth fails (too few reads aligned), the dependent metrics
can't be computed: the covered-column count is 0, so "Consensus agreement" has no fraction to
show (a dash), and the subsample depth may be unrecorded (a dash). Those rows used to default
to a green pass / amber warn - misleading on a sample that FAILED. This checks they now read
red (fail).

Tool-free: generate_report.extract() only needs validation_engine.qc + samplesheet.

Run:  python -m unittest tests.test_report_depth_agreement_fail -v
"""

from __future__ import annotations

import random
import sys
import tempfile
import unittest
from pathlib import Path
from plasvalidate.report import generate_report as gr

# refine_summary.tsv columns (validation_engine.steps.refine.write_summary)
_REFINE_HDR = ("barcode\tdraft_length\tlength\treads_in_window\treads_used\tmean_agreement\t"
               "min_agreement\tmean_depth\tsubs\tinserted_bp\tdeleted_bp\ttrimmed\t"
               "low_agreement\tcovered\tstatus\n")


def _build_run(*, achieved_cov, mean_depth, covered, low_agree, reads_in, reads_used):
    run = Path(tempfile.mkdtemp())
    for d in ("04_predict", "05_subsample", "08_reconcile", "08b_refine", "09_polish",
              "11_annotate"):
        (run / d).mkdir()
    (run / "qc_config.json").write_text(
        '{"target_coverage": 30, "report_read_qc": true, "report_assembly": true,'
        ' "report_annotation": true, "report_base_support": true}')
    (run / "04_predict" / "predicted_sizes.tsv").write_text(
        "barcode\tpredicted_size\tread_estimate\tsource\nbarcode01\t5000\t4950\treads\n")
    (run / "05_subsample" / "subsample_summary.tsv").write_text(
        "barcode\tachieved_coverage\tunique_coverage\treads_windowed\treads_in\tn_subsamples\n"
        f"barcode01\t{achieved_cov}\t150\t400\t800\t4\n")
    (run / "08_reconcile" / "reconcile_summary.tsv").write_text(
        "barcode\tconsensus_length\tcircular\tstatus\tassembler\nbarcode01\t5000\tyes\tok\tflye\n")
    (run / "08b_refine" / "refine_summary.tsv").write_text(
        _REFINE_HDR + f"barcode01\t5000\t5000\t{reads_in}\t{reads_used}\t0.9\t0.8\t{mean_depth}\t"
        f"0\t0\t0\t0\t{low_agree}\t{covered}\tok\n")
    (run / "09_polish" / "polish_summary.tsv").write_text(
        "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\tmodel\n"
        "barcode01\t5000\t0\tok\t\tr1041_e82_400bps_sup_v5.0.0\n")
    (run / "11_annotate" / "annotation_summary.tsv").write_text(
        "barcode\tn_features\tgbk\thtml\tstatus\nbarcode01\t6\tbarcode01.gbk\tbarcode01.html\tok\n")
    rnd = random.Random(1)
    seq = "".join(rnd.choice("ACGT") for _ in range(5000))
    (run / "09_polish" / "barcode01.fasta").write_text(">barcode01\n" + seq + "\n")
    return run


def _rows(run):
    data = gr.extract(run, "barcode01")
    return data, {i[0]: i for i in data["checks"]["items"]}


class TestDepthAgreementDash(unittest.TestCase):
    def test_dash_rows_read_fail_on_depth_failure(self):
        # consensus depth 4x << 30x target, 0 covered columns, subsample coverage unrecorded
        data, rows = _rows(_build_run(
            achieved_cov="", mean_depth=4, covered=0, low_agree=0, reads_in=30, reads_used=4))
        self.assertEqual(data["verdict"]["status"], "FAIL")           # depth failure -> FAIL
        # the three read-support rows: dash -> fail (not the old green pass / amber warn)
        self.assertEqual(rows["Consensus agreement"][1], "-")
        self.assertEqual(rows["Consensus agreement"][2], "fail")
        self.assertEqual(rows["Reads reach target depth"][1], "-")
        self.assertEqual(rows["Reads reach target depth"][2], "fail")
        # consensus depth has a value (4x) and is below target -> fail from the qc reason
        self.assertEqual(rows["Consensus depth ≥ minimum"][2], "fail")

    def test_the_row_shows_the_floor_qc_used(self):
        # with the target at 0 ("keep every read") the floor is 60x, and the row said 0x or
        # nothing (final scan item 10)
        run = _build_run(achieved_cov=60, mean_depth=45, covered=4900, low_agree=10,
                         reads_in=400, reads_used=380)
        (run / "qc_config.json").write_text(
            '{"target_coverage": 0, "report_read_qc": true, "report_assembly": true,'
            ' "report_annotation": true, "report_base_support": true}')
        data, rows = _rows(run)
        self.assertEqual(rows["Consensus depth ≥ minimum"][1:],
                         ["45× / 60× (380/400 reads aligned)", "fail"])

    def test_healthy_depth_and_agreement_still_pass(self):
        data, rows = _rows(_build_run(
            achieved_cov=60, mean_depth=60, covered=4900, low_agree=10,
            reads_in=400, reads_used=380))
        self.assertEqual(rows["Consensus agreement"][2], "pass")
        self.assertEqual(rows["Consensus depth ≥ minimum"][2], "pass")
        self.assertEqual(rows["Reads reach target depth"][2], "pass")
        self.assertNotEqual(rows["Consensus agreement"][1], "-")


if __name__ == "__main__":
    unittest.main(verbosity=2)

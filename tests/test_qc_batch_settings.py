"""A batch run's QC verdicts use each barcode's own QC settings.

The pipeline writes a barcode's QC settings (qc_config.json: the target coverage its consensus
is held to, the size window and so on) into that barcode's folder, and publish() lifts only the
summaries and final files to the top of a batch run. QC read the settings from the top of the
run, found none there, and judged every barcode of a command-line batch run (`auto`) with the
built-in defaults: no target coverage, so a consensus backed by 47x of reads against a 60x
target never failed, and the low-depth warning started at 30x instead of 60x. The portal wasn't
affected, because it runs QC on each barcode's own folder. On the benchmark's 50x tier all 360
WARNs are FAILs by the runs' own settings; at full depth no verdict changes.

Run:  python -m unittest tests.test_qc_batch_settings -v
"""

from __future__ import annotations

import json
import unittest
from pathlib import Path

from validation_engine import qc
from tests._support import temp_dir

_REFINE_HDR = ("barcode\tdraft_length\tlength\treads_in_window\treads_used\tmean_agreement\t"
               "min_agreement\tmean_depth\tsubs\tinserted_bp\tdeleted_bp\ttrimmed\t"
               "low_agreement\tcovered\tstatus\n")


def _summaries(root: Path, rows: dict[str, tuple[float, float]]) -> None:
    """Stage summaries for barcodes that assembled cleanly; *rows* maps each barcode to
    (subsample depth, depth of the reads aligned to its consensus)."""
    for d in ("04_predict", "05_subsample", "08_reconcile", "08b_refine", "09_polish"):
        (root / d).mkdir(parents=True, exist_ok=True)
    (root / "04_predict" / "predicted_sizes.tsv").write_text(
        "barcode\tpredicted_size\tread_estimate\tsource\n"
        + "".join(f"{bc}\t5000\t5000\treads\n" for bc in rows))
    (root / "05_subsample" / "subsample_summary.tsv").write_text(
        "barcode\tachieved_coverage\tunique_coverage\tstatus\n"
        + "".join(f"{bc}\t{cov}\t500\tok\n" for bc, (cov, _) in rows.items()))
    (root / "08_reconcile" / "reconcile_summary.tsv").write_text(
        "barcode\tconsensus_length\tcircular\tstatus\n"
        + "".join(f"{bc}\t5000\tyes\tok\n" for bc in rows))
    (root / "08b_refine" / "refine_summary.tsv").write_text(
        _REFINE_HDR + "".join(f"{bc}\t5000\t5000\t400\t380\t0.95\t0.8\t{depth}\t0\t0\t0\t0\t"
                              f"10\t4990\tok\n" for bc, (_, depth) in rows.items()))
    (root / "09_polish" / "polish_summary.tsv").write_text(
        "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n"
        + "".join(f"{bc}\t5000\t0\tok\t\n" for bc in rows))


def _settings(folder: Path, **values) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "qc_config.json").write_text(json.dumps(values), encoding="utf-8")


def _depth_failures(rec: qc.QCRecord) -> list[str]:
    return [r for r in rec.failures if "consensus depth" in r]


class TestBatchRunSettings(unittest.TestCase):
    def test_each_barcode_is_judged_by_its_own_settings(self):
        run = temp_dir(self)
        _summaries(run, {"barcode01": (60, 47), "barcode02": (60, 47)})
        _settings(run / "barcodes" / "barcode01", target_coverage=60)
        _settings(run / "barcodes" / "barcode02", target_coverage=40)
        one, two = qc.run(run)
        self.assertEqual((one.target_coverage, two.target_coverage), (60, 40))
        self.assertEqual(one.verdict, "FAIL")
        self.assertEqual(_depth_failures(one), [
            "read-anchored consensus depth 47x is below the 60x target coverage; too few "
            "reads aligned to support the consensus"])
        self.assertEqual(_depth_failures(two), [])        # 47x clears its own 40x target

    def test_the_low_depth_warning_starts_at_the_barcodes_target(self):
        run = temp_dir(self)
        _summaries(run, {"barcode01": (50, 480)})
        _settings(run / "barcodes" / "barcode01", target_coverage=60)
        rec = qc.run(run)[0]
        self.assertIn("low depth 50x (min 60x)", rec.warnings)

    def test_a_barcode_without_its_own_settings_uses_the_runs(self):
        run = temp_dir(self)
        _summaries(run, {"barcode01": (60, 47)})
        _settings(run, target_coverage=60)
        (run / "barcodes" / "barcode01").mkdir(parents=True)
        rec = qc.run(run)[0]
        self.assertEqual(rec.target_coverage, 60)
        self.assertEqual(len(_depth_failures(rec)), 1)

    def test_one_barcodes_folder_still_uses_the_settings_at_its_root(self):
        folder = temp_dir(self)                            # how the portal runs QC
        _summaries(folder, {"barcode01": (60, 47)})
        _settings(folder, target_coverage=60)
        rec = qc.run(folder)[0]
        self.assertEqual(len(_depth_failures(rec)), 1)


if __name__ == "__main__":
    unittest.main()

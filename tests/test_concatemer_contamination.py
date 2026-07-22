"""Feature 12 - concatemer read-population distribution + host contamination %.

Tool-free: exercises the pure band estimator and the new host-filter summary writer;
no mappy/minimap2. The two numbers become first-class report outputs.

Run:  python -m unittest tests.test_concatemer_contamination -v
"""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import generate_report as gr  # noqa: E402

from validation_engine.steps import hostfilter  # noqa: E402


class TestCopyNumberBands(unittest.TestCase):
    def test_monomer_dimer_trimer_split(self):
        pred = 7000
        # bins centred on 1x / 2x / 3x, plus off-band noise that belongs to none.
        hist = [[7000, 100], [14000, 40], [21000, 10], [3000, 20]]
        b = gr._copy_number_bands(hist, pred)
        self.assertEqual(b["total"], 170)
        self.assertEqual(b["monomer"], 100)
        self.assertEqual(b["dimer"], 40)
        self.assertEqual(b["trimer"], 10)
        self.assertEqual(b["higher"], 0)

    def test_within_tolerance_band(self):
        # a read 10% over the monomer length still counts as monomer (tol 15%).
        b = gr._copy_number_bands([[7700, 50]], 7000)
        self.assertEqual(b["monomer"], 50)

    def test_ge4x_lumped(self):
        b = gr._copy_number_bands([[7000, 10], [28000, 5]], 7000)
        self.assertEqual(b["higher"], 5)

    def test_no_prediction_returns_none(self):
        self.assertIsNone(gr._copy_number_bands([[7000, 10]], None))
        self.assertIsNone(gr._copy_number_bands([], 7000))


class TestHostfilterSummary(unittest.TestCase):
    def test_write_summary_columns_and_fraction(self):
        R = hostfilter.HostFilterResult
        results = [
            R(barcode="bc02", output=Path("x"), reads_in=1000, reads_kept=850),
            R(barcode="bc01", output=Path("x"), reads_in=0, reads_kept=0),
        ]
        with tempfile.TemporaryDirectory() as t:
            path = Path(t) / hostfilter.SUMMARY_FILENAME
            hostfilter.write_summary(path, results)
            lines = path.read_text().splitlines()
        self.assertEqual(lines[0],
                         "barcode\treads_in\treads_kept\treads_removed\tfrac_removed")
        # sorted by barcode -> bc01 first
        self.assertTrue(lines[1].startswith("bc01\t0\t0\t0\t0.0000"))
        self.assertEqual(lines[2], "bc02\t1000\t850\t150\t0.1500")  # 15% host-derived

    def test_summary_filename(self):
        self.assertEqual(hostfilter.SUMMARY_FILENAME, "hostfilter_summary.tsv")


if __name__ == "__main__":
    unittest.main(verbosity=2)

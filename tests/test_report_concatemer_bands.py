"""Regression: the concatemer copy-number bands must count multimer reads above the
20 kb display cap (Feature 12). A trimer of a >6.7 kb monomer sits beyond 20 kb; if the
band path reuses the capped display histogram it drops those reads and mis-reports a
self-ligation prep as ~100% monomer.

Tool-free: generate_report needs only stdlib. Builds a length_hist.tsv fixture.

Run:  python -m unittest tests.test_report_concatemer_bands -v
"""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import generate_report as gr  # noqa: E402


class TestConcatemerBandsUncapped(unittest.TestCase):
    def setUp(self):
        self.run = Path(tempfile.mkdtemp())
        trim = self.run / "03_trim"
        trim.mkdir()
        # monomer 8 kb (60 reads) + trimer 24 kb (40 reads); 24 kb > the 20 kb cap.
        (trim / "length_hist.tsv").write_text(
            "barcode\tlength\tcount\n"
            "bc\t8000\t60\n"
            "bc\t24000\t40\n",
            encoding="utf-8")

    def test_capped_hist_would_drop_the_trimer(self):
        capped = gr._read_hist(self.run, "bc", cap=20000)
        self.assertNotIn(24000, [b for b, _ in capped])   # display cap drops it
        bands = gr._copy_number_bands(capped, predicted=8000)
        self.assertEqual(bands["total"], 60)              # trimer lost
        self.assertEqual(bands["trimer"], 0)

    def test_uncapped_hist_counts_the_trimer(self):
        uncapped = gr._read_hist(self.run, "bc", cap=10**9)
        self.assertIn(24000, [b for b, _ in uncapped])
        bands = gr._copy_number_bands(uncapped, predicted=8000)
        self.assertEqual(bands["total"], 100)
        self.assertEqual(bands["monomer"], 60)
        self.assertEqual(bands["trimer"], 40)             # 40% trimer, not 0


if __name__ == "__main__":
    unittest.main()

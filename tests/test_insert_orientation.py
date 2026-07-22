"""Feature 15 - insert orientation + copy-number headline.

Tool-free: covers the orientation-basis label mapping (from the reorient stage status) and
confirms the reference-free no-gene case is labelled honestly rather than claiming a match.
Copy number is sourced from qc.detect_tandem (exercised in test_heterogeneity / qc tests);
here we just lock the label logic that turns stage status into the headline.

Run:  python -m unittest tests.test_insert_orientation -v
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import generate_report as gr  # noqa: E402


class TestOrientationLabel(unittest.TestCase):
    def test_reference_match(self):
        self.assertEqual(gr._orientation_label("ok"), "matched to reference")

    def test_canonical_start_gene(self):
        self.assertEqual(gr._orientation_label("canonical"), "canonical start gene")

    def test_no_gene_is_honest_as_assembled(self):
        # The demo's real case: dnaapler found no start gene -> we must NOT claim a canonical
        # rotation; the emitted sequence is at its assembled start/strand.
        for status in ("no_gene", "dnaapler_missing", "dnaapler_failed", "", None):
            self.assertEqual(gr._orientation_label(status), "as assembled")


if __name__ == "__main__":
    unittest.main(verbosity=2)

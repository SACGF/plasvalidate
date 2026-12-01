"""The LOW DEPTH WARN (1.3.1 K1 step 2): below the default floor, a sample whose sequence matches
the supplied design exactly, and that nothing else flags, WARNs instead of FAILing.

Anything else keeps the FAIL: no design, a difference from it, an explicit
--min-consensus-depth, a depth under LOW_DEPTH_WARN_FRAC of the floor, any other warning (a
homopolymer, a second version, a second plasmid), or a design checked as a region.

Run:  python -m unittest tests.test_qc_low_depth -v
"""

from __future__ import annotations

import unittest

from validation_engine.qc import LOW_DEPTH_WARN_FRAC, QCRecord, QCThresholds, evaluate

T = QCThresholds(target_coverage=60.0)


def _rec(**overrides) -> QCRecord:
    """Assembled and circular, 40x consensus depth, and the design matched base for base."""
    base = dict(barcode="bc", assembled=True, circular=True, length=5000, consensus_depth=40.0,
                reads_in_window=200, coverage=40.0, ref_status="identical", ref_identity=100.0,
                ref_variants=0, ref_len=5000, ref_plasmid_covered=1.0, ref_covered=1.0)
    base.update(overrides)
    return QCRecord(**base)


class LowDepthWarnTest(unittest.TestCase):

    def test_warn_when_the_sequence_matches_the_design(self):
        r = evaluate(_rec(), T)
        self.assertEqual(r.verdict, "WARN")
        self.assertEqual(r.failures, [])
        self.assertTrue(r.warnings[0].startswith("LOW DEPTH, sequence likely right: "
                                                 "read-anchored consensus depth 40x is below "
                                                 "the 60x target coverage"))
        self.assertIn("low depth 40x (min 60x)", r.warnings)

    def test_fail_without_a_design(self):
        r = evaluate(_rec(ref_status=None, ref_identity=None, ref_variants=None, ref_len=None,
                          ref_plasmid_covered=None, ref_covered=None), T)
        self.assertEqual(r.verdict, "FAIL")

    def test_fail_with_one_difference(self):
        # the design is the evidence the sequence is right; with a difference it isn't, so
        # the depth FAILs (the difference itself is the Validation's, 1.3.5, not QC's)
        r = evaluate(_rec(ref_status="ok", ref_identity=99.98, ref_variants=1), T)
        self.assertEqual(r.verdict, "FAIL")
        self.assertEqual(len(r.failures), 1)
        self.assertIn("consensus depth", r.failures[0])

    def test_fail_with_an_explicit_floor(self):
        r = evaluate(_rec(), QCThresholds(target_coverage=60.0, min_consensus_depth=60.0))
        self.assertEqual(r.verdict, "FAIL")

    def test_fail_below_the_fraction_of_the_floor(self):
        floor = LOW_DEPTH_WARN_FRAC * 60.0
        self.assertEqual(evaluate(_rec(consensus_depth=floor - 0.1), T).verdict, "FAIL")
        self.assertEqual(evaluate(_rec(consensus_depth=floor), T).verdict, "WARN")

    def test_fail_with_a_homopolymer_or_a_second_version(self):
        r = evaluate(_rec(repeat_problems=["repeat array at bases 1-900: most reads carry 1 "
                                           "fewer copy"]), T)
        self.assertEqual(r.verdict, "FAIL")
        r = evaluate(_rec(split_sites=["base 1,234: C in 25% of reads, T in the sequence"]), T)
        self.assertEqual(r.verdict, "FAIL")

    def test_fail_when_the_design_is_checked_as_a_region(self):
        r = evaluate(_rec(ref_status="region", ref_len=1000, ref_plasmid_covered=0.2), T)
        self.assertEqual(r.verdict, "FAIL")

    def test_fail_with_a_possible_second_plasmid(self):
        r = evaluate(_rec(second_species_share=0.12, reads_informative=30), T)
        self.assertEqual(r.verdict, "FAIL")
        self.assertTrue(any(w.startswith("possible second plasmid") for w in r.warnings))

    def test_full_depth_is_unchanged(self):
        r = evaluate(_rec(consensus_depth=300.0, coverage=None), T)
        self.assertEqual(r.verdict, "PASS")


if __name__ == "__main__":
    unittest.main()

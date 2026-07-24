"""Feature 14: choose_consensus reports the EMITTED representative's length, not the
cluster median, and derives size_ok from that same length.

Pure stdlib (reconcile imports without mappy), so it runs under Windows Python.

Run:  python -m unittest tests.test_reconcile_consensus_length -v
"""

from __future__ import annotations

import unittest

from validation_engine.steps.reconcile import SubAssembly, choose_consensus


def sub(name, length, circular=False, copies=1):
    return SubAssembly(name, length, circular, copies)


class TestConsensusLengthIsEmitted(unittest.TestCase):
    def test_multi_member_reports_rep_not_median(self):
        # Cluster {5000, 5100} (within 2% of 5000): median 5050, but the emitted rep is the
        # circular monomer at 5000. consensus_length must be 5000 (the FASTA we ship), not 5050.
        subs = [sub("bc.sub1", 5000, circular=True), sub("bc.sub2", 5100)]
        cons_len, rep, agreement, size_ok = choose_consensus(
            subs, 0.02, predicted=5000, anchor_tol=0.03)
        self.assertEqual(rep.length, 5000)
        self.assertEqual(cons_len, rep.length)      # emitted length, not the 5050 median
        self.assertNotEqual(cons_len, 5050)
        self.assertEqual(agreement, "2/2")

    def test_size_ok_is_derived_from_emitted_length(self):
        # Emitted rep is 5000; anchor 5200 is >3% away from 5000 (3.8%) but the median 5050 is
        # within 3% (2.9%). size_ok must follow the EMITTED length -> honest size_conflict.
        subs = [sub("bc.sub1", 5000, circular=True), sub("bc.sub2", 5100)]
        cons_len, rep, agreement, size_ok = choose_consensus(
            subs, 0.02, predicted=5200, anchor_tol=0.03)
        self.assertEqual(rep.length, 5000)
        self.assertEqual(cons_len, 5000)
        self.assertFalse(size_ok)                   # 5000 is not within 3% of 5200

    def test_size_ok_true_when_emitted_on_anchor(self):
        subs = [sub("bc.sub1", 7221, circular=True), sub("bc.sub2", 7280)]
        cons_len, rep, agreement, size_ok = choose_consensus(
            subs, 0.02, predicted=7221, anchor_tol=0.03)
        self.assertEqual(cons_len, 7221)
        self.assertTrue(size_ok)

    def test_monomer_preferred_over_deconcat_dimer(self):
        # rep selection is UNCHANGED: a direct monomer beats a de-concatenated dimer even if
        # the dimer's halved length sits closer to the median.
        subs = [sub("bc.sub1", 4000, copies=2), sub("bc.sub2", 4050, copies=1)]
        cons_len, rep, agreement, size_ok = choose_consensus(
            subs, 0.02, predicted=4000, anchor_tol=0.03)
        self.assertEqual(rep.copies, 1)
        self.assertEqual(cons_len, 4050)            # the monomer we emit, reported faithfully

    def test_unanchored_reports_rep_length_and_size_ok_true(self):
        subs = [sub("bc.sub1", 3000), sub("bc.sub2", 3040), sub("bc.sub3", 3020)]
        cons_len, rep, agreement, size_ok = choose_consensus(subs, 0.02)
        self.assertTrue(size_ok)                    # no anchors -> always size_ok
        self.assertEqual(cons_len, rep.length)      # still the emitted member's length
        self.assertIn(cons_len, (3000, 3020, 3040))

    def test_single_member_cluster_unchanged(self):
        subs = [sub("bc.sub1", 6000, circular=True)]
        cons_len, rep, agreement, size_ok = choose_consensus(
            subs, 0.02, predicted=6000, anchor_tol=0.03)
        self.assertEqual(cons_len, 6000)
        self.assertEqual(cons_len, rep.length)
        self.assertTrue(size_ok)


class TestSizeMatchesAnchor(unittest.TestCase):
    """Re-scoring size after a seam trim: a pre-trim terminal-redundant length fails, but
    the trimmed length that lands on the anchor passes (so it isn't flagged size_conflict)."""

    def test_pre_trim_redundant_length_fails_but_trimmed_passes(self):
        from validation_engine.steps.reconcile import size_matches_anchor
        self.assertFalse(size_matches_anchor(3150, predicted=3000, tol=0.03))   # 5% off
        self.assertTrue(size_matches_anchor(3000, predicted=3000, tol=0.03))    # on the anchor

    def test_no_anchor_is_always_ok(self):
        from validation_engine.steps.reconcile import size_matches_anchor
        self.assertTrue(size_matches_anchor(3150))

    def test_expected_anchor_also_matches(self):
        from validation_engine.steps.reconcile import size_matches_anchor
        self.assertTrue(size_matches_anchor(2970, expected=3000, tol=0.03))     # 1% off


if __name__ == "__main__":
    unittest.main(verbosity=2)

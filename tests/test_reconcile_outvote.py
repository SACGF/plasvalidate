"""Feature 03 - reconcile out-vote fix: the asymmetric tie-break in choose_consensus.

Among clusters EQUALLY tight to a size anchor, prefer the LONGER one over more votes -
mis-assemblies err short (repeat collapse, dimer-halving) and the read-length prediction runs
~0.5-1% low, so a shorter cluster with more members must not out-vote an equally-tight, longer
(more-complete) one. Gated on tight_hits so it only acts INSIDE the tight band; elsewhere the
vote count still decides.

Numbers below are the recorded subsample lengths + read-length predictions from the delivered
comparison_96 reports; the expected picks are the EPI2ME truth lengths (validated by a full
93-barcode replay: 4 recovered, 0 regressions). Pure stdlib - runs under plain Windows Python.

Run:  python -m unittest tests.test_reconcile_outvote -v
"""

from __future__ import annotations

import unittest

from validation_engine.steps.reconcile import SubAssembly, choose_consensus


def _pick(lengths, predicted, expected=None):
    subs = [SubAssembly(f"s{i}", int(v), False, 1) for i, v in enumerate(lengths)]
    res = choose_consensus(subs, 0.02, predicted=predicted, expected=expected, anchor_tol=0.03)
    return None if res is None else res[1].length


class TestOutvoteTieBreak(unittest.TestCase):
    def test_both_in_tight_band_prefers_longer(self):
        # The spec's core scenario: two clusters BOTH inside the 1.5% tight band, votes favour
        # the short one - the fix must pick the longer (true) 7221 over the 2-vote 7076.
        self.assertEqual(_pick([7076, 7076, 7221], predicted=7150), 7221)

    def test_bc13_recovered_to_epi_truth(self):
        # bc13: EPI truth 7221; short cluster 7096 had the votes, 7222 is the true molecule.
        self.assertEqual(_pick([6802, 7067, 7096, 7222], predicted=7187), 7222)

    def test_bc76_recovered_exact(self):
        # bc76: EPI truth 3312 (exact). 3250 out-voted it before the fix.
        self.assertEqual(_pick([2469, 3215, 3250, 3258, 3312, 3312, 3312, 9312], predicted=3266), 3312)

    def test_bc93_recovered_exact(self):
        # bc93: EPI truth 4555 (exact).
        self.assertEqual(_pick([4216, 4328, 4463, 4480, 4481, 4528, 4555, 11694], predicted=4540), 4555)

    def test_bc24_already_handled_by_tight_hits(self):
        # bc24's short cluster (~7027) sits just OUTSIDE the tight band, so tight_hits alone
        # already picks 7218 - the fix must not disturb it. (size-free: expected=None)
        self.assertEqual(_pick([7218, 7044, 7011, 4994], predicted=7152), 7218)

    def test_gating_votes_win_when_not_tight(self):
        # Two clusters equally LOOSE (anchor_score>0) but NEITHER tight: the longer-preference
        # is dormant, so the higher-vote (shorter) cluster still wins - proves the gating.
        # pred 6000: [5850,5850] at 2.5% (loose, not tight) x2 votes vs [6100] at 1.67% x1.
        self.assertEqual(_pick([5850, 5850, 6100], predicted=6000), 5850)

    def test_clear_majority_unaffected(self):
        # A dominant on-anchor cluster still wins over a lone longer outlier (no regression to
        # the common case).
        self.assertEqual(_pick([5000, 5000, 5000, 5200], predicted=5000), 5000)


if __name__ == "__main__":
    unittest.main(verbosity=2)

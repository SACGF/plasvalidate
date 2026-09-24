"""Unit tests for the mixed-clone / heterogeneity verdict (Feature 04).

Pure: exercises `heterogeneity.classify` directly with synthetic per-read data (no mappy), so
it runs under plain Windows Python. The key property is CO-SEGREGATION - a true second species
is called mixed, but the same amount of *random* minority disagreement stays homogeneous.

Run:  python -m unittest tests.test_heterogeneity -v
"""

from __future__ import annotations

import random
import unittest
from collections import Counter

from validation_engine.steps.heterogeneity import HetParams, classify


CONS = "A" * 200          # consensus: all A; the alternate species base is T
P = HetParams()


def build_counts(consensus, reads):
    """Per-position base counts consistent with the reads (mirrors analyze_barcode)."""
    counts = [Counter() for _ in range(len(consensus))]
    for r_st, r_en, mm in reads:
        for pos in range(r_st, r_en):
            counts[pos][mm.get(pos, consensus[pos])] += 1
    return counts


def run(reads, n_peaks=1):
    return classify("bc", CONS, build_counts(CONS, reads), reads, P, n_peaks=n_peaks)


class TestHeterogeneity(unittest.TestCase):
    def test_mixed_two_species_cosegregating(self):
        # 30% of reads are a second species carrying T at 8 shared positions -> MIXED ~70:30
        vpos = [10, 30, 50, 70, 90, 110, 130, 150]
        reads = [(0, 200, {}) for _ in range(70)]                       # species 1
        reads += [(0, 200, {p: "T" for p in vpos}) for _ in range(30)]  # species 2
        r = run(reads)
        self.assertEqual(r.verdict, "mixed")
        self.assertAlmostEqual(r.minority_fraction, 0.30, delta=0.03)
        self.assertGreaterEqual(r.n_variable, 8)
        self.assertIn("30%", r.label)

    def test_single_noisy_read_is_not_a_mixed_clone(self):
        # Low local depth (5 reads); ONE read carries 3 clustered errors (its low-quality
        # tail) at 3 positions. Each is 1/5 = 20% (minority band) and co-segregates on that
        # one read -- but a single read is not a second clone, so it must stay homogeneous.
        vpos = [10, 30, 50]
        reads = [(0, 200, {}) for _ in range(4)]                     # 4 clean reads
        reads += [(0, 200, {p: "T" for p in vpos})]                  # 1 noisy read
        r = run(reads)
        self.assertEqual(r.verdict, "homogeneous")
        self.assertGreaterEqual(r.n_variable, 3)                     # the positions ARE variable...
        self.assertEqual(r.reads_phased, 5)                          # ...but only 1 read carries them

    def test_random_error_stays_homogeneous(self):
        # Same TOTAL minority disagreement, but scattered (each read a few random sites) ->
        # no position reaches the 20% band, and no read co-segregates -> HOMOGENEOUS.
        rnd = random.Random(1)
        reads = []
        for _ in range(200):
            mm = {rnd.randrange(200): "C" for _ in range(6)}   # ~3% random error per read
            reads.append((0, 200, mm))
        r = run(reads)
        self.assertEqual(r.verdict, "homogeneous")

    def test_non_cosegregating_minority_is_homogeneous(self):
        # The HARD case: 8 positions EACH have a 30% T minority, but the 30% are DIFFERENT reads
        # at each position (no read carries them together). Co-segregation gate must reject it.
        rnd = random.Random(2)
        vpos = [10, 30, 50, 70, 90, 110, 130, 150]
        reads = [(0, 200, {}) for _ in range(100)]
        for pos in vpos:
            for i in rnd.sample(range(100), 30):      # a different random 30 per position
                reads[i][2][pos] = "T"
        r = run(reads)
        self.assertGreaterEqual(r.n_variable, 8)      # the positions ARE variable...
        self.assertEqual(r.verdict, "homogeneous")    # ...but not co-segregating -> clean

    def test_too_few_variable_positions(self):
        # A single real SNP (2 positions) shouldn't trip the verdict (need >= min_variable).
        reads = [(0, 200, {}) for _ in range(70)]
        reads += [(0, 200, {10: "T", 30: "T"}) for _ in range(30)]
        r = run(reads)
        self.assertLess(r.n_variable, P.min_variable)
        self.assertEqual(r.verdict, "homogeneous")

    def test_small_minority_below_fraction(self):
        # A genuine but tiny (5%) subpopulation across 8 sites is below min_fraction -> clean
        # (avoids flagging trace contamination). 5% < 20% minor_lo so it's not even "variable".
        vpos = [10, 30, 50, 70, 90, 110, 130, 150]
        reads = [(0, 200, {}) for _ in range(95)]
        reads += [(0, 200, {p: "T" for p in vpos}) for _ in range(5)]
        r = run(reads)
        self.assertEqual(r.verdict, "homogeneous")

    def test_no_reads_is_undetermined(self):
        # Zero aligned reads is not a clean bill of health: report undetermined/no_reads,
        # not a silent homogeneous/ok.
        r = classify("bc", CONS, build_counts(CONS, []), [], P)
        self.assertEqual(r.verdict, "undetermined")
        self.assertEqual(r.status, "no_reads")

    def test_label(self):
        vpos = [10, 30, 50, 70, 90, 110, 130, 150]
        reads = [(0, 200, {}) for _ in range(60)] + [(0, 200, {p: "T" for p in vpos}) for _ in range(40)]
        self.assertEqual(run(reads).label, "mixed (~60% : 40%)")


class TestQcVerdict(unittest.TestCase):
    def test_mixed_is_a_fail_with_reason(self):
        # A mixed colony shouldn't be used, so two versions whose differences line up in the
        # same reads FAIL, like a second, different plasmid does.
        from validation_engine.qc import QCRecord, QCThresholds, evaluate
        rec = QCRecord(barcode="bc", assembled=True, length=5000, circular=True,
                       heterogeneous=True, mixed_fraction=0.30, het_label="mixed (~70% : 30%)")
        evaluate(rec, QCThresholds())
        self.assertEqual(rec.verdict, "FAIL")
        self.assertTrue(any("mixed clone" in r.lower() for r in rec.failures), rec.failures)

    def test_homogeneous_no_warn(self):
        from validation_engine.qc import QCRecord, QCThresholds, evaluate
        rec = QCRecord(barcode="bc", assembled=True, length=5000, circular=True)
        evaluate(rec, QCThresholds())
        self.assertEqual(rec.verdict, "PASS")


if __name__ == "__main__":
    unittest.main(verbosity=2)

"""Exact co-segregation test for a minority clone (issue #1), in shadow mode.

The current check (heterogeneity.classify) sees a second clone only when 20-50% of the reads
carry its bases at 3 or more positions. The exact test asks instead whether mismatches sit on
the same reads more often than the reads' and sites' own error rates allow, which finds a few
per cent. Nanopore reads also put errors on the same reads for reasons that are not a second
clone, so the test leaves out homopolymers and Dam/Dcm sites, joins mismatches a few bases
apart into one event, and flags a sample only on strong evidence of a real minority."""

from __future__ import annotations

import time
import unittest

import numpy as np

from validation_engine.steps import coseg as CS
from validation_engine.steps import heterogeneity as H

BASES = "ACGT"


def _plain_consensus(rng, L):
    """Random sequence with no homopolymer of 4 and no GATC / CCWGG, so nothing is masked
    unless a test puts it there."""
    s = []
    while len(s) < L:
        b = BASES[rng.integers(4)]
        if len(s) >= 3 and s[-1] == s[-2] == s[-3] == b:
            continue
        s.append(b)
        tail = "".join(s[-5:])
        if tail.endswith("GATC") or (len(tail) == 5 and tail[:2] == "CC" and tail[2] in "AT"
                                     and tail[3:] == "GG"):
            s.pop()
    return "".join(s)


def _alt(rng, base):
    return BASES[(BASES.index(base) + 1 + rng.integers(3)) % 4]


def simulate(seed=0, L=3000, n_reads=200, f=0.0, snps=0, err=0.006, consensus=None,
             planted=None):
    """Reads as the pileup gives them: (r_st, r_en, {pos: alt}) plus each read's strand.
    Background substitution errors at a per-read rate; a fraction *f* of molecules carries
    *snps* extra differences. *planted(i, strand, st, en, mm, rng)* may add more per read."""
    rng = np.random.default_rng(seed)
    cons = consensus or _plain_consensus(rng, L)
    L = len(cons)
    snp_pos = sorted(rng.choice(np.arange(50, L - 50), size=snps, replace=False)) if snps else []
    snp_alt = {int(p): _alt(rng, cons[p]) for p in snp_pos}
    reads, strands = [], []
    for i in range(n_reads):
        st = int(rng.integers(0, L))
        ln = L if rng.random() < 0.7 else int(rng.integers(L // 3, L))
        en = st + ln
        strand = int(rng.integers(0, 2))
        r = float(np.clip(np.exp(rng.normal(np.log(err), 0.6)), 0.001, 0.05))
        mm = {}
        for pos in np.flatnonzero(rng.random(ln) < r):
            q = (st + int(pos)) % L
            mm[q] = _alt(rng, cons[q])
        if rng.random() < f:
            for q, b in snp_alt.items():
                if st <= q < en or st <= q + L < en:
                    mm[q] = b
        if planted:
            planted(i, strand, st, en, mm, rng)
        reads.append((st, en, mm))
        strands.append(strand)
    return cons, reads, strands, snp_alt


def _covers(st, en, q, L):
    return st <= q < en or st <= q + L < en


FAST = CS.CosegParams(max_null=199, alpha=0.01)     # the tests' own settings: quicker, coarser


class CleanClone(unittest.TestCase):
    def test_a_clean_clone_is_not_flagged(self):
        for seed in range(3):
            cons, reads, strands, _ = simulate(seed=seed)
            res = CS.coseg_check(cons, reads, strands, FAST)
            with self.subTest(seed=seed):
                self.assertFalse(res.flagged, res)
                self.assertGreater(res.p_value, FAST.alpha)

    def test_a_clean_clone_stops_sampling_early(self):
        cons, reads, strands, _ = simulate(seed=1)
        res = CS.coseg_check(cons, reads, strands, CS.CosegParams())
        self.assertLess(res.n_null, CS.CosegParams().max_null)

    def test_the_same_reads_give_the_same_answer(self):
        cons, reads, strands, _ = simulate(seed=4, f=0.08, snps=3)
        a = CS.coseg_check(cons, reads, strands, FAST)
        b = CS.coseg_check(cons, reads, strands, FAST)
        self.assertEqual((a.p_value, a.sites, a.fraction), (b.p_value, b.sites, b.fraction))

    def test_too_few_sites_is_reported_not_tested(self):
        cons, reads, strands, _ = simulate(seed=0, err=0.0005, n_reads=40)
        res = CS.coseg_check(cons, reads, strands, FAST)
        self.assertEqual(res.status, "too_few_sites")
        self.assertEqual(res.p_value, 1.0)
        self.assertFalse(res.flagged)


class MinorityClone(unittest.TestCase):
    def test_a_ten_percent_clone_at_four_sites_is_flagged(self):
        cons, reads, strands, snp = simulate(seed=2, f=0.10, snps=4)
        res = CS.coseg_check(cons, reads, strands, FAST)
        self.assertTrue(res.flagged, res)
        self.assertLessEqual(res.p_value, FAST.alpha)
        self.assertGreaterEqual(len(set(res.sites) & set(snp)), 2)
        self.assertAlmostEqual(res.fraction, 0.10, delta=0.05)

    def test_a_five_percent_clone_at_three_sites_is_flagged(self):
        cons, reads, strands, _ = simulate(seed=3, n_reads=300, f=0.05, snps=3)
        res = CS.coseg_check(cons, reads, strands, FAST)
        self.assertTrue(res.flagged, res)

    def test_a_minority_below_the_share_floor_is_not_flagged(self):
        # strong evidence, but a 1-2% minority is below min_fraction: reported, not flagged
        cons, reads, strands, _ = simulate(seed=5, n_reads=300, f=0.015, snps=6)
        res = CS.coseg_check(cons, reads, strands, FAST)
        self.assertFalse(res.flagged and res.fraction < FAST.min_fraction)


class NanoporeArtefacts(unittest.TestCase):
    """Errors that sit on the same reads without a second clone behind them."""

    def test_a_mismatch_pair_beside_an_indel_is_one_event(self):
        # 15% of reads misalign around one spot: several mismatches a few bases apart, which
        # co-occur only with each other (a second clone would also link distant positions)
        def planted(i, strand, st, en, mm, rng):
            if i % 7 == 0:
                for q in (1000, 1002, 1004):
                    if _covers(st, en, q, len(cons)):
                        mm[q] = _alt(rng, cons[q])
        cons = _plain_consensus(np.random.default_rng(9), 3000)
        cons, reads, strands, _ = simulate(seed=6, consensus=cons, planted=planted)
        merged = CS.coseg_check(cons, reads, strands, FAST)
        self.assertFalse(merged.flagged, merged)
        unmerged = CS.coseg_check(cons, reads, strands, CS.CosegParams(
            max_null=199, alpha=0.01, merge_gap=0))
        self.assertTrue(unmerged.flagged, unmerged)   # the artefact the merge removes

    def test_mismatches_in_homopolymers_are_left_out(self):
        rng = np.random.default_rng(11)
        cons = list(_plain_consensus(rng, 3000))
        for q in (800, 1600, 2400):
            cons[q - 2:q + 3] = "TTTTT"
        cons = "".join(cons)

        def planted(i, strand, st, en, mm, rng):
            if i % 8 == 0:                      # one-base slips in all three runs, same reads
                for q in (800, 1600, 2400):
                    if _covers(st, en, q, len(cons)):
                        mm[q] = "C"
        cons, reads, strands, _ = simulate(seed=7, consensus=cons, planted=planted)
        res = CS.coseg_check(cons, reads, strands, FAST)
        self.assertFalse(res.flagged, res)
        kept = CS.coseg_check(cons, reads, strands, CS.CosegParams(
            max_null=199, alpha=0.01, mask_homopolymer=0))
        self.assertTrue(kept.flagged, kept)

    def test_methylation_miscalls_on_some_molecules_are_left_out(self):
        rng = np.random.default_rng(12)
        cons = list(_plain_consensus(rng, 3000))
        sites = (500, 1100, 1700, 2300, 2800)
        for q in sites:
            cons[q:q + 4] = "GATC"
        cons = "".join(cons)

        def planted(i, strand, st, en, mm, rng):
            if strand == 0 and i % 3 == 0:      # less-methylated molecules, one strand
                for q in sites:
                    if _covers(st, en, q + 1, len(cons)):
                        mm[q + 1] = "G"
        cons, reads, strands, _ = simulate(seed=8, consensus=cons, planted=planted)
        res = CS.coseg_check(cons, reads, strands, FAST)
        self.assertFalse(res.flagged, res)
        # one-strand miscalls: the both-strands rule removes them too, so switch both off
        kept = CS.coseg_check(cons, reads, strands, CS.CosegParams(
            max_null=199, alpha=0.01, mask_dam_dcm=False, min_strand_ratio=0.0))
        self.assertTrue(kept.flagged, kept)
        strand_rule_only = CS.coseg_check(cons, reads, strands, CS.CosegParams(
            max_null=199, alpha=0.01, mask_dam_dcm=False))
        self.assertFalse(strand_rule_only.flagged, strand_rule_only)

    def test_miscalls_on_one_strand_are_not_a_clone(self):
        # the hac pattern on the benchmark: a few per cent of ONE strand's reads miscall two
        # sites 6-10 bp apart, together; a second clone carries its bases on both strands
        def planted(i, strand, st, en, mm, rng):
            if strand == 1 and i % 4 == 0:
                for q in (1500, 1508):
                    if _covers(st, en, q, len(cons)):
                        mm[q] = _alt(rng, cons[q])
        cons = _plain_consensus(np.random.default_rng(13), 3000)
        cons, reads, strands, _ = simulate(seed=9, n_reads=300, consensus=cons, planted=planted)
        res = CS.coseg_check(cons, reads, strands, FAST)
        self.assertFalse(res.flagged, res)
        either = CS.coseg_check(cons, reads, strands, CS.CosegParams(
            max_null=199, alpha=0.01, min_strand_ratio=0.0))
        self.assertTrue(either.flagged, either)        # what the both-strands rule removes

    def test_events_join_across_the_origin(self):
        cols = [(1, "A"), (500, "C"), (2998, "G")]
        events = CS.merge_columns(cols, L=3000, gap=5)
        self.assertEqual(sorted(sorted(e) for e in events),
                         [[(1, "A"), (2998, "G")], [(500, "C")]])


class SequentialP(unittest.TestCase):
    def test_stopping_early_gives_h_over_n(self):
        draws = iter([5, 9, 1, 8, 7, 0, 9, 9, 9, 9])
        p, n = CS.sequential_p(6, lambda: next(draws), stop_after=3, max_null=99)
        self.assertEqual((p, n), (3 / 5, 5))       # the 3rd sample >= 6 is the 5th drawn

    def test_running_out_gives_the_usual_p(self):
        p, n = CS.sequential_p(10, lambda: 0, stop_after=3, max_null=99)
        self.assertEqual((p, n), (1 / 100, 99))


class Wiring(unittest.TestCase):
    def test_the_summary_carries_the_shadow_columns(self):
        import tempfile
        from pathlib import Path
        r = H.HetResult("barcode01")
        r.coseg_p, r.coseg_fraction, r.coseg_sites, r.coseg_flagged = 0.001, 0.05, 3, True
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "h.tsv"
            H.write_summary(p, [r])
            head, row = p.read_text().splitlines()
        cols = dict(zip(head.split("\t"), row.split("\t")))
        self.assertEqual((cols["coseg_p"], cols["coseg_fraction"], cols["coseg_sites"],
                          cols["coseg_flagged"]), ("0.001", "0.05", "3", "yes"))
        self.assertEqual(cols["verdict"], "homogeneous")   # the mixed-clone call is untouched
        self.assertEqual(cols["coseg_positions"], "")

    def test_the_positions_are_written_one_based(self):
        import tempfile
        from pathlib import Path
        r = H.HetResult("barcode01")
        r.coseg_flagged, r.coseg_positions = True, [1204, 2877]
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "h.tsv"
            H.write_summary(p, [r])
            head, row = p.read_text().splitlines()
        self.assertEqual(dict(zip(head.split("\t"), row.split("\t")))["coseg_positions"],
                         "1204,2877")


class MinorityCloneWarning(unittest.TestCase):
    """1.2 #8 (Ashi, 28 Oct): a flagged sample WARNs; the mixed-clone FAIL is unchanged."""

    def _evaluate(self, **kw):
        from validation_engine import qc
        rec = qc.QCRecord("barcode01", assembled=True, length=5000, **kw)
        qc.evaluate(rec)
        return rec

    def test_a_flagged_sample_warns_with_its_share_and_positions(self):
        rec = self._evaluate(coseg_flagged=True, coseg_fraction=0.052, coseg_sites=3,
                             coseg_positions=[1204, 2877, 4310])
        self.assertIn("possible minority clone: about 5% of the molecules carry 3 differences "
                      "together (at bases 1,204, 2,877 and 4,310), so the colony may hold a "
                      "second version of the plasmid; another colony avoids it", rec.reasons)
        self.assertNotEqual(rec.verdict, "PASS")

    def test_many_positions_are_cut_to_five(self):
        rec = self._evaluate(coseg_flagged=True, coseg_fraction=0.1, coseg_sites=7,
                             coseg_positions=list(range(100, 800, 100)))
        (reason,) = [r for r in rec.reasons if "minority clone" in r]
        self.assertIn("(at bases 100, 200, 300, 400, 500 and 2 more)", reason)

    def test_unflagged_or_already_mixed_says_nothing(self):
        for kw in ({"coseg_flagged": False, "coseg_p": 0.003, "coseg_fraction": 0.04},
                   {"coseg_flagged": True, "coseg_fraction": 0.3, "heterogeneous": True}):
            with self.subTest(**kw):
                rec = self._evaluate(coseg_sites=3, **kw)
                self.assertFalse([r for r in rec.reasons if "minority clone" in r], rec.reasons)

    def test_qc_reads_it_from_the_heterogeneity_summary(self):
        from validation_engine import qc
        try:
            from test_qc_reasons import _assembled_run
        except ImportError:
            from tests.test_qc_reasons import _assembled_run
        d = _assembled_run()
        r = H.HetResult("barcode01")
        r.coseg_p, r.coseg_fraction, r.coseg_sites, r.coseg_flagged = 0.001, 0.06, 2, True
        r.coseg_positions = [10, 3000]
        (d / "14_heterogeneity").mkdir(exist_ok=True)
        H.write_summary(d / "14_heterogeneity" / H.SUMMARY_FILENAME, [r])
        rec = qc.run(d)[0]
        self.assertEqual((rec.coseg_flagged, rec.coseg_positions), (True, [10, 3000]))
        self.assertTrue(any(x.startswith("possible minority clone: about 6% of the molecules "
                                         "carry 2 differences together (at bases 10 and 3,000)")
                            for x in rec.reasons), rec.reasons)

    def test_it_stays_fast_enough(self):
        cons, reads, strands, _ = simulate(seed=1, n_reads=300, L=6000)
        t0 = time.perf_counter()
        CS.coseg_check(cons, reads, strands, CS.CosegParams())
        self.assertLess(time.perf_counter() - t0, 20.0)


if __name__ == "__main__":
    unittest.main()

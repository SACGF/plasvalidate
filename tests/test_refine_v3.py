"""V3 refine: which reads, and the cleaner strand at a homopolymer (S4, off by default).

Refine took the first ~1000x of reads in the file, which is whatever order the basecaller wrote
them, and pooled both strands' votes. On the benchmark that decided knife-edge homopolymers by
luck: FBC27807 barcode20 needed G8 -> G9 and came out right only for the reads that happened to
come first, and FBC24981 barcode24 lost a correct A9 because the reverse strand under-reads
that run (T9 in 4% of those reads, A9 in 68% of the forward ones) and pooled, 61% of reads skip
a base.

V3: reads in a fixed pseudo-random order (a hash of the read ID), whole-plasmid reads first, up
to ~600x of aligned bases from each strand; the same pooled vote; then S4, which re-calls each
homopolymer's length from the strand whose per-read run lengths are most concentrated.

Run:  python -m unittest tests.test_refine_v3 -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from tests._support import requires_mappy
from validation_engine.steps import refine


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _rc(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


class TestV3Order(unittest.TestCase):
    def test_whole_plasmid_reads_come_first_in_a_fixed_order(self):
        L = 5000
        reads = [(f"r{i}", "A" * (L if i % 3 == 0 else 1200)) for i in range(30)]
        a = refine._v3_order(reads, L, key=lambda r: r[0], length=lambda r: len(r[1]))
        b = refine._v3_order(list(reversed(reads)), L, key=lambda r: r[0],
                             length=lambda r: len(r[1]))
        self.assertEqual([r[0] for r in a], [r[0] for r in b])        # input order doesn't matter
        whole = [len(r[1]) == L for r in a]
        self.assertEqual(whole, sorted(whole, reverse=True))          # whole-plasmid first
        self.assertNotEqual([r[0] for r in a if len(r[1]) == L],      # not just file order
                            [r[0] for r in reads if len(r[1]) == L])


class TestCleanerStrand(unittest.TestCase):
    LEFT, RIGHT = "GATCCTAGCATGCTTG", "GAGGACACAATCTTCG"

    def _plasmid(self, run):
        return _plain(1500, 1) + self.LEFT + "A" * run + self.RIGHT + _plain(1500, 2)

    def _reads(self):
        # forward reads mostly A9; reverse reads smeared short, as barcode24's T run is
        reads = []
        for n, run in ((70, 9), (28, 8), (2, 10)):
            reads += [self._plasmid(run)] * n
        for n, run in ((32, 5), (25, 6), (6, 7), (31, 8), (4, 9)):
            reads += [_rc(self._plasmid(run))] * n
        return reads

    def test_a_run_is_recalled_from_the_cleaner_strand(self):
        cons, edits = refine._s4_cleaner_strand(self._plasmid(8), self._reads())
        self.assertEqual(cons, self._plasmid(9))
        self.assertEqual([(e[1], e[2]) for e in edits], [(8, 9)])

    def test_a_run_both_strands_agree_on_is_left_alone(self):
        reads = [self._plasmid(9)] * 60 + [_rc(self._plasmid(9))] * 60
        cons, edits = refine._s4_cleaner_strand(self._plasmid(9), reads)
        self.assertEqual((cons, edits), (self._plasmid(9), []))

    def test_too_few_reads_on_both_strands_changes_nothing(self):
        reads = [self._plasmid(9)] * 5 + [_rc(self._plasmid(5))] * 5
        cons, _ = refine._s4_cleaner_strand(self._plasmid(8), reads)
        self.assertEqual(cons, self._plasmid(8))


class TestCallsFollowTheEdit(unittest.TestCase):
    def test_positions_after_a_longer_run_shift_by_one(self):
        calls = [(i, 100, 1.0) for i in range(20)]
        out = refine._shift_calls(calls, [(5, 3, 4, 0.9)])     # run at 5..7 grows to 5..8
        self.assertEqual([p for p, _, _ in out][:9], [0, 1, 2, 3, 4, 5, 6, 7, 9])
        self.assertEqual(out[-1][0], 20)

    def test_positions_after_a_shorter_run_shift_back(self):
        calls = [(i, 100, 1.0) for i in range(20)]
        out = refine._shift_calls(calls, [(5, 4, 3, 0.9)])     # run at 5..8 shrinks to 5..7
        self.assertEqual([p for p, _, _ in out][:8], [0, 1, 2, 3, 4, 5, 6, 7])
        self.assertEqual(out[-1][0], 18)
        self.assertEqual(len(out), 19)                          # the dropped base's row goes


@requires_mappy
class TestRefineV3(unittest.TestCase):
    def test_each_strand_is_filled_to_its_share_and_no_further(self):
        # 300 forward and 60 reverse whole-plasmid reads; at 20x per strand V3 takes ~20 of
        # each and stops, not the first 40 forward reads or all 360
        truth = _plain(3000, 11)
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{truth}\n")
        rng = random.Random(12)
        with open(d / "bc.fastq", "w") as fh:
            for i in range(360):
                k = rng.randrange(len(truth))
                r = truth[k:] + truth[:k]
                if i >= 300:
                    r = _rc(r)
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        res = refine.refine_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out",
                                    selection="v3", strand_x=20.0)
        self.assertGreaterEqual(res.reads_used, 38)
        self.assertLessEqual(res.reads_used, 44)

    def test_refine_keeps_a_run_the_reverse_strand_under_reads(self):
        t = TestCleanerStrand()
        truth = t._plasmid(9)
        d = Path(tempfile.mkdtemp())
        (d / "bc.fasta").write_text(f">bc\n{truth}\n")
        rng = random.Random(3)
        with open(d / "bc.fastq", "w") as fh:
            for i, r in enumerate(t._reads() * 3):
                k = rng.randrange(len(r))
                rot = r[k:] + r[:k]
                fh.write(f"@r{i}\n{rot}\n+\n{'I' * len(rot)}\n")
        today = refine.refine_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "today")
        v3 = refine.refine_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "v3",
                                   selection="v3", s4=True)
        seq = lambda res: refine._load_single_fasta(res.output)[1]
        self.assertNotIn(truth, seq(today) + seq(today))       # pooled drops a base, as on bc24
        self.assertIn(seq(v3), truth + truth)                   # V3 keeps A9
        self.assertEqual(len(seq(v3)), len(truth))


if __name__ == "__main__":
    unittest.main()

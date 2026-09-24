"""Unit tests for the read-guided consensus (Feature 13).

The mappy/pyabpoa path runs only in WSL, so these exercise the PURE logic (full-length
read selection, the attempt gate, seed choice, circular-seam trim) and the ORCHESTRATION
in build_read_consensus with injected orient/POA fakes — the parts that decide whether a
size_conflict is recovered or stays honestly failed, none of which need mappy or pyabpoa.

Run:  python -m unittest tests.test_read_consensus -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine.steps.read_consensus import (
    ReadConsensusParams,
    build_read_consensus,
    circularize,
    pick_seed,
    reads_wrap,
    select_full_length,
    should_attempt,
)

P = ReadConsensusParams()
RND = random.Random(7)


def rand_seq(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


def write_fastq(path: Path, reads: list[tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in reads:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


class TestPureLogic(unittest.TestCase):
    def test_select_full_length_windows_on_predicted(self):
        predicted = 1000
        reads = ([("full%d" % i, rand_seq(1000)) for i in range(5)]
                 + [("short", rand_seq(400)), ("dimer", rand_seq(2100))])
        n_full, picked = select_full_length(reads, predicted, P)
        names = {n for n, _ in picked}
        self.assertEqual(n_full, 5)                   # true count
        self.assertEqual(len(picked), 5)              # the 5 full-length only
        self.assertNotIn("short", names)              # 0.4x -> excluded
        self.assertNotIn("dimer", names)              # 2.1x -> excluded

    def test_select_full_length_caps_and_sorts(self):
        p = ReadConsensusParams(max_reads=3)
        reads = [("r%d" % i, rand_seq(900 + i * 10)) for i in range(6)]   # all in-window
        n_full, picked = select_full_length(reads, 1000, p)
        self.assertEqual(n_full, 6)                   # TRUE count, un-capped
        self.assertEqual(len(picked), 3)              # POA input capped
        # nearest the in-window median (925 bp) first: 920 and 930, then 910 (tied with 940,
        # kept first by the stable sort over the input order)
        self.assertEqual([len(s) for _, s in picked], [920, 930, 910])

    def test_long_chimeras_do_not_crowd_out_the_full_length_peak(self):
        # barcode75: ~7,000 full-length reads at ~4,670 bp, plus a tail of chimeras up to the
        # 1.5x window edge. Taking the LONGEST reads filled the 60-read POA input with those
        # chimeras and gave 6-7 kb drafts on every flow cell.
        p = ReadConsensusParams(max_reads=60)
        reads = ([("full%d" % i, rand_seq(1000 + (i % 11) - 5)) for i in range(200)]
                 + [("chim%d" % i, rand_seq(1300 + i * 6)) for i in range(30)])
        n_full, picked = select_full_length(reads, 1000, p)
        self.assertEqual(n_full, 230)
        self.assertEqual(len(picked), 60)
        self.assertFalse([n for n, _ in picked if n.startswith("chim")])

    def test_selection_follows_the_reads_not_a_rough_anchor(self):
        # An operator's size of 1,150 must not pull the POA input off the reads' own peak.
        p = ReadConsensusParams(max_reads=20)
        reads = ([("full%d" % i, rand_seq(1000 + (i % 5) - 2)) for i in range(100)]
                 + [("long%d" % i, rand_seq(1150 + i)) for i in range(20)])
        _, picked = select_full_length(reads, 1150, p)
        self.assertFalse([n for n, _ in picked if n.startswith("long")])

    def test_full_length_gate_uses_true_count_not_capped(self):
        # Regression: a high-depth barcode. 80 full-length reads are capped to 60 for the
        # POA input, but the min_fraction gate must divide the TRUE 80 (80/500 = 0.16 >=
        # 0.15), not the capped 60 (60/500 = 0.12 < 0.15) which wrongly rejected it.
        p = ReadConsensusParams(max_reads=60, min_reads=10, min_fraction=0.15)
        reads = ([("full%d" % i, rand_seq(1000)) for i in range(80)]
                 + [("short%d" % i, rand_seq(300)) for i in range(420)])
        n_full, picked = select_full_length(reads, 1000, p)
        self.assertEqual(n_full, 80)                  # true count preserved
        self.assertEqual(len(picked), 60)            # POA input still bounded
        self.assertTrue(should_attempt(n_full, len(reads), p))        # accepted on true count
        self.assertFalse(should_attempt(len(picked), len(reads), p))  # old capped count would reject

    def test_should_attempt_gate(self):
        p = ReadConsensusParams(min_reads=10, min_fraction=0.15)
        self.assertTrue(should_attempt(12, 20, p))            # enough + 60%
        self.assertFalse(should_attempt(9, 20, p))            # too few reads
        self.assertFalse(should_attempt(12, 200, p))          # 6% < 15% fraction

    def test_pick_seed_is_median_length(self):
        reads = [("a", "A" * 900), ("b", "A" * 1000), ("c", "A" * 1100)]
        self.assertEqual(pick_seed(reads)[0], "b")
        self.assertIsNone(pick_seed([]))

    def test_reads_wrap_needs_most_reads_rotated(self):
        self.assertTrue(reads_wrap([400, 30, 900, 610, 55], 1000, P))    # 4 of 5 beyond 50 bp
        self.assertFalse(reads_wrap([0, 20, 990, 400, 7], 1000, P))      # 1 of 5
        self.assertFalse(reads_wrap([], 1000, P))

    def test_a_linear_molecule_is_not_called_circular(self):
        # rapid-kit reads of a LINEAR molecule run from a random cut to either end, so about
        # half of them need a rotation (0.42-0.58 in the adversarial review's simulation);
        # a circle's reads are 0.85-0.97 rotated
        self.assertFalse(reads_wrap([0, 5, 510, 3, 490, 700, 2, 8, 300, 260], 1000, P))   # 6 of 10
        self.assertTrue(reads_wrap([0, 510, 480, 700, 900, 300, 260, 150, 620, 810], 1000, P))

    def test_circularize_trims_terminal_overlap(self):
        body = rand_seq(1000)
        seamed = body + body[:25]                     # start duplicated at the end
        seq, circular = circularize(seamed, P.overlap_cap)
        self.assertEqual(seq, body)
        self.assertTrue(circular)

    def test_circularize_noop_without_overlap(self):
        body = rand_seq(1000)
        seq, circular = circularize(body, P.overlap_cap)
        self.assertEqual(seq, body)
        self.assertFalse(circular)


class TestOrchestration(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.reads = self.tmp / "bc.fastq"

    def _fake_orient(self, ret, offsets=()):
        def orient(full_length, seed, p, offsets_out=None):
            if offsets_out is not None:
                offsets_out.extend(offsets)
            return ret
        return orient

    def test_reads_that_wrap_the_circle_make_it_circular(self):
        # barcode75: POA consensus 4,693 bp with a 3 bp overhang, too short for a seam trim,
        # but ~7,000 full-length reads start all round the circle. A linear molecule's reads
        # would all start at its one end.
        body = rand_seq(1000)
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)])
        spread = [37, 480, 910, 250, 700, 5, 620, 130, 820, 390, 560]
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([body] * 12, spread),
                                 poa=lambda oriented: body + "ACG")
        self.assertEqual(r.status, "ok")
        self.assertTrue(r.circular)
        self.assertEqual(r.sequence, body + "ACG")      # no seam to trim; refine settles it

    def test_reads_from_one_end_do_not(self):
        body = rand_seq(1000)
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([body] * 12, [0, 3, 998, 1, 12] * 2),
                                 poa=lambda oriented: body + "ACG")
        self.assertFalse(r.circular)

    def test_happy_path_builds_circular_draft(self):
        body = rand_seq(1000)
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)]
                    + [("s%d" % i, rand_seq(300)) for i in range(3)])
        r = build_read_consensus(
            "bc", self.reads, predicted=1000,
            orient=self._fake_orient([body] * 12),
            poa=lambda oriented: body + body[:25])     # POA emits a seamed consensus
        self.assertEqual(r.status, "ok")
        self.assertEqual(r.sequence, body)             # seam trimmed
        self.assertTrue(r.circular)
        self.assertEqual(r.length, 1000)
        self.assertEqual(r.n_full_length, 12)

    def test_no_prediction_is_skipped(self):
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)])
        r = build_read_consensus("bc", self.reads, predicted=None,
                                 orient=self._fake_orient([]), poa=lambda o: "")
        self.assertEqual(r.status, "no_prediction")

    def test_too_few_full_length(self):
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(4)]
                    + [("s%d" % i, rand_seq(300)) for i in range(20)])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([]), poa=lambda o: "x")
        self.assertEqual(r.status, "too_few_full_length")
        self.assertIsNone(r.sequence)

    def test_poa_failure_is_honest(self):
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([rand_seq(1000)] * 12),
                                 poa=lambda oriented: None)     # POA produced nothing
        self.assertEqual(r.status, "poa_failed")
        self.assertIsNone(r.sequence)

    def test_no_reads(self):
        write_fastq(self.reads, [])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([]), poa=lambda o: "x")
        self.assertEqual(r.status, "no_reads")


if __name__ == "__main__":
    unittest.main(verbosity=2)


try:
    import mappy  # noqa: F401
    HAVE_MAPPY = True
except ImportError:
    HAVE_MAPPY = False


@unittest.skipUnless(HAVE_MAPPY, "needs mappy")
class TestOrientReadsWithMappy(unittest.TestCase):
    def test_offsets_are_on_the_consensus_scale(self):
        from validation_engine.steps.read_consensus import orient_reads
        seed = rand_seq(3000)
        reads = []
        for k in (600, 1500, 2400):
            rot = seed[k:] + seed[:k]
            reads.append((f"r{k}", rot + rot[:300]))          # 3,300 bp: a little over one turn
        offsets: list = []
        oriented = orient_reads(reads, seed, P, offsets_out=offsets)
        self.assertEqual(len(oriented), 4)                    # the seed plus the three reads
        for got, k in zip(offsets, (600, 1500, 2400)):
            # each read's cut is (3000 - k) bases in, expressed on the 3,000 bp consensus
            self.assertLess(abs(got - (3000 - k) % 3000), 40, (got, k))


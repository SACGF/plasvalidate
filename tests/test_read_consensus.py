"""Unit tests for the read-guided consensus (Feature 13).

Most of these exercise the PURE logic (full-length read selection, the attempt gate, seed
choice, the window cuts) and the ORCHESTRATION in build_read_consensus with injected
orient/POA fakes: the parts that decide whether a size_conflict is recovered or stays
honestly failed, none of which need mappy or pyabpoa. The rest run the real mappy + abPOA
path on simulated reads (a tandem-repeat plasmid, a plain one, a linear molecule) and check
the draft and its memory.

Run:  python -m unittest tests.test_read_consensus -v
"""

from __future__ import annotations

import gzip
import random
import statistics
import subprocess
import sys
import tempfile
import textwrap
import unittest
from collections import namedtuple
from pathlib import Path

from tests._support import requires, temp_dir
from validation_engine.steps import read_consensus as rc
from validation_engine.steps.read_consensus import (
    ReadConsensusParams,
    build_read_consensus,
    pick_seed,
    reads_wrap,
    select_full_length,
    should_attempt,
    window_bounds,
    window_segments,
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


def _old_select_full_length(records, predicted, p):
    """The full-length read choice as it was before it streamed: every read held, then sorted."""
    lo, hi = p.window_low * predicted, p.window_high * predicted
    picked = []
    for rec in records:
        name, seq = rec if isinstance(rec, tuple) else ("", rec.seq)
        if lo <= len(seq) <= hi:
            picked.append((name, seq))
    if picked:
        peak = statistics.median(len(s) for _, s in picked)
        picked.sort(key=lambda ns: abs(len(ns[1]) - peak))
    return len(picked), picked[: p.max_reads]


class TestStreamedSelection(unittest.TestCase):
    """The full-length reads used to be picked from list(iter_records(...)): the whole barcode
    in memory. They now come from two passes over the file, the lengths then the reads."""

    def test_the_same_reads_as_the_held_version(self):
        rng = random.Random(3)
        for trial in range(40):
            predicted = rng.choice((800, 1000, 1200))
            # lengths drawn from a few values, so distances to the peak often tie
            reads = [(f"r{i}", "A" * rng.choice((300, 700, 850, 990, 1000, 1010, 1100,
                                                 1499, 1500, 1501, 2100)))
                     for i in range(rng.randrange(0, 120))]
            for max_reads in (1, 5, 60):
                p = ReadConsensusParams(max_reads=max_reads)
                with self.subTest(trial=trial, max_reads=max_reads):
                    self.assertEqual(select_full_length(reads, predicted, p),
                                     _old_select_full_length(reads, predicted, p))

    def test_build_takes_the_same_reads_from_the_file(self):
        rng = random.Random(4)
        reads = [(f"r{i}", rand_seq(rng.choice((400, 950, 1000, 1000, 1040, 1300))))
                 for i in range(150)]
        path = temp_dir(self) / "bc.fastq.gz"
        with gzip.open(path, "wt") as fh:
            for name, seq in reads:
                fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")
        seen = []

        def orient(full_length, seed, p, offsets_out=None, anchor=0):
            seen.extend(full_length)
            return [seed]

        r = build_read_consensus("bc", path, predicted=1000, orient=orient,
                                 poa=lambda o, origin: o[0])
        n_full, want = _old_select_full_length(reads, 1000, P)
        self.assertEqual(r.n_full_length, n_full)
        self.assertEqual([s for _, s in seen], [s for _, s in want])

    def test_memory_does_not_grow_with_the_reads(self):
        import tracemalloc

        def peak(n):
            path = temp_dir(self) / "bc.fastq"
            write_fastq(path, [(f"r{i}", rand_seq(1000 if i % 2 else 300)) for i in range(n)])
            tracemalloc.start()
            build_read_consensus("bc", path, predicted=1000,
                                 orient=lambda f, seed, p, offsets_out=None, anchor=0: [seed],
                                 poa=lambda o, origin: o[0])
            top = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
            return top

        small, big = peak(500), peak(4000)          # ~0.3 and ~2.6 Mb of reads
        # holding the reads costs over 2 bytes a base, ~5 MB more for the extra 3,500 reads;
        # a length per full-length read costs ~0.1 MB
        self.assertLess(big - small, 1_000_000)


Hit = namedtuple("Hit", "r_st r_en q_st q_en cigar")


class TestWindowCuts(unittest.TestCase):
    """Where each rotated read is cut for the windowed POA: by its own alignment to the
    rotated seed, at every window end it crosses."""

    def test_window_bounds(self):
        self.assertEqual(window_bounds(3000, 1000), [0, 1000, 2000, 3000])
        self.assertEqual(window_bounds(3400, 1000), [0, 1000, 2000, 3400])  # 400 bp merged
        self.assertEqual(window_bounds(3500, 1000), [0, 1000, 2000, 3000, 3500])
        self.assertEqual(window_bounds(700, 1000), [0, 700])

    def test_a_window_also_ends_at_the_seeds_origin(self):
        self.assertEqual(window_bounds(3000, 1000, origin=2400),
                         [0, 1000, 2400, 3000])                 # 400 bp before it merged
        self.assertEqual(window_bounds(3000, 1000, origin=1200),
                         [0, 1200, 2200, 3000])
        self.assertEqual(window_bounds(3000, 1000, origin=0), [0, 1000, 2000, 3000])
        self.assertEqual(window_bounds(3000, 1000, origin=300), [0, 300, 1300, 2300, 3000])

    def test_cuts_follow_the_alignment_through_indels(self):
        bounds = [0, 100, 200, 300]
        # 50 matched, 10 inserted, 100 matched (seed 50-150), 20 deleted (seed 150-170), 130
        # matched
        hit = Hit(0, 300, 0, 290, [(50, 0), (10, 1), (100, 0), (20, 2), (130, 0)])
        # seed 100 -> read 110 (after the insertion); seed 200 -> read 190 (after the deletion)
        self.assertEqual(window_segments(hit, 290, bounds),
                         {0: (0, 110), 1: (110, 190), 2: (190, 290)})

    def test_an_insertion_at_a_window_end_goes_with_the_window_before(self):
        bounds = [0, 100, 200]
        hit = Hit(0, 200, 0, 205, [(100, 0), (5, 1), (100, 0)])
        self.assertEqual(window_segments(hit, 205, bounds), {0: (0, 105), 1: (105, 205)})

    def test_a_deleted_window_end_takes_the_base_after(self):
        bounds = [0, 100, 200]
        hit = Hit(0, 200, 0, 180, [(90, 0), (20, 2), (90, 0)])     # seed 90-110 missing
        self.assertEqual(window_segments(hit, 180, bounds), {0: (0, 90), 1: (90, 180)})

    def test_an_alignment_that_stops_on_a_window_end_reaches_it(self):
        bounds = [0, 100, 200, 300]
        # a chimera: seed 0-200, then 100 bases from elsewhere
        hit = Hit(0, 200, 0, 200, [(200, 0)])
        self.assertEqual(window_segments(hit, 300, bounds), {0: (0, 100), 1: (100, 200)})

    def test_the_longest_forward_hit_is_used(self):
        H = namedtuple("H", "strand q_st q_en")
        hits = [H(1, 0, 300), H(-1, 0, 900), H(1, 100, 800), H(1, 500, 600)]
        self.assertEqual(rc._longest_forward(hits), H(1, 100, 800))
        self.assertIsNone(rc._longest_forward([H(-1, 0, 900)]))

    def test_a_window_the_read_lacks_entirely_gets_no_piece(self):
        bounds = [0, 100, 200, 300]
        hit = Hit(0, 300, 0, 180, [(90, 0), (120, 2), (90, 0)])    # seed 90-210 missing
        self.assertEqual(window_segments(hit, 180, bounds), {0: (0, 90), 2: (90, 180)})

    def test_a_read_whose_ends_are_left_unaligned_runs_to_them(self):
        bounds = [0, 100, 200, 300]
        # cut at the anchor, so it runs the seed's length; minimap2 left a few bases unaligned
        hit = Hit(12, 290, 3, 281, [(278, 0)])
        self.assertEqual(window_segments(hit, 285, bounds, edge=30),
                         {0: (0, 91), 1: (91, 191), 2: (191, 285)})
        # even when the CIGAR itself reaches the seed's start
        at_start = Hit(0, 300, 4, 300, [(296, 0), (4, 2)])
        self.assertEqual(window_segments(at_start, 303, bounds, edge=30),
                         {0: (0, 104), 1: (104, 204), 2: (204, 303)})

    def test_a_window_the_read_does_not_reach_gets_no_piece(self):
        bounds = [0, 100, 200, 300]
        # stops further from the ends than the edge
        far = Hit(40, 260, 3, 223, [(220, 0)])
        self.assertEqual(window_segments(far, 226, bounds, edge=30), {1: (63, 163)})
        # or has more of its own beyond the alignment (a chimera's other part)
        clipped = Hit(12, 290, 80, 358, [(278, 0)])
        self.assertEqual(window_segments(clipped, 400, bounds, edge=30), {1: (168, 268)})

    def test_the_anchor_is_in_unique_sequence(self):
        rng = random.Random(9)
        unique = "".join(rng.choice("ACGT") for _ in range(1500))
        unit = "".join(rng.choice("ACGT") for _ in range(240))
        seed = unit * 10 + unique + unit * 15                 # unique sequence at 2400-3900
        a = rc.unique_anchor(seed)
        self.assertGreaterEqual(a, 2400 + 400)                # its 1 kb window inside it
        self.assertLessEqual(a, 3900 - 400)
        # no repeat: the first window's centre; a window is a quarter of a short seed
        self.assertEqual(rc.unique_anchor(rand_seq(5000)), 500)
        self.assertEqual(rc.unique_anchor(rand_seq(2000)), 250)
        self.assertEqual(rc.unique_anchor("ACGT" * 10), 0)      # too short to say


class TestOrchestration(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.reads = self.tmp / "bc.fastq"

    def _fake_orient(self, ret, offsets=()):
        def orient(full_length, seed, p, offsets_out=None, anchor=0):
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
                                 poa=lambda oriented, origin: body + "ACG")
        self.assertEqual(r.status, "ok")
        self.assertTrue(r.circular)
        self.assertEqual(r.sequence, body + "ACG")      # no seam to trim; refine settles it

    def test_reads_from_one_end_do_not(self):
        body = rand_seq(1000)
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([body] * 12, [0, 3, 998, 1, 12] * 2),
                                 poa=lambda oriented, origin: body + "ACG")
        self.assertFalse(r.circular)

    def test_happy_path_builds_circular_draft(self):
        body = rand_seq(1000)
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)]
                    + [("s%d" % i, rand_seq(300)) for i in range(3)])
        spread = [37, 480, 910, 250, 700, 505, 620, 130, 820, 390, 560]
        r = build_read_consensus(
            "bc", self.reads, predicted=1000,
            orient=self._fake_orient([body] * 12, spread),
            poa=lambda oriented, origin: body)
        self.assertEqual(r.status, "ok")
        self.assertEqual(r.sequence, body)
        self.assertTrue(r.circular)
        self.assertEqual(r.length, 1000)
        self.assertEqual(r.n_full_length, 12)

    def test_a_draft_that_starts_inside_a_tandem_array_keeps_every_unit(self):
        # The draft is built round the circle, so it has no seam. One whose origin falls
        # inside a tandem array starts and ends with the same repeat unit, and the old seam
        # trim took that for an overlap and cut a whole 240 bp unit out of a correct draft.
        unit = rand_seq(240)
        body = unit * 3 + rand_seq(2000) + unit * 3
        write_fastq(self.reads, [("f%d" % i, rand_seq(len(body))) for i in range(12)])
        spread = [37, 480, 910, 250, 700, 505, 620, 130, 820, 390, 560]
        r = build_read_consensus("bc", self.reads, predicted=len(body),
                                 orient=self._fake_orient([body] * 12, spread),
                                 poa=lambda oriented, origin: body)
        self.assertEqual(r.sequence, body)
        self.assertEqual(r.length, len(body))

    def test_no_prediction_is_skipped(self):
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)])
        r = build_read_consensus("bc", self.reads, predicted=None,
                                 orient=self._fake_orient([]), poa=lambda o, origin: "")
        self.assertEqual(r.status, "no_prediction")

    def test_too_few_full_length(self):
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(4)]
                    + [("s%d" % i, rand_seq(300)) for i in range(20)])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([]), poa=lambda o, origin: "x")
        self.assertEqual(r.status, "too_few_full_length")
        self.assertIsNone(r.sequence)

    def test_full_length_reads_must_be_a_real_share_of_all_reads(self):
        # 12 full-length reads are enough on their own, but not as 12 of 92 (13% < 15%)
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)]
                    + [("s%d" % i, rand_seq(300)) for i in range(80)])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([rand_seq(1000)] * 12),
                                 poa=lambda o, origin: o[0])
        self.assertEqual(r.status, "too_few_full_length")
        self.assertEqual(r.n_full_length, 12)

    def test_reads_are_rotated_to_an_anchor_in_unique_sequence(self):
        # the seed (the median read) is mostly a tandem array; its unique stretch is 2400-3900
        rng = random.Random(14)
        unit = "".join(rng.choice("ACGT") for _ in range(240))
        unique = "".join(rng.choice("ACGT") for _ in range(1500))
        seed = unit * 10 + unique + unit * 15
        write_fastq(self.reads, [("f%d" % i, seed) for i in range(12)])
        seen = {}

        def orient(full_length, seed_seq, p, offsets_out=None, anchor=0):
            seen["anchor"] = anchor
            return [seed_seq[anchor:] + seed_seq[:anchor]]

        def poa(oriented, origin):
            seen["origin"] = origin
            return oriented[0][origin:] + oriented[0][:origin]

        r = build_read_consensus("bc", self.reads, predicted=len(seed), orient=orient, poa=poa)
        self.assertTrue(2400 + 400 <= seen["anchor"] <= 3900 - 400, seen)
        self.assertEqual(seen["origin"], len(seed) - seen["anchor"])
        self.assertEqual(r.sequence, seed)

    def test_poa_failure_is_honest(self):
        write_fastq(self.reads, [("f%d" % i, rand_seq(1000)) for i in range(12)])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([rand_seq(1000)] * 12),
                                 poa=lambda oriented, origin: None)     # POA produced nothing
        self.assertEqual(r.status, "poa_failed")
        self.assertIsNone(r.sequence)

    def test_no_reads(self):
        write_fastq(self.reads, [])
        r = build_read_consensus("bc", self.reads, predicted=1000,
                                 orient=self._fake_orient([]), poa=lambda o, origin: "x")
        self.assertEqual(r.status, "no_reads")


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



# --------------------------------------------------------------------------- #
# The real mappy + abPOA path on simulated reads
# --------------------------------------------------------------------------- #
_COMP = str.maketrans("ACGT", "TGCA")


def _revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _mutate(rng, s: str, err: float) -> str:
    """Nanopore-like errors: half substitutions, a quarter deletions, a quarter insertions."""
    out = []
    for c in s:
        x = rng.random()
        if x < err / 2:
            out.append(rng.choice("ACGT"))
        elif x < err * 3 / 4:
            pass
        elif x < err:
            out.append(c + rng.choice("ACGT"))
        else:
            out.append(c)
    return "".join(out)


def tandem_plasmid(rng, unique: int = 2000, units: int = 20) -> str:
    """*unique* bp of plain sequence, then *units* 240 bp repeat units in three variants a
    few bases apart (like an ELP array's guest residues)."""
    unit = "".join(rng.choice("ACGT") for _ in range(240))
    variants = []
    for _ in range(3):
        u = list(unit)
        for pos in rng.sample(range(240), 3):
            u[pos] = rng.choice("ACGT")
        variants.append("".join(u))
    return ("".join(rng.choice("ACGT") for _ in range(unique))
            + "".join(variants[i % 3] for i in range(units)))


def circle_reads(rng, truth: str, n: int, err: float = 0.04, lost: int = 30,
                 linear: bool = False):
    """Full-length reads of *truth*: each starts at a random base of the circle (at its first
    base, for a linear molecule), loses up to *lost* bases from its ends, and is on a random
    strand."""
    reads = []
    for i in range(n):
        k = 0 if linear else rng.randrange(len(truth))
        r = truth[k:] + truth[:k]
        r = r[rng.randint(0, lost // 2): len(r) - rng.randint(0, lost // 2)]
        if rng.random() < 0.5:
            r = _revcomp(r)
        reads.append((f"r{i}", _mutate(rng, r, err)))
    return reads


def same_circle(a: str, b: str) -> bool:
    return len(a) == len(b) and (a in b + b or _revcomp(a) in b + b)


@requires("mappy", "pyabpoa")
class TestDraftFromSimulatedReads(unittest.TestCase):
    def _draft(self, reads, predicted):
        path = temp_dir(self) / "bc.fastq"
        write_fastq(path, reads)
        return build_read_consensus("bc", path, predicted)

    def test_a_tandem_repeat_plasmid_comes_out_its_exact_length(self):
        # ELP p12 (82% repeat): reads cut from their first aligned base landed whole repeat
        # units out of phase, and the draft came out 3.2 kb long. Here 70% of the plasmid is
        # a 240 bp unit; the old drafts were 1, 11 and 240 bp (a whole unit) too long.
        for seed in (1, 3, 11):
            with self.subTest(seed=seed):
                rng = random.Random(seed)
                truth = tandem_plasmid(rng)
                r = self._draft(circle_reads(rng, truth, 40), len(truth))
                self.assertEqual(r.status, "ok")
                self.assertTrue(r.circular)
                self.assertEqual(r.length, len(truth))
                self.assertTrue(same_circle(r.sequence, truth))

    def test_a_plain_plasmid_gives_the_draft_one_whole_poa_gave(self):
        rng = random.Random(11)
        truth = "".join(rng.choice("ACGT") for _ in range(4500))
        reads = circle_reads(rng, truth, 40)
        _, full = select_full_length(reads, len(truth), P)
        seed = pick_seed(full)
        # before: every read rotated to the seed's origin, then one POA of the whole reads
        oriented = rc.orient_reads(full, seed[1], P)
        whole = rc.poa_consensus(oriented)
        self.assertEqual(rc.window_consensus(oriented), whole)
        self.assertTrue(same_circle(whole, truth))
        # now: rotated to an anchor 500 bp in and turned back, the same draft
        r = self._draft(reads, len(truth))
        self.assertEqual(r.sequence, whole)
        self.assertTrue(r.circular)

    def test_the_windows_are_turned_back_to_the_seeds_origin(self):
        rng = random.Random(12)
        seed = "".join(rng.choice("ACGT") for _ in range(3500))
        rotated = seed[2300:] + seed[:2300]               # rotated to an anchor at 2300
        # a window abPOA can't call keeps the seed's bases
        self.assertEqual(rc.window_consensus([rotated], 1200, poa=lambda w: None), seed)
        # and every window's call is used, in order
        self.assertEqual(rc.window_consensus([rotated], 1200, poa=lambda w: w[0].lower()),
                         seed.lower())

    def test_reads_on_the_other_strand_are_left_out(self):
        rng = random.Random(13)
        truth = "".join(rng.choice("ACGT") for _ in range(3000))
        _, full = select_full_length(circle_reads(rng, truth, 12), len(truth), P)
        oriented = rc.orient_reads(full, pick_seed(full)[1], P)
        flipped = [_revcomp(s) for s in oriented[1:]] * 2
        self.assertEqual(rc.window_consensus(oriented + flipped),
                         rc.window_consensus(oriented))

    def test_a_linear_molecule_is_drafted_end_to_end(self):
        import edlib

        rng = random.Random(5)
        truth = "".join(rng.choice("ACGT") for _ in range(3000))
        r = self._draft(circle_reads(rng, truth, 30, lost=10, linear=True), len(truth))
        self.assertEqual(r.status, "ok")
        self.assertFalse(r.circular)
        # every read lacks up to 5 bases at each end and is ragged there, so the draft may
        # be too, but no more: it runs from one end of the molecule to the other
        self.assertGreaterEqual(r.length, len(truth) - 10)
        self.assertTrue(any(edlib.align(s, truth, mode="HW", task="distance")["editDistance"]
                            <= 5 for s in (r.sequence, _revcomp(r.sequence))))

    def test_memory_grows_with_the_window_not_the_plasmid(self):
        # abPOA's matrix is graph nodes x read length, so one POA of whole reads grew with the
        # square of the plasmid length (19.1 GB at 22 kb). Peak RSS of building the draft at 6
        # and 24 kb, each in a fresh process.
        script = textwrap.dedent("""
            import random, resource, sys
            from pathlib import Path
            from tests.test_read_consensus import circle_reads, write_fastq
            from validation_engine.steps.read_consensus import build_read_consensus
            import mappy, pyabpoa
            L, path = int(sys.argv[1]), Path(sys.argv[2])
            rng = random.Random(L)
            truth = "".join(rng.choice("ACGT") for _ in range(L))
            write_fastq(path, circle_reads(rng, truth, 12, err=0.06))
            before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            r = build_read_consensus("bc", path, L)
            assert r.status == "ok", r.status
            print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - before)
        """)
        repo = Path(__file__).resolve().parents[1]
        tmp = temp_dir(self)

        def rise_kb(length):
            out = subprocess.run([sys.executable, "-c", script, str(length),
                                  str(tmp / f"{length}.fastq")],
                                 cwd=repo, capture_output=True, text=True, check=True)
            return int(out.stdout.split()[-1])

        small, big = rise_kb(6000), rise_kb(24000)
        # windowed: 47 and 52 MB. One POA of the whole reads rose by 120 MB at 3 kb and by
        # 1,014 MB at 12 kb; at 4x the length, quadratic growth is 16x.
        self.assertLess(big, 100_000, (small, big))
        self.assertLess(big - small, 20_000, (small, big))


if __name__ == "__main__":
    unittest.main(verbosity=2)

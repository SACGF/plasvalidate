"""A homopolymer at or across base 1 is measured read by read (for the report only).

A plasmid with no origin is turned to start at its longest A or T run (reorient's canonical
frame), and the support step skipped every run touching base 1 or the last base, so exactly
the poly-A tail users asked about dropped out of homopolymers.tsv, the report's table and the
size range. Now a run across base 1 is one run (its end before its start), measured in the
reads across the seam of the doubled reference. QC doesn't judge runs at the origin yet, so
no verdict changes.

Run:  python -m unittest tests.test_homopolymer_origin -v
"""

from __future__ import annotations

import random
import unittest
from collections import namedtuple

from validation_engine import homopolymers, qc
from validation_engine.steps.reorient import sequence_canonical
from validation_engine.steps.support import _homopolymer_spans, _pileup_chunk

try:
    import mappy
except ImportError:                                  # pragma: no cover - the web env has it
    mappy = None

_Rec = namedtuple("Rec", "seq")


def _plasmid(seed=3, n=3000, tail=24):
    rng = random.Random(seed)
    core = "".join(rng.choice("ACGT") for _ in range(n))
    return core[:1500] + "A" * tail + core[1500:]


class SpansTest(unittest.TestCase):
    def test_the_canonical_frame_lists_its_poly_a_tail(self):
        seq, _ = sequence_canonical(_plasmid())
        self.assertTrue(seq.startswith("A" * 24))
        self.assertIn((0, 24, "A"), _homopolymer_spans(seq))

    def test_a_run_across_base_1_is_one_run(self):
        seq, _ = sequence_canonical(_plasmid())
        turned = seq[5:] + seq[:5]
        (wrap,) = [s for s in _homopolymer_spans(turned) if s[0] > s[1]]
        self.assertEqual(wrap, (len(seq) - 5, 19, "A"))

    def test_edge_cases(self):
        self.assertEqual(_homopolymer_spans("A" * 8), [])
        self.assertEqual(_homopolymer_spans("AAACGTAAA", 6), [(6, 2, "A")])
        self.assertEqual(_homopolymer_spans("AAAACGTAA", 6), [(7, 3, "A")])
        self.assertEqual(_homopolymer_spans("AAAAAACGT", 6), [(0, 5, "A")])
        self.assertEqual(_homopolymer_spans("CGTAAAAAA", 6), [(3, 8, "A")])
        self.assertEqual(_homopolymer_spans("CAAAAAAG", 6), [(1, 6, "A")])


@unittest.skipIf(mappy is None, "needs mappy")
class MeasuredTest(unittest.TestCase):
    def test_reads_across_the_seam_measure_the_run(self):
        seq, _ = sequence_canonical(_plasmid())
        seq = seq[5:] + seq[:5]                     # the tail now crosses base 1
        L = len(seq)
        (lo, hi, _b) = [s for s in _homopolymer_spans(seq) if s[0] > s[1]][0]
        rng = random.Random(1)
        reads = []
        want = {23: 10, 25: 25, 26: 15}
        for length, n in want.items():
            # the plasmid with the run at this length, as a linear molecule starting mid-way
            mol = seq[hi + 1:lo] + "A" * length
            for _ in range(n):
                cut = rng.randrange(700, 1200)       # every read runs on past the run
                reads.append(_Rec((mol[cut:] + mol[:cut])[:2600]))
        aligner = mappy.Aligner(seq=seq + seq, preset="map-ont")
        _c, _d, _i, runs, used, _t = _pileup_chunk(aligner, reads, L, 0, 0.8, 0.5,
                                                   mappy.ThreadBuffer(), [(lo, hi)])
        self.assertEqual(used, len(reads))
        self.assertEqual(dict(runs[0]), want)

    def test_runs_inside_the_sequence_are_measured_as_before(self):
        seq = _plasmid()                            # the tail at 1500-1523
        (span,) = [(lo, hi) for lo, hi, _b in _homopolymer_spans(seq) if hi - lo > 10]
        here = span[1] - span[0] + 1                # (a neighbouring A joins the tail)
        reads = []
        for extra in (0, 0, 1):
            mol = seq[:span[0]] + "A" * (here + extra) + seq[span[1] + 1:]
            reads.append(_Rec(mol[600:2800]))
        aligner = mappy.Aligner(seq=seq + seq, preset="map-ont")
        runs = _pileup_chunk(aligner, reads, len(seq), 0, 0.8, 0.5, mappy.ThreadBuffer(),
                             [span])[3]
        self.assertEqual(dict(runs[0]), {here: 2, here + 1: 1})


class ReportOnlyTest(unittest.TestCase):
    ROW = {"start": "2995", "end": "19", "base": "A", "length": "25", "reads": "100",
           "lengths": "24:60;25:40"}

    def test_qc_leaves_runs_at_the_origin_alone(self):
        self.assertTrue(qc._at_origin(self.ROW, 3024))
        self.assertTrue(qc._at_origin(dict(self.ROW, start="1", end="25"), 3024))
        self.assertTrue(qc._at_origin(dict(self.ROW, start="3000", end="3024"), 3024))
        self.assertFalse(qc._at_origin(dict(self.ROW, start="1500", end="1524"), 3024))
        self.assertEqual(len(qc.uncertain_homopolymers([self.ROW])), 1)   # it would warn

    def test_the_report_table_marks_it(self):
        import tempfile
        from pathlib import Path
        d = Path(tempfile.mkdtemp(prefix="pv-test-"))
        (d / "13_support").mkdir()
        (d / "13_support" / "bc.homopolymers.tsv").write_text(
            "start\tend\tbase\tlength\treads\tlengths\n2995\t19\tA\t25\t100\t24:60;25:40\n")
        (item,) = homopolymers.table(d, "bc")
        self.assertTrue(item["across_origin"])
        self.assertEqual((item["lo"], item["hi"]), (24, 25))
        self.assertEqual(homopolymers.size_range(3024, [item]), (3023, 3024))


if __name__ == "__main__":
    unittest.main()

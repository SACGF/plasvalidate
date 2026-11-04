"""The report's dot plot: the delivered sequence against itself (validation_engine.dotplot).

Synthetic direct, inverted and tandem repeats; one rotated across base 1; a single differing
base bridged; the caps; determinism; and the rule that opens the fold by itself.

Run:  python -m unittest tests.test_dotplot -v
"""

from __future__ import annotations

import json
import random
import unittest

from tests._support import requires_numpy

from validation_engine.confirm import revcomp


def _rnd(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


@requires_numpy
class TestDotplot(unittest.TestCase):
    def _dp(self, seq, arrays=None):
        from validation_engine import dotplot
        return dotplot.for_report(seq, arrays)

    def test_a_plain_sequence_has_nothing_off_the_diagonal(self):
        d = self._dp(_rnd(6000, 1))
        self.assertTrue(d["ready"])
        self.assertEqual((d["n_direct"], d["n_inverted"], d["segments"]), (0, 0, []))
        self.assertFalse(d["open"])

    def test_a_direct_repeat(self):
        rep = _rnd(500, 2)
        seq = _rnd(1000, 3) + rep + _rnd(2000, 4) + rep + _rnd(1000, 5)
        d = self._dp(seq)
        top = d["longest"][0]
        self.assertFalse(top["inv"])
        self.assertGreaterEqual(top["n"], 500)
        self.assertEqual(top["first"][0], 1001)
        self.assertEqual(top["second"][0], 3501)
        self.assertFalse(d["open"])            # a dispersed direct repeat doesn't open it

    def test_an_inverted_repeat_opens_the_fold(self):
        ir = _rnd(300, 6)
        seq = _rnd(2000, 7) + ir + _rnd(800, 8) + revcomp(ir) + _rnd(1000, 9)
        d = self._dp(seq)
        inv = [r for r in d["longest"] if r["inv"]]
        self.assertEqual(len(inv), 1)
        self.assertEqual(inv[0]["n"], 300)
        self.assertEqual(inv[0]["first"], [2001, 2300])
        self.assertEqual(inv[0]["second"], [3101, 3400])
        self.assertTrue(d["open"])
        self.assertIn("inverted repeat of 300 bp", d["open_why"])

    def test_a_short_inverted_repeat_does_not(self):
        ir = _rnd(40, 10)
        d = self._dp(_rnd(2000, 11) + ir + _rnd(500, 12) + revcomp(ir) + _rnd(1000, 13))
        self.assertEqual(d["longest_inverted"], 40)
        self.assertFalse(d["open"])

    def test_a_tandem_array_gives_one_diagonal_per_offset_and_opens(self):
        unit = _rnd(150, 14)
        seq = _rnd(2000, 15) + unit * 20 + _rnd(1500, 16)
        arrays = [{"start": 2001, "end": 5000, "period": 150, "copies": 20.0}]
        d = self._dp(seq, arrays)
        self.assertEqual(d["n_direct"], 19)
        self.assertTrue(d["open"])
        self.assertEqual(d["open_why"], "the sequence holds a repeat array at bases 2,001 to "
                                        "5,000, 20 copies of about 150 bp")

    def test_a_single_differing_base_is_bridged(self):
        rep = _rnd(400, 17)
        other = rep[:200] + ("A" if rep[200] != "A" else "C") + rep[201:]
        d = self._dp(_rnd(1000, 18) + rep + _rnd(1500, 19) + other + _rnd(1000, 20))
        self.assertGreaterEqual(d["longest"][0]["n"], 400)

    def test_a_repeat_across_base_1_is_one_segment_drawn_in_pieces(self):
        rep = _rnd(500, 21)
        seq = _rnd(1000, 22) + rep + _rnd(2000, 23) + rep + _rnd(1000, 24)
        rot = seq[3700:] + seq[:3700]          # cuts the second copy in two
        d = self._dp(rot)
        top = d["longest"][0]
        self.assertGreaterEqual(top["n"], 500)
        self.assertGreater(top["second"][0], top["second"][1])      # across base 1
        L = len(rot)
        for a, b, n, inv in d["segments"]:
            self.assertTrue(1 <= a and a + n - 1 <= L and 1 <= b <= L)
        self.assertGreaterEqual(sum(1 for s in d["segments"] if not s[3]), 2)

    def test_too_short_and_n_skipped(self):
        d = self._dp("ACGT")
        self.assertEqual((d["ready"], d["why"]), (False, "short"))
        rep = _rnd(200, 25)
        d = self._dp(_rnd(500, 26) + rep + "N" * 50 + rep.replace(rep[100], "N", 1) + _rnd(500, 27))
        self.assertTrue(d["ready"])

    def test_caps_and_size(self):
        from validation_engine import dotplot
        d = self._dp(_rnd(150, 28) * 60 + _rnd(3000, 29))       # 60 copies: many diagonals
        self.assertLessEqual(len(d["segments"]), dotplot.MAX_SEGMENTS * 2)
        self.assertLessEqual(len(d["longest"]), dotplot.LIST_LONGEST)
        self.assertLess(len(json.dumps(d)), 16000)
        # one 16-mer 5,000 times: dropped (MAX_OCC), so nothing is drawn rather than 25 M pairs
        self.assertEqual(self._dp("A" * 5000)["segments"], [])

    def test_deterministic(self):
        unit, ir = _rnd(120, 30), _rnd(200, 31)
        seq = _rnd(900, 32) + unit * 6 + _rnd(700, 33) + ir + _rnd(300, 34) + revcomp(ir)
        self.assertEqual(json.dumps(self._dp(seq)), json.dumps(self._dp(seq)))

    def test_read_arrays(self):
        from tests._support import temp_dir
        from validation_engine.dotplot import read_arrays
        p = temp_dir(self) / "bc.repeats.tsv"
        p.write_text("start\tend\tperiod\tcopies\treads\tlengths\n2001\t4850\t150\t19.0\t40\t2850:40\n")
        self.assertEqual(read_arrays(p), [{"start": 2001, "end": 4850, "period": 150,
                                           "copies": 19.0}])


if __name__ == "__main__":
    unittest.main()

"""Where a read is cut at the draft's origin, on realistic reads.

The first origin-split tests used exact copies of the draft, so a cut computed from the wrong
end of a reverse-strand read, or one that ignored the read's insertions, still passed: with
no clipping and no indels those mistakes cost nothing. Real reads carry 60-150 bp of adapter
and barcode on each end (soft-clipped) and a few percent of indels, and there the same
mistakes put 90 and 199 of 269 cuts more than 20 bp from the origin. These tests use such
reads, on both strands, plus a deletion that spans the origin itself.

Run:  python -m unittest tests.test_wsc_origin_cut -v
"""

from __future__ import annotations

import random
import unittest
from types import SimpleNamespace

from validation_engine.steps import polish as P
from validation_engine.steps.reorient import revcomp

try:
    import mappy
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False

L = 3000


def _noisy(rnd, seq: str, mark: int) -> tuple[str, int]:
    """*seq* with ~2% substitutions, ~2% deletions and ~2% 1-3 bp insertions, plus the index
    in the result of original index *mark*."""
    out: list[str] = []
    at = None
    for i, c in enumerate(seq):
        if i == mark:
            at = len(out)
        r = rnd.random()
        if r < 0.02:
            out.append(rnd.choice("ACGT".replace(c, "")))
        elif r < 0.04:
            continue
        elif r < 0.06:
            out.append(c)
            out.extend(rnd.choice("ACGT") for _ in range(rnd.randint(1, 3)))
        else:
            out.append(c)
    return "".join(out), at if at is not None else len(out)


def _cut(aligner, read: str) -> int | None:
    best = P._longest_hit(aligner.map(read))
    return P._origin_cut(best, len(read), L) if best is not None else None


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class TestCutOnRealisticReads(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rnd = random.Random(11)
        cls.draft = "".join(rnd.choice("ACGT") for _ in range(L))
        cls.aligner = mappy.Aligner(seq=cls.draft + cls.draft, preset="map-ont")

    def _trial_errors(self, strand: int, n: int = 200) -> list[int]:
        rnd = random.Random(20 + strand)
        d2 = self.draft + self.draft
        errors = []
        while len(errors) < n:
            start = rnd.randrange(200, L - 200)
            length = rnd.randrange(800, 2900)
            if start + length <= L:
                continue                                   # must cross the origin
            body, at = _noisy(rnd, d2[start:start + length], L - start)
            left, right = rnd.randint(60, 150), rnd.randint(60, 150)
            read = ("".join(rnd.choice("ACGT") for _ in range(left)) + body
                    + "".join(rnd.choice("ACGT") for _ in range(right)))
            true = left + at
            if strand == -1:
                read, true = revcomp(read), len(read) - true
            cut = _cut(self.aligner, read)
            errors.append(abs(cut - true) if cut is not None else 10 ** 6)
        return sorted(errors)

    def _assert_close(self, errors):
        within = sum(e <= 20 for e in errors) / len(errors)
        self.assertLessEqual(errors[len(errors) // 2], 2, "median cut error")
        self.assertGreaterEqual(within, 0.95, f"only {within:.0%} of cuts within 20 bp")

    def test_forward_reads_with_clipped_ends_and_indels(self):
        self._assert_close(self._trial_errors(+1))

    def test_reverse_reads_with_clipped_ends_and_indels(self):
        self._assert_close(self._trial_errors(-1))

    def test_a_deletion_spanning_the_origin_cuts_where_it_starts(self):
        # 20 bp missing around the origin: the cut belongs at the deletion, not 10 bp early
        start, end = 1200, 1500                       # read covers draft [1200, L) + [0, 1500)
        d = self.draft
        read = d[start:L - 10] + d[10:end]
        self.assertEqual(_cut(self.aligner, read), len(d[start:L - 10]))
        rc = revcomp(read)
        self.assertEqual(_cut(self.aligner, rc), len(rc) - len(d[start:L - 10]))


class TestLongestHit(unittest.TestCase):
    """The placement a read is cut by is its longest one (as refine chooses), not simply the
    first the aligner lists."""

    @staticmethod
    def _hit(q_st, q_en, tag):
        return SimpleNamespace(q_st=q_st, q_en=q_en, tag=tag)

    def test_longest_wins_wherever_it_is_listed(self):
        hits = [self._hit(0, 900, "short"), self._hit(100, 2600, "long"),
                self._hit(50, 1000, "mid")]
        self.assertEqual(P._longest_hit(hits).tag, "long")
        self.assertEqual(P._longest_hit(reversed(hits)).tag, "long")

    def test_first_of_equals_and_empty(self):
        hits = [self._hit(0, 500, "a"), self._hit(10, 510, "b")]
        self.assertEqual(P._longest_hit(hits).tag, "a")
        self.assertIsNone(P._longest_hit([]))


if __name__ == "__main__":
    unittest.main()

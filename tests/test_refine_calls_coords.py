"""Refine's per-base read support must be keyed by the positions of the sequence it WRITES.

Polish's Medaka-substitution guard looks support up by position in refine's output (the
draft Medaka polished). Refine wrote it by position in its INPUT draft, so any base refine
inserted or deleted shifted every later lookup: across both benchmarks that happened in 95 of
768 clone runs and changed 2 guard decisions (bench_v3 FBC27848 barcode17 position 1842: the
guard read 98.9% support and reverted Medaka; the true position had 36%).

Run:  python -m unittest tests.test_refine_calls_coords -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

try:
    import mappy  # noqa: F401
    HAVE_MAPPY = True
except ImportError:
    HAVE_MAPPY = False

from validation_engine.steps import polish as P
from validation_engine.steps import refine


def _case():
    rnd = random.Random(1)
    draft = "".join(rnd.choice("ACGT") for _ in range(3000))
    alt = "A" if draft[2000] != "A" else "C"
    truth = draft[:100] + "T" + draft[100:]                  # every read carries an extra T at 100
    tmp = Path(tempfile.mkdtemp())
    (tmp / "bc.fasta").write_text(f">bc\n{draft}\n")
    with open(tmp / "reads.fastq", "w") as fh:
        for i in range(40):                                  # split 50/50 at input position 2000
            s = truth if i % 2 else truth[:2001] + alt + truth[2002:]
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
    res = refine.refine_barcode("bc", tmp / "bc.fasta", tmp / "reads.fastq", tmp / "out")
    return draft, alt, res


@unittest.skipUnless(HAVE_MAPPY, "needs mappy")
class TestCallsFollowTheOutput(unittest.TestCase):
    def test_support_is_keyed_by_output_position(self):
        draft, alt, res = _case()
        refined = P._read_fasta(res.output)[0][1]
        self.assertEqual(len(refined), 3001)                 # refine inserted the T
        calls = P._read_base_calls(res.output)
        self.assertAlmostEqual(calls[2001][1], 0.5, delta=0.05)   # the split site, now at 2001
        self.assertGreater(calls[2000][1], 0.95)             # its clean neighbour
        self.assertGreater(calls[99][1], 0.95)

    def test_the_guard_leaves_medaka_alone_at_a_split_site(self):
        draft, alt, res = _case()
        refined = P._read_fasta(res.output)[0][1]
        q = 2001                                             # input 2000 in output coordinates
        polished = refined[:q] + (alt if refined[q] != alt else draft[2000]) + refined[q + 1:]
        calls = P._read_base_calls(res.output)
        _, reverted = P._guard_medaka_substitutions(refined, polished, calls)
        self.assertEqual(reverted, 0)

    def test_inserted_bases_have_no_support_row(self):
        _, _, res = _case()
        calls = P._read_base_calls(res.output)
        self.assertNotIn(100, calls)                         # the inserted T has no per-base counts


if __name__ == "__main__":
    unittest.main()

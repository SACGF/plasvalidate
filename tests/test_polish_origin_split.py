"""Reads that run across the draft's origin are cut there before Medaka sees them.

Medaka aligns reads to the draft as a linear sequence, so a read of a circular plasmid that
starts part-way round can only align in two pieces. When the plasmid is built from a long
direct repeat (barcode75: two identical 2,325 bp copies told apart only by two 20 bp
junctions), the aligner prefers one longer alignment shifted by a whole repeat copy, which
puts each junction's reads on the other junction: about half the reads at each junction on
all four benchmark flow cells, and Medaka's consensus there went wrong every time. Cut at the
origin by a circular-aware placement, each piece has a single correct placement.

Run:  python -m unittest tests.test_polish_origin_split -v
"""

from __future__ import annotations

import gzip
import os
import random
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

from validation_engine.steps import polish as P
from validation_engine.steps.reorient import revcomp

try:                        # the split places reads with mappy; a bare CI runner may not have it
    import mappy  # noqa: F401
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False
_NEEDS_MAPPY = "needs mappy (minimap2's Python binding), which places reads on the draft"

RND = random.Random(2345)


def _rand(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


def _write_reads(path: Path, reads: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt") as fh:
        for name, seq in reads:
            fh.write(f"@{name} runid=abc\n{seq}\n+\n{'I' * len(seq)}\n")


def _records(path: Path) -> list[tuple[str, str, str]]:
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        lines = [l.rstrip("\n") for l in fh]
    return [(lines[i], lines[i + 1], lines[i + 3]) for i in range(0, len(lines), 4)]


@unittest.skipUnless(_HAVE_MAPPY, _NEEDS_MAPPY)
class TestOriginSplit(unittest.TestCase):
    def setUp(self):
        self._tmp = TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        self.draft_seq = _rand(3000)
        self.draft = self.tmp / "bc.fasta"
        self.draft.write_text(f">bc\n{self.draft_seq}\n")
        self.reads = self.tmp / "bc.fastq.gz"

    def _split(self):
        return P._split_at_origin("bc", self.reads, self.draft, self.tmp)

    def test_a_read_across_the_origin_is_cut_there(self):
        d = self.draft_seq
        _write_reads(self.reads, [("full", d[1000:] + d[:1000])])
        path, n = self._split()
        self.assertEqual(n, 1)
        recs = _records(path)
        self.assertEqual([s for _, s, _ in recs], [d[1000:], d[:1000]])
        # names stay unique, and the rest of the header (basecaller metadata) is kept
        self.assertEqual([h for h, _, _ in recs], ["@full_o1 runid=abc", "@full_o2 runid=abc"])
        self.assertEqual([len(q) for _, _, q in recs], [2000, 1000])

    def test_a_reverse_strand_read_keeps_its_strand(self):
        d = self.draft_seq
        read = revcomp(d[2200:] + d[:1300])
        _write_reads(self.reads, [("rev", read)])
        path, n = self._split()
        self.assertEqual(n, 1)
        pieces = [s for _, s, _ in _records(path)]
        self.assertEqual("".join(pieces), read)              # same bases, same order
        self.assertEqual(sorted(pieces, key=len), [revcomp(d[2200:]), revcomp(d[:1300])])

    def test_reads_that_do_not_cross_leave_the_file_alone(self):
        d = self.draft_seq
        _write_reads(self.reads, [("inner", d[500:2500]), ("junk", "A" * 800)])
        path, n = self._split()
        self.assertEqual(n, 0)
        self.assertEqual(path, self.reads)
        self.assertFalse(list(self.tmp.glob("*" + P._SPLIT_SUFFIX)))

    def test_a_long_repeat_is_cut_at_the_true_origin(self):
        # barcode75 in miniature: two copies of one unit, told apart by 20 bp junctions.
        ja, jb, unit = _rand(20), _rand(20), _rand(1500)
        d = ja + unit + jb + unit
        self.draft.write_text(f">bc\n{d}\n")
        start = 700                                          # inside the first copy
        _write_reads(self.reads, [("rep", d[start:] + d[:start])])
        path, n = self._split()
        self.assertEqual(n, 1)
        self.assertEqual([s for _, s, _ in _records(path)], [d[start:], d[:start]])

    def test_tiny_pieces_are_dropped(self):
        d = self.draft_seq
        _write_reads(self.reads, [("edge", d[2980:] + d[:1500])])
        path, n = self._split()
        self.assertEqual(n, 1)
        self.assertEqual([s for _, s, _ in _records(path)], [d[:1500]])


@unittest.skipUnless(_HAVE_MAPPY, _NEEDS_MAPPY)
class TestPolishHandsMedakaTheSplitReads(unittest.TestCase):
    """The wrapper path's file of cut reads; test_wsc_medaka_direct covers the direct path,
    which streams the same reads instead."""

    def setUp(self):
        pin = mock.patch.dict(os.environ, {P._FORCE_WRAPPER_ENV: "1"})
        pin.start()
        self.addCleanup(pin.stop)
        self._tmp = TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        d = _rand(3000)
        self.draft = self.tmp / "bc.fasta"
        self.draft.write_text(f">bc\n{d}\n")
        self.reads = self.tmp / "bc.fastq.gz"
        _write_reads(self.reads, [(f"r{i}", d[i * 97:] + d[:i * 97]) for i in range(2, 21)])
        self.out = self.tmp / "out"
        self.handed: list[tuple[str, str, str]] = []
        outer = self

        class _Proc:
            returncode = 0

            def __init__(self, cmd):
                self.cmd = cmd

            def communicate(self, timeout=None):
                outer.handed = _records(Path(self.cmd[self.cmd.index("-i") + 1]))
                work = Path(self.cmd[self.cmd.index("-o") + 1])
                work.mkdir(parents=True, exist_ok=True)
                (work / "consensus.fasta").write_text(f">bc\n{d}\n")
                return "", ""

        self._real = P.subprocess.Popen
        P.subprocess.Popen = lambda cmd, **kw: _Proc(list(cmd))
        self.addCleanup(lambda: setattr(P.subprocess, "Popen", self._real))

    def test_medaka_gets_the_pieces_and_the_file_is_removed(self):
        res = P.polish_barcode("bc", self.draft, self.reads, self.out, max_depth=0)
        self.assertEqual(res.status, "ok")
        self.assertEqual(len(self.handed), 38)               # 19 reads, 2 pieces each
        self.assertFalse(list(self.out.glob("*" + P._SPLIT_SUFFIX)))
        self.assertTrue(self.reads.exists())


if __name__ == "__main__":
    unittest.main()

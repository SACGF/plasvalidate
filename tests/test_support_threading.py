"""Correctness test for the threaded base-support pileup (steps/support.py).

The pileup is a map-reduce: reads are striped across a thread pool, each thread accumulates
local per-base counts, and they're summed. Addition is order-independent, so the threaded
result MUST equal the serial one - this test proves that with a mocked ``mappy`` (so it runs
under plain Windows Python, no real aligner). It also guards the batching/merge plumbing.

Run:  python -m unittest tests.test_support_threading -v
"""

from __future__ import annotations

import sys
import tempfile
import types
import unittest
from pathlib import Path


# ---- fake mappy: each read aligns forward to r_st=0 with an all-match CIGAR --------------
class _Hit:
    def __init__(self, q, L):
        n = min(len(q), L)
        self.strand = 1
        self.mapq = 60
        self.mlen = n
        self.blen = n
        self.q_st = 0
        self.q_en = n
        self.r_st = 0
        self.cigar = [(n, 0)]          # n bases of M


class _Aligner:
    def __init__(self, seq=None, preset=None):
        self._L = (len(seq) // 2) if seq else 0   # support doubles the reference (seq+seq)

    def __bool__(self):
        return self._L > 0

    def map(self, cand, buf=None):
        if self._L:
            yield _Hit(cand, self._L)


_fake = types.ModuleType("mappy")
_fake.Aligner = _Aligner
_fake.ThreadBuffer = type("ThreadBuffer", (), {})

# support imports mappy lazily, so the fake only needs to be in place while this module's
# tests run. Restore whatever was there afterwards: leaving it installed broke every later
# test that uses the real aligner.
_saved_mappy = None


def setUpModule():
    global _saved_mappy
    _saved_mappy = sys.modules.get("mappy")
    sys.modules["mappy"] = _fake


def tearDownModule():
    if _saved_mappy is None:
        sys.modules.pop("mappy", None)
    else:
        sys.modules["mappy"] = _saved_mappy


from validation_engine.steps import support  # noqa: E402


def _write_fastq(path: Path, seq: str, n: int) -> None:
    qual = "I" * len(seq)
    with open(path, "w", encoding="utf-8") as fh:
        for i in range(n):
            fh.write(f"@r{i}\n{seq}\n+\n{qual}\n")


def _write_fasta(path: Path, seq: str) -> None:
    path.write_text(">final\n" + seq + "\n", encoding="utf-8")


class TestSupportThreading(unittest.TestCase):
    def _run(self, threads: int, seq: str, nreads: int):
        d = Path(tempfile.mkdtemp())
        fasta = d / "barcode01.fasta"
        reads = d / "barcode01.fastq"
        _write_fasta(fasta, seq)
        _write_fastq(reads, seq, nreads)
        res = support.pileup_barcode("barcode01", fasta, reads, d / "out",
                                     min_mapq=0, min_identity=0.5, min_read_frac=0.5,
                                     threads=threads)
        track = (d / "out" / f"barcode01.{support.TRACK_SUFFIX}").read_text()
        return res, track

    def test_threaded_equals_serial(self):
        seq = "ACGTACGTACGTACGTACGT"   # L = 20
        nreads = 500                    # enough to span several batches/stripes
        r1, t1 = self._run(1, seq, nreads)
        r4, t4 = self._run(4, seq, nreads)
        # byte-identical per-base track regardless of thread count
        self.assertEqual(t1, t4)
        self.assertEqual(r1.reads_used, r4.reads_used)
        self.assertEqual(r1.reads_total, r4.reads_total)
        self.assertEqual(r1.reads_total, nreads)
        self.assertEqual(r1.reads_used, nreads)         # all reads align in the mock
        # each of the 20 positions has depth == nreads, all votes on the matching base
        lines = [ln for ln in t1.splitlines()[1:] if ln]
        self.assertEqual(len(lines), len(seq))
        for i, ln in enumerate(lines):
            pos, base, depth, a, c, g, t, md = ln.split("\t")   # md = Medaka-changed flag column
            self.assertEqual(int(depth), nreads)
            col = {"A": a, "C": c, "G": g, "T": t}[seq[i]]
            self.assertEqual(int(col), nreads)          # every read voted this base here

    def test_small_input_serial_path(self):
        # nthreads=1 uses the streaming serial path; still correct
        r, t = self._run(1, "ACGTACGT", 3)
        self.assertEqual(r.reads_used, 3)
        self.assertEqual(len(t.splitlines()), 1 + 8)    # header + 8 positions


if __name__ == "__main__":
    unittest.main(verbosity=2)

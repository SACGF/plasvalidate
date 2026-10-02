"""The reads polish hands Medaka are transient, and a bad reads file must not crash polish.

Polish writes up to two read files for Medaka (an even depth sample, then the reads cut at
the draft's origin) and deletes them afterwards. Two exit paths left them behind: an error
caught half way through writing, and Medaka not being installed at all. A truncated gzip,
which the old path turned into "Medaka failed, the draft is delivered", instead raised out
of polish, because EOFError is neither an OSError nor a ValueError.

Run:  python -m unittest tests.test_wsc_polish_cleanup -v
"""

from __future__ import annotations

import gzip
import random
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from validation_engine.steps import polish as P

try:
    import mappy  # noqa: F401
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False

RND = random.Random(7)
D = "".join(RND.choice("ACGT") for _ in range(3000))
GOOD = D[1000:] + D[:1000]                       # a full-length read across the origin


def _truncated_gz(path: Path, reads: int) -> Path:
    with gzip.open(path, "wt") as fh:
        for i in range(reads):
            fh.write(f"@r{i} x\n{GOOD}\n+\n{'I' * len(GOOD)}\n")
    data = path.read_bytes()
    path.write_bytes(data[: len(data) * 2 // 3])  # cut off the end of the gzip stream
    return path


def _transients(d: Path) -> list[Path]:
    return sorted(list(d.glob("*" + P._SPLIT_SUFFIX)) + list(d.glob("*" + P._SAMPLE_SUFFIX)))


class _Dirs(unittest.TestCase):
    def setUp(self):
        self._t = TemporaryDirectory()
        self.addCleanup(self._t.cleanup)
        self.tmp = Path(self._t.name)
        self.draft = self.tmp / "bc.fasta"
        self.draft.write_text(f">bc\n{D}\n")
        self.out = self.tmp / "out"
        self.out.mkdir()


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class TestReadFileHelpers(_Dirs):
    def test_a_malformed_record_mid_file_leaves_no_partial_split_file(self):
        reads = self.tmp / "bc.fastq.gz"
        with gzip.open(reads, "wt") as fh:
            fh.write(f"@r1 x\n{GOOD}\n+\n{'I' * len(GOOD)}\n@r2 x\nACGT\n+\nII\n")
        self.assertEqual(P._split_at_origin("bc", reads, self.draft, self.out), (reads, 0))
        self.assertEqual(_transients(self.out), [])

    def test_a_truncated_gzip_falls_back_in_the_split(self):
        reads = _truncated_gz(self.tmp / "bc.fastq.gz", 40)
        self.assertEqual(P._split_at_origin("bc", reads, self.draft, self.out), (reads, 0))
        self.assertEqual(_transients(self.out), [])

    def test_a_truncated_gzip_falls_back_in_the_depth_sample(self):
        reads = _truncated_gz(self.tmp / "bc.fastq.gz", 40)
        self.assertEqual(P._depth_capped_reads("bc", reads, self.draft, self.out, 1.0), (reads, 0))
        self.assertEqual(_transients(self.out), [])


class _FailingMedaka:
    """Stands in for medaka_consensus: exits 1, the way it does on unreadable reads."""

    returncode = 1

    def __init__(self, cmd, **kw):
        self.cmd = cmd
        self.pid = 0

    def communicate(self, timeout=None):
        return "ERROR: medaka could not read the basecalls", ""


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class TestPolishExitPaths(_Dirs):
    def _reads(self, n=30) -> Path:
        reads = self.tmp / "bc.fastq.gz"
        with gzip.open(reads, "wt") as fh:
            for i in range(n):
                fh.write(f"@r{i} x\n{GOOD}\n+\n{'I' * len(GOOD)}\n")
        return reads

    def test_medaka_missing_leaves_no_read_files(self):
        res = P.polish_barcode("bc", self.draft, self._reads(), self.out,
                               medaka_cmd="no_such_medaka_binary_xyz", max_depth=1.0)
        # a failed polish with the cause, not an error that ends the barcode
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("no_such_medaka_binary_xyz' not found on PATH", res.note)
        self.assertEqual(_transients(self.out), [])

    def test_a_truncated_gzip_delivers_the_draft(self):
        reads = _truncated_gz(self.tmp / "bc.fastq.gz", 40)
        real = P.subprocess.Popen
        P.subprocess.Popen = _FailingMedaka
        self.addCleanup(lambda: setattr(P.subprocess, "Popen", real))
        for max_depth in (0.0, 1.0):
            res = P.polish_barcode("bc", self.draft, reads, self.out,
                                   medaka_cmd="medaka_consensus_stub", max_depth=max_depth)
            self.assertEqual(res.status, "polish_failed", max_depth)
            self.assertEqual(res.polished_length, len(D))
            self.assertEqual(_transients(self.out), [])


if __name__ == "__main__":
    unittest.main()

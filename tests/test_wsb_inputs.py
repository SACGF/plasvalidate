"""Barcode folders as they arrive from real machines and real people.

A macOS copy leaves ._x.fastq.gz AppleDouble files beside the reads; they were concatenated
in and the barcode failed with BadGzipFile. A truncated final .gz (an interrupted copy or
upload) raised EOFError without naming the file and discarded every good read. .FASTQ and
.FQ.GZ were invisible (the suffix test was case-sensitive) and a .FASTQ.GZ would have been
read as plain text. A folder of .bam or FASTA files gave a bare "no assembly produced".

Run:  python -m unittest tests.test_wsb_inputs -v
"""

from __future__ import annotations

import gzip
import shutil
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

from validation_engine import fastq, pipeline
from validation_engine.config import PipelineConfig
from validation_engine.steps import concat as concat_step

try:
    from test_wsb_pipeline_wiring import FakeStages
except ImportError:
    from tests.test_wsb_pipeline_wiring import FakeStages


def _reads(n: int, start: int = 0, length: int = 60) -> str:
    return "".join(f"@r{i}\n{'ACGT' * (length // 4)}\n+\n{'I' * length}\n"
                   for i in range(start, start + n))


def _gz(path: Path, text: str) -> Path:
    path.write_bytes(gzip.compress(text.encode(), mtime=0))
    return path


def _truncated_gz(path: Path, text: str, keep: float = 0.6) -> Path:
    data = gzip.compress(text.encode(), compresslevel=1, mtime=0)
    path.write_bytes(data[: int(len(data) * keep)])
    return path


def _names(path: Path) -> list[str]:
    return [r.header for r in fastq.iter_records(path)]


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.bc = self.tmp / "barcode07"
        self.bc.mkdir()


class TestFastqNames(_Tmp):
    def test_suffixes_match_in_any_case(self):
        for name in ("a.fastq", "a.FASTQ", "b.FQ.GZ", "c.Fastq.Gz", "d.fq"):
            self.assertTrue(fastq.is_fastq(Path(name)), name)
        for name in ("._a.fastq.gz", ".hidden.fastq", "a.bam", "a.fasta", "a.fastq.bz2"):
            self.assertFalse(fastq.is_fastq(Path(name)), name)

    def test_barcode_name_strips_any_case_suffix(self):
        self.assertEqual(fastq.barcode_name(Path("barcode01.FASTQ.GZ")), "barcode01")

    def test_an_upper_case_gz_is_read_as_gzip(self):
        p = _gz(self.tmp / "x.FASTQ.GZ", _reads(3))
        self.assertEqual(len(_names(p)), 3)


class TestConcatSkipsJunk(_Tmp):
    def test_appledouble_files_are_skipped(self):
        _gz(self.bc / "chunk_0.fastq.gz", _reads(5))
        (self.bc / "._chunk_0.fastq.gz").write_bytes(b"\x00\x05\x16\x07\x00\x02\x00\x00Mac OS X")
        out = self.tmp / "out.fastq.gz"
        res = concat_step.concat_barcode(self.bc, out, compress=True)
        self.assertEqual(res.n_chunks, 1)
        self.assertEqual(len(_names(out)), 5)

    def test_sam_only_folder_says_what_it_found(self):
        # (unaligned BAM is read since 1.2: tests/test_bam_input.py)
        (self.bc / "reads.sam").write_text("@HD\tVN:1.6\n")
        (self.bc / "reads2.sam").write_text("@HD\tVN:1.6\n")
        with self.assertRaisesRegex(concat_step.NoReadsError, r"2 \.sam .*not supported"):
            concat_step.concat_barcode(self.bc, self.tmp / "out.fastq", compress=False)

    def test_empty_folder_says_so(self):
        with self.assertRaisesRegex(concat_step.NoReadsError, "empty"):
            concat_step.concat_barcode(self.bc, self.tmp / "out.fastq", compress=False)


class TestTruncatedChunks(_Tmp):
    def setUp(self):
        super().setUp()
        _gz(self.bc / "chunk_0.fastq.gz", _reads(40, 0))
        _truncated_gz(self.bc / "chunk_1.fastq.gz", _reads(400, 1000))

    def test_the_fast_path_names_the_broken_chunk(self):
        with self.assertRaisesRegex(concat_step.ChunkReadError, "chunk_1.fastq.gz"):
            concat_step.concat_barcode(self.bc, self.tmp / "out.fastq", compress=False)

    def test_salvage_keeps_every_complete_read(self):
        out = self.tmp / "out.fastq.gz"
        res = concat_step.concat_barcode(self.bc, out, compress=True, salvage=True)
        names = _names(out)
        self.assertEqual(names[:40], [f"@r{i}" for i in range(40)])
        self.assertGreater(len(names), 40)                  # reads before the cut are kept
        self.assertLess(len(names), 440)
        self.assertEqual([c for c, _kept, _err in res.salvaged], ["chunk_1.fastq.gz"])

    def test_a_truncated_plain_chunk_is_salvaged_too(self):
        (self.bc / "chunk_1.fastq.gz").unlink()
        text = _reads(10, 2000)
        (self.bc / "chunk_2.fastq").write_text(text[: len(text) - 30])   # last record cut
        out = self.tmp / "out.fastq"
        res = concat_step.concat_barcode(self.bc, out, compress=False, salvage=True)
        self.assertEqual(len(_names(out)), 49)
        self.assertEqual([c for c, _kept, _err in res.salvaged], ["chunk_2.fastq"])

    def test_nothing_readable_is_a_clear_error(self):
        for p in self.bc.iterdir():
            p.unlink()
        (self.bc / "chunk_9.fastq.gz").write_bytes(b"this is not gzip at all")
        with self.assertRaisesRegex(concat_step.ChunkReadError, "chunk_9.fastq.gz"):
            concat_step.concat_barcode(self.bc, self.tmp / "out.fastq", compress=False,
                                       salvage=True)


class TestPipelineSalvages(_Tmp):
    """run_barcode with the real concat and trim and everything after them faked."""

    def setUp(self):
        super().setUp()
        _gz(self.bc / "chunk_0.fastq.gz", _reads(40, 0))
        _truncated_gz(self.bc / "chunk_1.fastq.gz", _reads(400, 1000))

    def _run(self, compress: str):
        f = FakeStages()
        keep_real = {("concat_barcode", concat_step), ("run", pipeline.stats_step)}
        with ExitStack() as stack:
            for p in f.patches():
                if (p.attribute, p.getter()) in keep_real:
                    continue
                stack.enter_context(p)
            res = pipeline.run_barcode("barcode07", self.bc, self.tmp / "sub",
                                       PipelineConfig(compress=compress))
        return res

    def test_gzip_intermediates_salvage_at_trim(self):
        res = self._run("on")
        self.assertEqual(res.status, "ok", res.error)
        trimmed = next((self.tmp / "sub" / "03_trim").glob("barcode07.fastq*"))
        self.assertGreater(len(_names(trimmed)), 40)

    def test_plain_intermediates_salvage_at_concat(self):
        res = self._run("off")
        self.assertEqual(res.status, "ok", res.error)
        trimmed = next((self.tmp / "sub" / "03_trim").glob("barcode07.fastq*"))
        self.assertGreater(len(_names(trimmed)), 40)


if __name__ == "__main__":
    unittest.main()

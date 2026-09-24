"""Two changes that make a run faster without changing any result.

1. concat: a barcode that is a single plain FASTQ was gzipped into its concat copy whenever
   intermediates are gzipped (41 s of CPU over 16 profiled barcodes). It is now hard-linked
   as a plain .fastq instead: no compression and no extra disk at all, since a link shares
   the file's blocks. A filesystem that can't link falls back to the gzip copy.
2. auto: barcodes are handed to the worker pool largest input first (longest-processing-time
   first), so a big barcode is not the last one started while the other workers sit idle.

Run:  python -m unittest tests.test_wsb_speed -v
"""

from __future__ import annotations

import contextlib
import gzip
import io
import os
import shutil
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

from validation_engine import cli, fastq, pipeline
from validation_engine.config import PipelineConfig
from validation_engine.pipeline import BarcodeResult
from validation_engine.steps import concat as concat_step

try:
    from test_wsb_pipeline_wiring import FakeStages
except ImportError:
    from tests.test_wsb_pipeline_wiring import FakeStages


def _reads(n: int, start: int = 0) -> str:
    return "".join(f"@r{i}\n{'ACGT' * 15}\n+\n{'I' * 60}\n" for i in range(start, start + n))


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.bc = self.tmp / "barcode07"
        self.bc.mkdir()


class TestSinglePlainChunkIsLinked(_Tmp):
    def test_linked_as_plain_even_when_gzip_is_on(self):
        chunk = self.bc / "reads.fastq"
        chunk.write_text(_reads(20))
        res = concat_step.concat_barcode(self.bc, self.tmp / "barcode07.fastq.gz", compress=True)
        self.assertEqual(res.output, self.tmp / "barcode07.fastq")
        self.assertFalse((self.tmp / "barcode07.fastq.gz").exists())
        self.assertEqual(os.stat(res.output).st_ino, os.stat(chunk).st_ino)   # a link, no copy

    def test_a_filesystem_that_cannot_link_gets_the_gzip_copy(self):
        (self.bc / "reads.fastq").write_text(_reads(20))
        with mock.patch.object(concat_step.os, "link", side_effect=OSError("cross-device")):
            res = concat_step.concat_barcode(self.bc, self.tmp / "barcode07.fastq.gz",
                                             compress=True)
        self.assertEqual(res.output, self.tmp / "barcode07.fastq.gz")
        self.assertEqual(len(list(fastq.iter_records(res.output))), 20)

    def test_several_plain_chunks_are_still_gzipped_together(self):
        (self.bc / "a.fastq").write_text(_reads(5))
        (self.bc / "b.fastq").write_text(_reads(5, 100))
        res = concat_step.concat_barcode(self.bc, self.tmp / "barcode07.fastq.gz", compress=True)
        self.assertEqual(res.output.name, "barcode07.fastq.gz")
        self.assertEqual(len(list(fastq.iter_records(res.output))), 10)

    def test_a_salvage_after_the_link_leaves_exactly_one_copy(self):
        # the linked plain chunk is truncated; trim fails, the salvage writes the gzip copy,
        # and the plain link must go or trim would read every read twice
        text = _reads(30)
        (self.bc / "reads.fastq").write_text(text[: len(text) - 25])
        keep_real = {("concat_barcode", concat_step), ("run", pipeline.stats_step)}
        with ExitStack() as stack:
            for p in FakeStages().patches():
                if (p.attribute, p.getter()) not in keep_real:
                    stack.enter_context(p)
            res = pipeline.run_barcode("barcode07", self.bc, self.tmp / "sub",
                                       PipelineConfig(compress="on"))
        self.assertEqual(res.status, "ok", res.error)
        concat_files = sorted(p.name for p in (self.tmp / "sub" / "01_concat").iterdir()
                              if fastq.is_fastq(p))
        self.assertEqual(concat_files, ["barcode07.fastq.gz"])
        trimmed = next((self.tmp / "sub" / "03_trim").glob("barcode07.fastq*"))
        self.assertEqual(len(list(fastq.iter_records(trimmed))), 29)


class TestLargestBarcodeFirst(_Tmp):
    def test_auto_submits_barcodes_largest_input_first(self):
        inn = self.tmp / "in"
        for bc, n in (("barcode01", 5), ("barcode02", 50), ("barcode03", 500), ("barcode04", 20)):
            (inn / bc).mkdir(parents=True)
            (inn / bc / "r.fastq").write_text(_reads(n))
        order = []

        def fake_task(task):
            order.append(task[0])
            return BarcodeResult(task[0], task[2], produced=True, length=100, circular=True)

        with mock.patch.object(cli.pipeline_mod, "_run_barcode_task", fake_task), \
                mock.patch.object(cli.pipeline_mod, "publish", lambda o: None), \
                mock.patch.object(cli.qc_mod, "run", lambda *a, **k: []), \
                contextlib.redirect_stdout(io.StringIO()):
            rc = cli.main(["auto", str(inn), "-o", str(self.tmp / "out"), "--no-progress"])
        self.assertEqual(rc, 0)
        self.assertEqual(order, ["barcode03", "barcode02", "barcode04", "barcode01"])


if __name__ == "__main__":
    unittest.main()

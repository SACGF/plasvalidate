"""A barcode that errors leaves <subtree>/_error.json saying what went wrong and where.

Errored barcodes vanished from qc_summary.tsv: QC listed only barcodes that reached
subsampling or polishing, and nothing on disk recorded the error. run_barcode now writes
{"error": "<ExcType>: <message>", "stage": "<stage that was running>"} when a barcode errors,
for QC to report as the FAIL reason, and removes a stale one at the start of every run, so a
barcode that later succeeds is not still reported as failed.

Run:  python -m unittest tests.test_wsb_error_marker -v
"""

from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

from validation_engine import pipeline

try:
    from test_wsb_pipeline_wiring import FakeStages, run_barcode
except ImportError:
    from tests.test_wsb_pipeline_wiring import FakeStages, run_barcode


class TestErrorMarker(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        self.sub = self.root / "sub"
        self.raw = self.root / "raw"
        self.raw.mkdir()

    def _fail_at_polish(self, **kw):
        def boom(*a, **k):
            raise RuntimeError("medaka exploded")

        with ExitStack() as stack:
            for p in FakeStages().patches():
                stack.enter_context(p)
            stack.enter_context(mock.patch.object(pipeline.polish_step, "run", boom))
            return pipeline.run_barcode("barcode07", self.raw, self.sub,
                                        pipeline.PipelineConfig(), **kw)

    def test_an_error_is_recorded_with_its_stage(self):
        res = self._fail_at_polish()
        self.assertEqual(res.status, "error")
        marker = json.loads((self.sub / "_error.json").read_text())
        self.assertEqual(marker, {"error": "RuntimeError: medaka exploded", "stage": "polish"})

    def test_a_later_successful_run_removes_it(self):
        self._fail_at_polish()
        run_barcode(FakeStages(), self.sub)
        self.assertFalse((self.sub / "_error.json").exists())

    def test_a_resumed_run_removes_it_too(self):
        run_barcode(FakeStages(), self.sub)
        self._fail_at_polish(start="polish")
        self.assertTrue((self.sub / "_error.json").exists())
        run_barcode(FakeStages(), self.sub, start="polish")
        self.assertFalse((self.sub / "_error.json").exists())

    def test_an_earlier_runs_end_marker_is_gone_while_it_runs(self):
        # the report reads _timings.json as "this barcode is over"; a rerun into the same
        # folder must not look finished before it is
        run_barcode(FakeStages(), self.sub)
        self.assertTrue((self.sub / "_timings.json").exists())
        seen = []

        def polish(*a, **k):
            seen.append((self.sub / "_timings.json").exists())
            raise RuntimeError("stop here")

        with ExitStack() as stack:
            for p in FakeStages().patches():
                stack.enter_context(p)
            stack.enter_context(mock.patch.object(pipeline.polish_step, "run", polish))
            pipeline.run_barcode("barcode07", self.raw, self.sub, pipeline.PipelineConfig(),
                                 start="polish")
        self.assertEqual(seen, [False])
        self.assertTrue((self.sub / "_timings.json").exists())     # and back at the end

    def test_a_clean_run_writes_none(self):
        run_barcode(FakeStages(), self.sub)
        self.assertFalse((self.sub / "_error.json").exists())


if __name__ == "__main__":
    unittest.main()

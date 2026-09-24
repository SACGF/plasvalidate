"""What the portal worker actually hands the pipeline.

Portal jobs run in tmpfs scratch, so they write plain intermediates while it has room (gzip
only once it fills, with an engine that has automatic compression) and free each stage's read
copy once the next stage has consumed it; the CLI keeps both off. This
drives the real ``jobs.run_sample_job`` for a queued sample and records the PipelineConfig it
passes to ``pipeline.run_barcode``, instead of grepping jobs.py for the assignment (which
passed with the line commented out, and only from the repo root).

Run (web env, repo root):  python -m unittest tests_web.test_wse_portal_job_config -v
"""

from __future__ import annotations

import os
from unittest import mock

from tests_web.harness import PortalTest

from plasvalidate import jobs, models
from validation_engine import pipeline
from validation_engine.config import PipelineConfig

from tests._support import temp_dir


class PortalJobConfigTest(PortalTest):
    def setUp(self):
        super().setUp()
        # run_sample_job points TMPDIR/TEMP/TMP at the job's scratch; put them back after.
        saved = {k: os.environ.get(k) for k in ("TMPDIR", "TEMP", "TMP")}

        def restore():
            for k, v in saved.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v
        self.addCleanup(restore)

    def _run_job(self):
        raw = temp_dir(self)
        (raw / "barcode01").mkdir()
        (raw / "barcode01" / "reads.fastq").write_text("@r1\nACGT\n+\nIIII\n")
        run, (sample,) = self.make_run(1, job_status=models.JOB_QUEUED)
        run.raw_path = str(raw)
        self.db.commit()

        seen: list[PipelineConfig] = []

        def fake_run_barcode(barcode, raw_dir, subtree, config, **kw):
            seen.append(config)
            return pipeline.BarcodeResult(barcode=barcode, subtree=subtree, status="error",
                                          error="stopped by the test")

        with mock.patch.object(pipeline, "run_barcode", fake_run_barcode):
            jobs.run_sample_job(sample.id)
        self.assertEqual(len(seen), 1, "the worker never reached the pipeline")
        return seen[0], self.reload(sample.job)

    def test_portal_jobs_write_plain_intermediates_and_free_consumed_reads(self):
        config, job = self._run_job()
        # the portal's rule: "auto" with a tri-state engine (plain until scratch fills),
        # plain with an on/off one
        self.assertEqual(config.compress, jobs.scratch_compress_setting())
        if not isinstance(PipelineConfig().compress, str):
            self.assertIs(config.compress, False)
        self.assertTrue(config.free_consumed_reads)
        self.assertEqual(job.status, models.JOB_ERROR)        # the fake stopped it, as intended

    def test_the_cli_defaults_are_the_opposite(self):
        self.assertTrue(PipelineConfig().compress)
        self.assertFalse(PipelineConfig().free_consumed_reads)

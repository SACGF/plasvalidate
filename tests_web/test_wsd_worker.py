"""The pipeline worker's decisions, driven through run_sample_job with the pipeline faked.

run_sample_job had no test at all: how it configures a job (scratch compression, freeing
consumed reads), when it re-runs a tandem at the unit size, and the multi-size ranking that
prefers a single-copy plasmid over a tandem could all be broken without a test noticing. The
retention sweep likewise could delete a run whose report was still within its window."""

from __future__ import annotations

import dataclasses
import datetime as dt
import os
import shutil
import tempfile
from pathlib import Path
from unittest import mock

from tests_web.harness import PortalTest

from plasvalidate import jobs, models, services
from plasvalidate.config import settings


class FakePipelineTest(PortalTest):
    """One queued sample, run through run_sample_job with the pipeline faked (``_work``)."""

    def setUp(self):
        super().setUp()
        # run_sample_job points TMPDIR/TEMP/TMP at the job's scratch, which is deleted after:
        # put them back, or every later test's child processes fall back to /tmp.
        saved = {k: os.environ.get(k) for k in ("TMPDIR", "TEMP", "TMP")}

        def restore():
            for k, v in saved.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v
        self.addCleanup(restore)
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.run, [self.sample] = self.make_run(1, job_status=models.JOB_QUEUED)
        raw = Path(tempfile.mkdtemp()) / "fastq_pass"
        (raw / "barcode01").mkdir(parents=True)
        (raw / "barcode01" / "r.fastq").write_text("@r\nACGT\n+\nIIII\n")
        self.run.raw_path = str(raw)
        self.run.submitted = True
        self.db.commit()
        self.seen: dict = {}
        self.reruns: list = []

        from validation_engine import pipeline, qc
        length = {"n": 4690}

        def fake_run_barcode(barcode, raw_dir, subtree, config, **kw):
            self.seen["config"] = config
            return pipeline.BarcodeResult(barcode=barcode, subtree=subtree, produced=True,
                                          length=length["n"], circular=True, status="ok")

        def fake_candidates(barcode, raw_dir, base, config, sizes, run_id, sheet, **kw):
            self.reruns.append(list(sizes))
            return kw["baseline"][1], kw["baseline"][2]

        self.length = length
        for target, name, fn in (
                (pipeline, "run_barcode", fake_run_barcode),
                (jobs, "_run_candidate_sizes", fake_candidates),
                (jobs, "_candidate_sizes", lambda sub, bc: []),
                (jobs, "_flush_deliverables", lambda sub, s, sheet, *a, **k: Path(tempfile.mkdtemp())),
                (jobs, "_gzip_input_reads", lambda d: None),
                (jobs, "_refine_basechanges", lambda sub, bc: (0, 0, 0)),
                (qc, "run", lambda sub, sheet=None: [])):
            p = mock.patch.object(target, name, fn)
            p.start()
            self.addCleanup(p.stop)

    def _work(self, copies=1):
        with mock.patch.object(jobs, "_tandem_copies_of", lambda sub, bc: copies):
            return jobs.run_sample_job(self.sample.id)


class WorkerDecisionTest(FakePipelineTest):
    def test_a_job_is_configured_for_ram_backed_scratch(self):
        self.assertEqual(self._work(), "done")
        cfg = self.seen["config"]
        self.assertEqual(cfg.compress, jobs.scratch_compress_setting())
        self.assertTrue(cfg.free_consumed_reads)
        self.assertEqual(cfg.medaka_timeout, 600)
        self.assertEqual(cfg.flye_max_gb, 16.0)

    def test_a_concatemer_is_rerun_at_its_unit_size(self):
        self.assertEqual(self._work(copies=2), "done")
        self.assertEqual(self.reruns, [[4690, 2345]])

    def test_a_single_copy_plasmid_is_not_rerun(self):
        self._work(copies=1)
        self.assertEqual(self.reruns, [])

    def test_the_rerun_respects_a_configuration_that_turns_the_tandem_check_off(self):
        cfg = models.Configuration(name="no-tandem", owner_id=self.run.owner_id,
                                   settings_json='{"qc_disable_tandem_fail": true}')
        self.db.add(cfg)
        self.db.flush()
        self.sample.configuration_id = cfg.id
        self.db.commit()
        self._work(copies=2)
        self.assertEqual(self.reruns, [])

    def test_several_size_peaks_run_every_candidate(self):
        with mock.patch.object(jobs, "_candidate_sizes", lambda sub, bc: [4690, 2345]):
            self._work()
        self.assertEqual(self.reruns, [[4690, 2345]])


class MultiSizeRankingTest(PortalTest):
    def test_a_single_copy_plasmid_outranks_a_tandem(self):
        from validation_engine import pipeline
        res = pipeline.BarcodeResult(barcode="b", subtree=Path("/x"), produced=True,
                                     length=4690, circular=True)
        with mock.patch.object(jobs, "_refine_mean_agreement", lambda sub, bc: 0.99), \
                mock.patch.object(jobs, "_feature_count", lambda sub, bc: 5):
            with mock.patch.object(jobs, "_tandem_copies_of", lambda sub, bc: 2):
                tandem = jobs._size_run_score(Path("/t"), "b", res)
            with mock.patch.object(jobs, "_tandem_copies_of", lambda sub, bc: 1):
                single = jobs._size_run_score(Path("/s"), "b", res)
        self.assertGreater(single, tandem)


class RetentionKeepsViewableReportsTest(PortalTest):
    def test_a_run_whose_reads_were_reaped_keeps_its_report_until_it_expires(self):
        run, [s] = self.make_run(1, job_status=models.JOB_DONE)
        run.submitted = True
        run.raw_path = str(Path(tempfile.mkdtemp()) / "gone" / "fastq_pass")   # reads reaped
        # an old run (so the sweep looks at it) whose report is recent (a re-run): the report
        # is inside its retention window and must be kept although the reads are gone
        run.created_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=10)
        s.job.finished_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=2)
        self.db.commit()
        run_id = run.id
        services.purge_expired_runs()
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.Run, run_id), "a viewable report was deleted")

    def test_a_spent_run_with_no_report_and_no_reads_is_dropped(self):
        run, [s] = self.make_run(1, job_status=models.JOB_PENDING)
        run.submitted = True
        run.raw_path = str(Path(tempfile.mkdtemp()) / "gone" / "fastq_pass")
        run.created_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=60)
        self.db.commit()
        run_id = run.id
        services.purge_expired_runs()
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.Run, run_id))


class ScratchCompressionTest(PortalTest):
    def test_todays_engine_keeps_plain_scratch(self):
        from validation_engine.config import PipelineConfig
        if isinstance(PipelineConfig().compress, str):
            self.skipTest("the engine already has the tri-state setting")
        self.assertIs(jobs.scratch_compress_setting(), False)

    def test_an_engine_with_automatic_compression_gets_auto(self):
        import validation_engine.config as vc

        @dataclasses.dataclass
        class TriState:
            compress: str = "auto"

        with mock.patch.object(vc, "PipelineConfig", TriState):
            self.assertEqual(jobs.scratch_compress_setting(), "auto")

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

    def test_portal_jobs_share_one_annotation_cache_under_the_data_dir(self):
        from plasvalidate.config import settings
        with mock.patch.object(settings, "annotate_cache_gb", 0.75):
            config, _job = self._run_job()
        self.assertTrue(config.annotate_cache)
        self.assertEqual(config.annotate_cache_dir,
                         str(settings.data_dir / "cache" / "plannotate"))
        self.assertEqual(config.annotate_cache_max_gb, 0.75)
        self.assertEqual(config.annotate_cache_max_days, settings.annotate_cache_days)
        self.assertEqual(config.annotate_cache_scope, "")

    def test_a_per_user_annotation_cache_is_scoped_to_the_owner(self):
        from plasvalidate.config import settings
        with mock.patch.object(settings, "annotate_cache_per_user", True):
            config, _job = self._run_job()
        run = self.db.get(models.Run, self.db.query(models.Run).one().id)
        self.assertEqual(config.annotate_cache_scope, str(run.owner_id))

    def test_the_portal_can_turn_the_annotation_cache_off(self):
        from plasvalidate.config import settings
        with mock.patch.object(settings, "annotate_cache_enabled", False):
            config, _job = self._run_job()
        self.assertFalse(config.annotate_cache)

    def test_a_configuration_cannot_point_the_cache_elsewhere(self):
        # a stored configuration is merged into the PipelineConfig field by field; the cache
        # settings belong to the server, so the worker sets them after the merge
        from plasvalidate import configs
        from plasvalidate.config import settings
        real = configs.merge_pipeline_config

        def merged(cfg_row, *, threads):
            c = real(cfg_row, threads=threads)
            c.annotate_cache_dir, c.annotate_cache_scope = "/elsewhere", "someone"
            return c
        with mock.patch.object(configs, "merge_pipeline_config", side_effect=merged):
            config, _job = self._run_job()
        self.assertEqual(config.annotate_cache_dir,
                         str(settings.data_dir / "cache" / "plannotate"))
        self.assertEqual(config.annotate_cache_scope, "")

    def test_the_watchdog_ages_out_cache_entries_even_when_nothing_is_stored(self):
        import time
        from plasvalidate import services
        from plasvalidate.config import settings
        from validation_engine import annotate_cache as ac
        cache = ac.AnnotateCache(settings.annotate_cache_dir)
        old, new = (cache.base / "aa" / ("aa" + c * 62) for c in "01")
        for entry in (old, new):
            entry.mkdir(parents=True)
            (entry / ac.MANIFEST).write_text("{}")
        stale = time.time() - (settings.annotate_cache_days + 1) * 86400
        os.utime(old / ac.MANIFEST, (stale, stale))
        self.addCleanup(__import__("shutil").rmtree, settings.annotate_cache_dir, True)
        # even with the cache switched off, what it already holds still ages out
        with mock.patch.object(settings, "annotate_cache_enabled", False):
            services.prune_annotate_cache()
        self.assertFalse(old.exists())
        self.assertTrue(new.exists())

    def test_the_cache_settings_come_from_the_environment(self):
        from plasvalidate import config as portal_config
        data = temp_dir(self)
        base = {"PLASVALIDATE_DATA_DIR": str(data), "PLASVALIDATE_SECRET_KEY": "k"}
        with mock.patch.dict(os.environ, base):
            for k in [k for k in os.environ if k.startswith("PLASVALIDATE_ANNOTATE_CACHE")]:
                os.environ.pop(k)
            s = portal_config.load_settings()
        self.assertEqual((s.annotate_cache_dir, s.annotate_cache_enabled,
                          s.annotate_cache_per_user, s.annotate_cache_gb),
                         (data.resolve() / "cache" / "plannotate", True, False, 2.0))
        self.assertEqual(s.annotate_cache_days,
                         max(portal_config.RETENTION_DAYS, portal_config.ANON_RETENTION_DAYS))
        with mock.patch.dict(os.environ, {**base,
                                          "PLASVALIDATE_ANNOTATE_CACHE": "off",
                                          "PLASVALIDATE_ANNOTATE_CACHE_DIR": str(data / "c"),
                                          "PLASVALIDATE_ANNOTATE_CACHE_PER_USER": "1",
                                          "PLASVALIDATE_ANNOTATE_CACHE_GB": "0.5",
                                          "PLASVALIDATE_ANNOTATE_CACHE_DAYS": "7"}):
            s = portal_config.load_settings()
        self.assertEqual((s.annotate_cache_dir, s.annotate_cache_enabled,
                          s.annotate_cache_per_user, s.annotate_cache_gb, s.annotate_cache_days),
                         ((data / "c").resolve(), False, True, 0.5, 7.0))
        # a typo falls back to the default instead of stopping the portal
        with mock.patch.dict(os.environ, {**base, "PLASVALIDATE_ANNOTATE_CACHE_GB": "two"}), \
                self.assertLogs("plasvalidate", "WARNING"):
            self.assertEqual(portal_config.load_settings().annotate_cache_gb, 2.0)

    def test_the_cli_defaults_are_the_opposite(self):
        self.assertTrue(PipelineConfig().compress)
        self.assertFalse(PipelineConfig().free_consumed_reads)

"""1.3.1 (C2b): an offline server (PLASVALIDATE_OFFLINE=1).

A sample whose reads need a Medaka model the server lacks errors, saying so, instead of
Medaka trying to download it (and a polish that fails becoming a FAIL whose reason is to run
the sample again). The setting reaches each job's pipeline config, the error is explained in
plain words, and the worker says at start which default models are missing.

Run (web env, repo root):  python -m unittest tests_web.test_offline_portal -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import dataclasses
import os
import unittest
from unittest import mock

from plasvalidate import cli as pv_cli, jobs
from plasvalidate import config as pv_config
from plasvalidate.config import settings
from validation_engine import medaka_models
from validation_engine.config import PipelineConfig
from validation_engine.steps import polish as polish_step


class OfflineSettingTest(unittest.TestCase):
    def test_the_environment_flag(self):
        with mock.patch.dict(os.environ, {"PLASVALIDATE_OFFLINE": "1"}):
            self.assertTrue(pv_config.load_settings().offline)
        with mock.patch.dict(os.environ, {"PLASVALIDATE_OFFLINE": "0"}):
            self.assertFalse(pv_config.load_settings().offline)

    def test_it_reaches_the_jobs_config(self):
        self.addCleanup(setattr, polish_step, "OFFLINE_WHERE", polish_step.OFFLINE_WHERE)
        cfg = PipelineConfig()
        with mock.patch.object(jobs, "settings", dataclasses.replace(settings, offline=True)):
            jobs._set_offline(cfg)
        self.assertTrue(cfg.offline)
        self.assertEqual(polish_step.OFFLINE_WHERE, "server")
        cfg = PipelineConfig()
        with mock.patch.object(jobs, "settings", dataclasses.replace(settings, offline=False)):
            jobs._set_offline(cfg)
        self.assertFalse(cfg.offline)

    def test_the_error_in_plain_words(self):
        got = jobs.explain_error("ModelMissing: Medaka model r1041_e82_400bps_hac_v4.2.0 isn't "
                                 "installed, and this server is offline")
        self.assertEqual(got, {
            "headline": "This server is offline and lacks the Medaka model these reads need",
            "advice": "The server's administrator can install it with validation-engine "
                      "models fetch."})

    def test_the_worker_logs_missing_default_models(self):
        cat = medaka_models.Catalogue(("a", "b"), {}, "a", (), "b", ("/nonexistent",))
        with mock.patch.object(medaka_models, "catalogue", lambda *a: cat), \
                mock.patch.object(medaka_models, "model_set", lambda c, w: ["a", "b"]), \
                self.assertLogs("plasvalidate.worker", "WARNING") as logs:
            pv_cli._log_offline_models()
        self.assertIn("2 of 2 default Medaka models aren't installed", logs.output[0])


if __name__ == "__main__":
    unittest.main()

"""A public server runs every job with a Medaka timeout and a Flye memory cap, while the
engine's own defaults stay off so CLI and benchmark output is unchanged."""

from __future__ import annotations

import unittest

from tests_web import harness   # noqa: F401  (sets the temp-DB env, imports plasvalidate)

from plasvalidate import configs, models
from validation_engine.config import PipelineConfig


class PortalSafetyCapsTest(unittest.TestCase):
    def test_default_run_gets_both_caps(self):
        pc = configs.merge_pipeline_config(None, threads=1)
        self.assertEqual(pc.medaka_timeout, 600)
        self.assertEqual(pc.flye_max_gb, 16.0)

    def test_a_named_config_without_the_keys_still_gets_them(self):
        cfg = models.Configuration(name="fast", settings_json='{"subsamples": 3}')
        pc = configs.merge_pipeline_config(cfg, threads=1)
        self.assertEqual(pc.medaka_timeout, 600)
        self.assertEqual(pc.flye_max_gb, 16.0)

    def test_a_config_can_lower_the_memory_cap_but_not_lift_or_disable_it(self):
        low = models.Configuration(name="low", settings_json='{"flye_max_gb": 8.0}')
        self.assertEqual(configs.merge_pipeline_config(low, threads=1).flye_max_gb, 8.0)
        big = models.Configuration(name="big", settings_json='{"flye_max_gb": 32.0}')
        self.assertEqual(configs.merge_pipeline_config(big, threads=1).flye_max_gb, 16.0)
        off = models.Configuration(name="off", settings_json='{"flye_max_gb": 0.0}')
        self.assertEqual(configs.merge_pipeline_config(off, threads=1).flye_max_gb, 16.0)

    def test_config_screen_shows_the_value_the_portal_runs(self):
        self.assertEqual(configs.engine_defaults()["flye_max_gb"], 16.0)

    def test_engine_defaults_are_unchanged(self):
        pc = PipelineConfig()
        self.assertEqual(pc.medaka_timeout, 0)
        self.assertEqual(pc.flye_max_gb, 0.0)


if __name__ == "__main__":
    unittest.main()

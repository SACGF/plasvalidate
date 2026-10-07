"""The configuration page offers every engine setting a user may change, and the settings
documentation (docs/pipeline-settings.md, linked from the README) names every setting on the
page and every pipeline flag.

The page had no field for when a barcode is assembled (the share of the target coverage, the
setting the A/B moved to 0.4) or for the Medaka timeout the server caps; the README listed
the portal's environment variables but none of the pipeline settings or their flags.
validation_engine.config lists the settings that are deliberately not on the page (CLI only,
or internal) with the reason for each, and these tests hold the lists to the code.

Run:  python -m unittest tests_web.test_config_coverage -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import argparse
import re
import unittest
from dataclasses import fields
from pathlib import Path

from plasvalidate import configs
from validation_engine import cli
from validation_engine.config import (
    CLI_ONLY_SETTINGS, INTERNAL_SETTINGS, PORTAL_ONLY_SETTINGS, PipelineConfig,
)

SETTINGS_DOC = (Path(__file__).resolve().parents[1] / "docs" / "pipeline-settings.md").read_text(
    encoding="utf-8")


def _auto_flags() -> set[str]:
    parser = cli.build_parser()
    sub = next(a for a in parser._actions if isinstance(a, argparse._SubParsersAction))
    return {o for a in sub.choices["auto"]._actions for o in a.option_strings
            if o.startswith("--") and o != "--help"}


class PageCoverageTest(unittest.TestCase):
    def test_every_setting_is_on_the_page_or_listed_as_not(self):
        on_page = set(configs.FIELDS_BY_KEY)
        everything = {f.name for f in fields(PipelineConfig)}
        self.assertTrue(on_page <= everything, sorted(on_page - everything))
        not_on_page = set(INTERNAL_SETTINGS) | set(CLI_ONLY_SETTINGS)
        self.assertEqual(sorted(everything - not_on_page), sorted(on_page))
        self.assertTrue(set(PORTAL_ONLY_SETTINGS) <= on_page)

    def test_the_new_fields_and_their_ranges(self):
        f = configs.FIELDS_BY_KEY["min_coverage_frac"]
        self.assertEqual(configs.value_range(f), (0.2, 1.0))
        self.assertEqual(configs.coerce(f, "0.6"), 0.6)
        with self.assertRaises(ValueError):
            configs.coerce(f, "0.1")
        f = configs.FIELDS_BY_KEY["medaka_timeout"]
        self.assertEqual(configs.value_range(f), (60, 600))
        self.assertEqual(configs.engine_defaults()["medaka_timeout"], 600)
        with self.assertRaises(ValueError):
            configs.coerce(f, "3600")

    def test_a_merged_configuration_carries_them(self):
        import json
        from plasvalidate import models
        cfg = models.Configuration(name="c", settings_json=json.dumps(
            {"min_coverage_frac": 0.8, "medaka_timeout": 300}))
        pc = configs.merge_pipeline_config(cfg, threads=1)
        self.assertEqual((pc.min_coverage_frac, pc.medaka_timeout), (0.8, 300))


class SettingsDocTest(unittest.TestCase):
    def test_every_field_on_the_page_is_documented(self):
        for f in configs.FIELDS:
            with self.subTest(key=f.key):
                self.assertIn(f.label, SETTINGS_DOC)

    def test_every_pipeline_flag_is_documented(self):
        named = set(re.findall(r"(?<![\w-])--[a-z][a-z0-9-]+", SETTINGS_DOC))
        missing = sorted(_auto_flags() - named)
        self.assertEqual(missing, [])

    def test_every_flag_the_doc_gives_for_a_setting_exists(self):
        named = set(re.findall(r"(?<![\w-])--[a-z][a-z0-9-]+", SETTINGS_DOC))
        self.assertEqual(sorted(named - _auto_flags()), [])


if __name__ == "__main__":
    unittest.main()

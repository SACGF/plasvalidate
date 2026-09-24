"""The portal exposes Canu as a PRIMARY assembler and merges the choice into the engine
config (it used to be a stored-but-ignored placeholder)."""

from __future__ import annotations

import unittest

from tests_web import harness   # noqa: F401  (sets the temp-DB env, imports plasvalidate)

from plasvalidate import configs, models


class AssemblerPrimaryPortalTest(unittest.TestCase):
    def test_assembler_is_now_a_real_merged_field(self):
        self.assertIn("assembler", configs._pipeline_field_names())

    def test_assembler_dropdown_offers_flye_miniasm_and_canu_where_installed(self):
        import shutil
        from unittest import mock
        f = next(x for x in configs.FIELDS if x.key == "assembler")
        self.assertEqual(tuple(f.choices), ("flye", "miniasm", "canu"))
        with mock.patch.object(shutil, "which", lambda name: None):
            self.assertEqual(configs.available_choices(f), ("flye", "miniasm"))
        with mock.patch.object(shutil, "which", lambda name: "/usr/bin/" + name):
            self.assertEqual(configs.available_choices(f), ("flye", "miniasm", "canu"))

    def test_merge_applies_the_canu_primary_choice(self):
        cfg = models.Configuration(name="canu-primary", settings_json='{"assembler": "canu"}')
        pc = configs.merge_pipeline_config(cfg, threads=1)
        self.assertEqual(pc.assembler, "canu")

    def test_default_primary_is_miniasm_with_a_flye_fallback(self):
        self.assertEqual(configs.engine_defaults()["assembler"], "miniasm")
        self.assertEqual(configs.engine_defaults()["fallback_assembler"], "flye")


if __name__ == "__main__":
    unittest.main()

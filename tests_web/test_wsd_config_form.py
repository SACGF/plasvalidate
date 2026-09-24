"""The configuration form shows what will run, saves what it shows, and can't lift the caps.

- A bool the configuration doesn't store explicitly was rendered unchecked, whatever its
  default, so saving ANY configuration (the built-in Fast preset included) silently turned
  off read consensus, the hard retry, mixed-clone and structural checks, repolish and more.
- The assembler menus offered Flye or Canu as primary and never Flye as fallback; a stored
  value not in the menu (miniasm as primary) rendered with nothing selected, so saving put the
  default back; and any submitted value was accepted, offered or not.
- The public server's safety caps were defaults: a configuration could raise the Flye memory
  cap, switch it off with 0, or send every read to Medaka."""

from __future__ import annotations

import re
import shutil

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, configs, models


def _checked(html: str, key: str) -> bool:
    m = re.search(rf'<input type="checkbox" name="{key}"[^>]*>', html)
    assert m, f"no checkbox for {key}"
    return "checked" in m.group(0)


def _selected(html: str, key: str) -> str | None:
    m = re.search(rf'<select name="{key}">(.*?)</select>', html, re.S)
    assert m, f"no select for {key}"
    s = re.search(r'<option value="([^"]*)"[^>]*selected', m.group(1))
    return s.group(1) if s else None


class ConfigFormTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="cfg@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _config(self, overrides: dict, name="c"):
        return configs.create_config(self.db, self.user.id, name, overrides, None, None)

    def test_unstored_bools_render_at_their_default(self):
        cfg = self._config({"subsamples": 3, "max_subsamples": 3})       # the Fast preset
        html = self.client.get(f"/configurations/{cfg.id}").text
        defaults = configs.engine_defaults()
        for f in configs.FIELDS:
            if f.kind == "bool" and f.section != "Report":
                self.assertEqual(_checked(html, f.key), bool(defaults[f.key]), f.key)

    def test_a_stored_bool_still_wins(self):
        cfg = self._config({"read_consensus_enabled": False, "two_pass_sketch": True})
        html = self.client.get(f"/configurations/{cfg.id}").text
        self.assertFalse(_checked(html, "read_consensus_enabled"))
        self.assertTrue(_checked(html, "two_pass_sketch"))

    def test_saving_the_fast_preset_as_rendered_keeps_the_default_checks_on(self):
        configs.ensure_builtin_configs(self.db, self.user.id)
        fast = self.db.query(models.Configuration).filter_by(name="Fast").one()
        html = self.client.get(f"/configurations/{fast.id}").text
        form = {"name": "Fast", "subsamples": "3", "max_subsamples": "3"}
        for f in configs.FIELDS:                     # the browser submits the checked boxes
            if f.kind == "bool" and re.search(rf'<input type="checkbox" name="{f.key}"[^>]*checked', html):
                form[f.key] = "on"
        self.assertEqual(self.client.post(f"/configurations/{fast.id}", data=form).status_code, 302)
        self.db.expire_all()
        pc = configs.merge_pipeline_config(self.db.get(models.Configuration, fast.id), threads=1)
        for key in ("read_consensus_enabled", "hard_retry", "het_enabled", "structural_enabled",
                    "repolish", "medaka_bacteria"):
            self.assertTrue(getattr(pc, key), key)

    def test_assembler_menus_offer_what_this_server_can_run(self):
        self._patch(shutil, "which", lambda name: None)                   # no canu installed
        f = {x.key: x for x in configs.FIELDS}
        self.assertEqual(configs.available_choices(f["assembler"]), ("flye", "miniasm"))
        self.assertEqual(configs.available_choices(f["fallback_assembler"]), ("flye", "miniasm", "none"))
        self._patch(shutil, "which", lambda name: f"/usr/bin/{name}")
        self.assertIn("canu", configs.available_choices(f["assembler"]))

    def test_a_stored_choice_is_shown_selected(self):
        cfg = self._config({"assembler": "miniasm", "fallback_assembler": "flye"})
        html = self.client.get(f"/configurations/{cfg.id}").text
        self.assertEqual(_selected(html, "assembler"), "miniasm")
        self.assertEqual(_selected(html, "fallback_assembler"), "flye")

    def test_a_stored_choice_this_server_lacks_is_shown_not_dropped(self):
        self._patch(shutil, "which", lambda name: None)
        cfg = self._config({"assembler": "canu"})
        html = self.client.get(f"/configurations/{cfg.id}").text
        self.assertEqual(_selected(html, "assembler"), "canu")
        self.assertIn("not available", html)

    def test_values_that_are_not_offered_are_refused(self):
        self._patch(shutil, "which", lambda name: None)
        f = {x.key: x for x in configs.FIELDS}
        for key, bad in (("assembler", "spades"), ("assembler", "canu"),
                         ("fallback_assembler", "raven"), ("variants_backend", "gatk")):
            with self.assertRaises(ValueError, msg=f"{key}={bad}"):
                configs.coerce(f[key], bad)
        self.assertEqual(configs.coerce(f["assembler"], "miniasm"), "miniasm")

    def test_an_unoffered_choice_is_a_400_not_a_saved_setting(self):
        cfg = self._config({})
        r = self.client.post(f"/configurations/{cfg.id}", data={"name": "c", "assembler": "spades"})
        self.assertEqual(r.status_code, 400)


class PortalCapsEnforcedTest(PortalTest):
    def _merged(self, overrides: dict):
        import json
        cfg = models.Configuration(name="x", settings_json=json.dumps(overrides))
        return configs.merge_pipeline_config(cfg, threads=1)

    def test_a_configuration_can_lower_the_flye_cap_but_not_lift_it(self):
        self.assertEqual(self._merged({"flye_max_gb": 8.0}).flye_max_gb, 8.0)
        self.assertEqual(self._merged({"flye_max_gb": 32.0}).flye_max_gb, 16.0)
        self.assertEqual(self._merged({"flye_max_gb": 0.0}).flye_max_gb, 16.0)    # "off"

    def test_medaka_always_gets_a_bounded_sample(self):
        self.assertEqual(self._merged({"medaka_max_depth": 0}).medaka_max_depth, 1000.0)
        self.assertEqual(self._merged({"medaka_max_depth": 50000}).medaka_max_depth, 1000.0)
        self.assertEqual(self._merged({"medaka_max_depth": 200}).medaka_max_depth, 200.0)

    def test_timeouts_cannot_be_switched_off(self):
        self.assertEqual(self._merged({"flye_timeout": 0}).flye_timeout, 1800)
        self.assertEqual(self._merged({"medaka_timeout": 99999}).medaka_timeout, 600)

    def test_the_form_refuses_values_outside_the_server_limits(self):
        f = {x.key: x for x in configs.FIELDS}
        for key, bad in (("flye_max_gb", "0"), ("flye_max_gb", "100"),
                         ("medaka_max_depth", "0"), ("flye_timeout", "0")):
            with self.assertRaises(ValueError, msg=f"{key}={bad}"):
                configs.coerce(f[key], bad)
        self.assertEqual(configs.coerce(f["flye_max_gb"], "8"), 8.0)

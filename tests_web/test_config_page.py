"""The configuration page offers the settings 1.0 actually runs with, grouped, and describes
them as they are.

Missing were the refine read choice (V3) and its reads per strand (the report's "about 600x
each"), the hac two-model polish and the E. coli split. "Max consensus coverage" was still
offered although V3 doesn't use it, the Medaka help didn't say what happens to hac and sup
reads, three settings were all called "read consensus", about 40 settings sat in one flat
grid, and the built-in default showed raw True / v3.

Run:  python -m unittest tests_web.test_config_page -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import re

from fastapi.testclient import TestClient
from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, configs, models

NEW = ("refine_selection", "refine_strand_x", "polish_hac_hybrid", "ecoli_split")
GROUPS = ["Reads and sampling", "Assembly", "Consensus", "Polishing", "Read checks",
          "Orientation"]


class FieldsTest(PortalTest):
    def test_the_settings_1_0_runs_with_are_offered(self):
        for key in NEW:
            self.assertIn(key, configs.FIELDS_BY_KEY, key)

    def test_every_pipeline_setting_has_a_group_in_order(self):
        seen = [f.group for f in configs.FIELDS if f.section == "Pipeline"]
        self.assertTrue(all(seen), [f.key for f in configs.FIELDS
                                    if f.section == "Pipeline" and not f.group])
        order = list(dict.fromkeys(seen))
        self.assertEqual(order, GROUPS)

    def test_the_help_says_what_happens(self):
        h = configs.FIELDS_BY_KEY
        self.assertIn("First reads in the file", h["refine_max_coverage"].help)
        self.assertIn("hac", h["medaka_bacteria"].help)
        self.assertIn("sup", h["polish_hac_hybrid"].help)
        self.assertIn("600", h["refine_strand_x"].help)
        labels = [f.label for f in configs.FIELDS]
        self.assertEqual(len(labels), len(set(labels)))
        self.assertFalse(any(lbl.startswith("Read-consensus") for lbl in labels), labels)

    def test_reads_per_strand_stays_within_the_servers_limits(self):
        f = configs.FIELDS_BY_KEY["refine_strand_x"]
        self.assertEqual(configs.coerce(f, "300"), 300.0)
        for bad in ("10", "5000"):
            with self.assertRaises(ValueError):
                configs.coerce(f, bad)

    def test_the_read_choice_accepts_only_its_two_values(self):
        f = configs.FIELDS_BY_KEY["refine_selection"]
        self.assertEqual(configs.coerce(f, "file"), "file")
        with self.assertRaises(ValueError):
            configs.coerce(f, "s4")


class PageTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="cfgp@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _headings(self, html):
        return re.findall(r'<div class="cfgsub">([^<]+)</div>', html)

    def test_the_default_shows_groups_on_off_and_readable_choices(self):
        html = self.client.get("/configurations").text
        self.assertEqual(self._headings(html), GROUPS)
        row = re.search(r"hac reads: also polish with the bacterial model</span>\s*"
                        r'<div class="mono"[^>]*>([^<]+)</div>', html)
        self.assertEqual(row.group(1).strip(), "On")
        self.assertIn("Whole-plasmid reads first, both strands", html)
        self.assertNotIn(">True<", html)

    def test_the_form_groups_its_settings_and_names_the_choices(self):
        cfg = configs.create_config(self.db, self.user.id, "c", {"refine_selection": "file"},
                                    None, None)
        html = self.client.get(f"/configurations/{cfg.id}").text
        self.assertEqual(self._headings(html), GROUPS)
        m = re.search(r'<select name="refine_selection">(.*?)</select>', html, re.S).group(1)
        self.assertIn('<option value="file" selected>First reads in the file</option>', m)
        self.assertIn('<option value="v3" >Whole-plasmid reads first, both strands</option>', m)


class SaveAsRenderedTest(PageTest):
    """Saving the form exactly as the page renders it works. The Report section drew every
    setting as an on/off switch, including the number "Base-support depth limit", so a browser
    sent "on" for it and every save failed: "expected a number, got 'on'"."""

    def _as_browser(self, html):
        form = html[html.index('<form method="post" action="/configurations"'):]
        form = form[:form.index("</form>")]
        data = {}
        for tag in re.findall(r"<input[^>]*>", form):
            name = re.search(r'name="([^"]+)"', tag)
            if not name:
                continue
            if 'type="checkbox"' in tag:
                if "checked" in tag:
                    data[name.group(1)] = "on"
            else:
                val = re.search(r'value="([^"]*)"', tag)
                data[name.group(1)] = val.group(1) if val else ""
        for sel in re.finditer(r'<select name="([^"]+)">(.*?)</select>', form, re.S):
            opt = re.search(r'<option value="([^"]*)"[^>]*selected', sel.group(2))
            data[sel.group(1)] = opt.group(1) if opt else ""
        return data

    def test_the_depth_limit_is_a_number_field(self):
        html = self.client.get("/configurations/new").text
        self.assertNotRegex(html, r'<input type="checkbox" name="support_max_depth"')
        self.assertRegex(html, r'<input name="support_max_depth"')

    def test_a_new_configuration_saves_as_rendered(self):
        data = self._as_browser(self.client.get("/configurations/new").text)
        data["name"] = "mine"
        r = self.client.post("/configurations", data=data)
        self.assertEqual(r.status_code, 302, r.text[:300])

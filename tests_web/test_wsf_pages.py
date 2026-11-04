"""The public pages must say what the service actually does.

  * /demo told visitors they needed an account (or had to install the engine) to run their
    own reads, while the same page offers a no-login upload;
  * the guide said "Everything runs in your browser" (processing is on the server), did not
    explain the verdict flags a report can show, and did not state the no-login limits;
  * there was no privacy statement.

Run (web env, repo root):  python -m unittest tests_web.test_wsf_pages -v
"""

from __future__ import annotations

import re
import unittest
from pathlib import Path
from unittest import mock

from tests_web.harness import PortalTest   # sets the temp-DB env BEFORE plasvalidate imports

from plasvalidate import app as webapp
from plasvalidate.config import settings

CANONICAL = "https://github.com/SACGF/plasvalidate"


class PublicPagesTest(PortalTest):
    def setUp(self):
        super().setUp()
        from fastapi.testclient import TestClient
        self.client = TestClient(webapp.app)

    def _get(self, path: str) -> str:
        r = self.client.get(path)
        self.assertEqual(r.status_code, 200, path)
        return r.text

    # -- /demo ------------------------------------------------------------------------
    def test_demo_does_not_say_an_account_is_needed_for_your_own_reads(self):
        text = self._get("/demo")
        self.assertNotIn("and use the bundled example run", text)
        self.assertNotIn("install the engine and run it locally", text)
        self.assertIn("computed in advance", text)
        self.assertIn("no account", text)

    def test_demo_points_the_command_line_at_the_docs_section(self):
        # the README became a landing page in 1.0.1; the command line moved to docs/
        self.assertIn(f"{CANONICAL}/blob/main/docs/running-locally.md#command-line",
                      self._get("/demo"))

    # -- /guide -----------------------------------------------------------------------
    def test_guide_does_not_claim_processing_happens_in_the_browser(self):
        text = self._get("/guide")
        self.assertNotIn("Everything runs in", text)
        self.assertNotIn("runs in your browser", text)
        self.assertIn("on the server", text)

    def test_guide_explains_every_verdict_flag(self):
        text = self._get("/guide")
        for flag in ("Mixed clone", "Structural variant", "Size conflict", "Not circularised",
                     "Reads reach target depth", "Consensus depth", "Consensus agreement",
                     "Tandem repeat", "near-identical copies", "Not a single plasmid",
                     "Un-polished draft"):
            self.assertIn(flag, text, flag)

    def test_guide_states_the_no_login_limits(self):
        text = self._get("/guide")
        self.assertIn("96 barcodes", text)
        self.assertIn("5 GB", text)
        self.assertIn("one run at a time", text)
        self.assertIn("11 to 13 GB", text)

    def test_guide_does_not_assume_flye_is_the_assembler(self):
        self.assertNotIn("when Flye cannot", self._get("/guide"))

    # -- /privacy ---------------------------------------------------------------------
    def test_privacy_page_states_the_configured_retention(self):
        text = self._get("/privacy")
        policy = webapp.templates.env.globals["retention_policy"]
        for key in ("input", "results", "anon_input", "anon_results"):
            self.assertIn(policy[key], text, key)
        self.assertIn("share link", text)
        self.assertIn("administrators", text)

    def test_the_annotation_cache_is_described_where_storage_is(self):
        # the cache keeps a sequence's annotation beyond the run; both pages say so, how long,
        # and that it is shared
        policy = webapp.templates.env.globals["retention_policy"]
        self.assertEqual(policy["annotate_cache"], f"{settings.annotate_cache_days:g} days")
        for path in ("/guide", "/privacy"):
            text = self._get(path)
            self.assertIn("annotation cache", text, path)
            self.assertIn(policy["annotate_cache"], text, path)
            self.assertIn("shared", text, path)

    def test_a_per_user_annotation_cache_is_described_as_such(self):
        policy = webapp.templates.env.globals["retention_policy"]
        with mock.patch.dict(policy, {"annotate_cache_per_user": True}):
            for path in ("/guide", "/privacy"):
                text = self._get(path)
                self.assertIn("Each account has its own cache", text, path)
                self.assertNotIn("shared by everyone", text, path)
        with mock.patch.dict(policy, {"annotate_cache_on": False}):
            for path in ("/guide", "/privacy"):
                self.assertNotIn("annotation cache", self._get(path), path)

    def test_privacy_page_says_the_map_contacts_no_other_site(self):
        # 1.3.1: the interactive plasmid map carries BokehJS inside it
        page = self._get("/privacy")
        self.assertNotIn("cdn.bokeh.org", page)
        self.assertIn("contacts no other site", page)

    def test_every_public_page_says_research_use_only(self):
        for path in ("/demo", "/guide", "/contact", "/privacy"):   # pages on base.html
            self.assertIn("For research use only", self._get(path), path)

    def test_the_report_says_research_use_only(self):
        from plasvalidate.report import generate_report as gr
        template = Path(gr.__file__).parent / "report_template.html"
        self.assertIn("For research use only", template.read_text(encoding="utf-8"))

    def test_every_public_page_links_the_privacy_statement(self):
        for path in ("/demo", "/guide", "/contact", "/privacy"):   # pages on base.html
            self.assertIn('href="/privacy"', self._get(path), path)

    # -- source links -----------------------------------------------------------------
    def test_source_links_point_at_the_canonical_repository(self):
        for path in ("/demo", "/guide", "/contact", "/privacy"):
            for url in re.findall(r"https?://github\.com/[^\"'\s<)]*", self._get(path)):
                self.assertTrue(url.startswith(CANONICAL), f"{path}: {url}")


if __name__ == "__main__":
    unittest.main()

"""The front page says what PlasValidate is and gets a visitor to their reads in one click.

`/` sent visitors straight to the demo page, which opened with the example report and never
said what the tool does or how well. It now shows a short landing page: what it does, the
headline benchmark numbers, and buttons for the no-login upload, the example and sign-in.
No login wall (NAR web servers must not require one); signed-in users still go to their
console.

Run:  python -m unittest tests_web.test_landing -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from fastapi.testclient import TestClient
from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, models
from plasvalidate import headline as H


class LandingTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_a_visitor_gets_the_landing_page_not_a_login_wall(self):
        r = self.client.get("/")
        self.assertEqual(r.status_code, 200)
        self.assertIn('class="lp-hero"', r.text)

    def test_it_links_straight_to_the_upload_the_example_and_sign_in(self):
        html = self.client.get("/").text
        for href in ('href="/demo#upload"', 'href="/demo/report"', 'href="/demo#sample"',
                     'href="/login"'):
            self.assertIn(href, html)

    def test_the_demo_page_has_the_anchors(self):
        html = self.client.get("/demo").text
        self.assertIn('id="upload"', html)
        self.assertIn('id="sample"', html)

    def test_it_states_the_headline_numbers(self):
        html = self.client.get("/").text
        self.assertIn("372", html)
        self.assertIn("384", html)
        self.assertIn("346", html)
        self.assertIn("5.3 h", html)
        self.assertNotIn("12 <small>misses", html)

    def test_every_comparison_says_how_it_was_measured(self):
        html = " ".join(self.client.get("/").text.split())      # ignore line breaks
        self.assertIn("from the reads alone", html)
        self.assertIn("given each clone's expected size", html)
        self.assertIn("345", html)                     # ONT's own published EPI2ME result
        self.assertIn("same 12 CPU threads", html)
        self.assertIn('href="/guide#benchmark"', html)
        self.assertIn("trademarks of Oxford Nanopore Technologies", html)
        self.assertNotIn("minute or two", html)        # not measured
        self.assertNotIn("13&times;", html)            # 336 / 26.7 = 12.6: "over 12x"

    def test_the_score_counts_every_sample_and_names_the_two_clones_whose_dna_differs(self):
        # all 384 are scored from 17 Dec 2026: barcodes 02 and 19 count as non-matches, not left out
        html = " ".join(self.client.get("/").text.split())
        self.assertIn("372<small> / 384</small>", html)
        self.assertIn("Of the 12 misses", html)
        self.assertNotIn("376", html)
        guide = " ".join(self.client.get("/guide").text.split())
        self.assertIn("barcodes 02 and 19", guide)
        self.assertIn("Scored on all 384", guide)
        self.assertIn("372 of 384 exact", guide)
        self.assertNotIn("376", guide)

    def test_the_guide_has_the_full_method(self):
        html = " ".join(self.client.get("/guide").text.split())
        self.assertIn('id="benchmark"', html)
        for fact in (str(H.WALL_MIN), str(H.CPU_HOURS), str(H.EPI2ME_CPU_HOURS), "346", "345", "353", "332",
                     "byte-identical"):
            self.assertIn(fact, html, fact)

    def test_it_keeps_the_licence_and_research_use_notice(self):
        html = self.client.get("/").text
        self.assertIn("creativecommons.org/licenses/by-nc/4.0", html)
        self.assertIn("For research use only", html)

    def test_its_images_are_served(self):
        for name in ("report-head.png", "report-support.png", "report-checks.png"):
            self.assertEqual(self.client.get(f"/static/landing/{name}").status_code, 200, name)

    def test_a_signed_in_user_still_goes_to_the_console(self):
        user = models.User(email="land@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.optional_user] = lambda: user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        r = self.client.get("/")
        self.assertEqual((r.status_code, r.headers["location"]), (302, "/dashboard"))

"""The console links back to an upload that was registered but never submitted.

A run is a draft from registration until it is submitted from its configure screen, and the
console listed only submitted runs, so a closed tab or a crash left the draft with no link to
it anywhere until the sweep removed it 12 hours later. The configure screen also said that
leaving discarded the upload, which only Discard does. Now the console shows "You have an
unsubmitted upload" with a link back to its configure screen and when it will be removed.

Run (web env, repo root):  python -m unittest tests_web.test_unsubmitted_banner -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, services

from tests_web.harness import PortalTest

PKG = Path(webapp.__file__).parent


class BannerTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.draft, _ = self.make_run(3)
        self.draft.name = "clone batch 7"
        self.owner = self.db.get(models.User, self.draft.owner_id)
        self.done, _ = self.make_run(1, job_status=models.JOB_DONE)
        self.done.owner_id, self.done.submitted = self.owner.id, True
        self.db.commit()
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)
        self.addCleanup(webapp.app.dependency_overrides.clear)

    def page(self, user):
        webapp.app.dependency_overrides[auth.current_user] = lambda: user
        return self.client.get("/dashboard").text

    def test_a_draft_is_linked_with_its_time_left(self):
        html = self.page(self.owner)
        self.assertIn("You have an unsubmitted upload:</b> clone batch 7 (3 samples)", html)
        self.assertIn(f'href="/runs/{self.draft.id}"', html)
        self.assertIn("removed in about 12 hours", html)
        self.draft.created_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(hours=11, minutes=30)
        self.db.commit()
        self.assertIn("removed within the hour", self.page(self.owner))

    def test_no_banner_once_submitted(self):
        self.draft.submitted = True
        self.db.commit()
        self.assertNotIn("unsubmitted upload", self.page(self.owner))

    def test_only_your_own_even_as_a_superuser(self):
        root = models.User(email="root2@t.test", password_hash="x", is_superuser=True)
        self.db.add(root)
        self.db.commit()
        self.assertNotIn("unsubmitted upload", self.page(root))

    def test_the_pages_say_what_leaving_does(self):
        hours = f"{services.DRAFT_KEEP_HOURS} hours"
        detail = (PKG / "templates" / "run_detail.html").read_text(encoding="utf-8")
        guide = (PKG / "templates" / "guide.html").read_text(encoding="utf-8")
        self.assertIn(f"waits for you on the console for {hours}", detail)
        self.assertIn(f"links back to it for {hours}", guide)
        self.assertNotIn("Leaving this page\n  discards", detail)


if __name__ == "__main__":
    import unittest
    unittest.main()

"""The privacy page and the guide say what the server does now (1.3.1, D1).

Their retention times come from the limits in force, not the code: saving a limit on the
Settings page changes the text. "Until I delete them" is named only where it is offered, the
deletion records and the cache clean-up are described, and a no-login run is said to go only
when its time is up (it can't be deleted from its link).

Run (web env, repo root):  python -m unittest tests_web.test_privacy_truthful -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import portal_settings

from tests_web.harness import PortalTest


class PrivacyTruthfulTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.c = TestClient(webapp.app)
        self.addCleanup(self.c.close)

    def pages(self):
        return {p: self.c.get(p).text for p in ("/privacy", "/guide")}

    def test_the_defaults(self):
        for path, text in self.pages().items():
            with self.subTest(path=path):
                self.assertIn("7, 30 or 90 days", text)
                self.assertNotIn("or until you delete", text)
                self.assertIn("365 days", text)
        privacy = self.pages()["/privacy"]
        self.assertIn("Deletion records", privacy)
        self.assertIn("no sequences, file names or internet addresses", privacy)
        self.assertIn("it is deleted when that time is up", privacy)
        self.assertIn("unless another run still uses the same sequence", privacy)
        self.assertNotIn("whether or not the run it came from still exists", privacy)
        self.assertIn("you will see who did", privacy)

    def test_saved_limits_change_the_words(self):
        for key, value in (("results_days", 60), ("choices", "14,60"), ("anon_results_days", 3),
                           ("keep_until_deleted", True), ("audit_days", 200),
                           ("input_hours", 72)):
            portal_settings.save(self.db, key, value, None)
        self.db.commit()
        privacy = self.pages()["/privacy"]
        self.assertIn("results for 60 days", privacy)
        self.assertIn("14 or 60 days", privacy)
        self.assertIn("or until you delete", privacy)
        self.assertIn("results for 3 days", privacy)
        self.assertIn("200 days", privacy)
        self.assertIn("kept for 3 days after a run finishes", privacy)    # 72 hours
        guide = self.pages()["/guide"]
        self.assertIn("Results are kept for 60 days", guide)
        self.assertIn("or until you delete them", guide)


if __name__ == "__main__":
    import unittest
    unittest.main()

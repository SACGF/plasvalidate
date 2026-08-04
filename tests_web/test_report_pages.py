"""Report-page UX after the anonymous sample run:

- a freshly QUEUED report renders the live-polling shell (200 HTML), not a 409 "report not
  ready" JSON blob (the bug where the redirect landed on raw JSON until a refresh);
- a missing report is a friendly HTML 404 for browsers, but still JSON for API/poll callers.
"""

from __future__ import annotations

import unittest

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, models


class ReportPageTest(PortalTest):
    def setUp(self):
        super().setUp()
        from fastapi.testclient import TestClient
        self.client = TestClient(webapp.app)

    def test_queued_report_shows_live_shell_not_409(self):
        run, (sample,) = self.make_run(1, job_status=models.JOB_QUEUED)
        run.submitted = True
        self.db.commit()
        r = self.client.get(f"/r/{sample.public_id}")
        self.assertEqual(r.status_code, 200)
        self.assertIn("text/html", r.headers.get("content-type", ""))

    def test_missing_report_is_friendly_html_404_for_browsers(self):
        r = self.client.get("/r/deadbeefdeadbeefdeadbeef01",
                            headers={"accept": "text/html"})
        self.assertEqual(r.status_code, 404)
        self.assertIn("text/html", r.headers.get("content-type", ""))
        self.assertIn("Back to home", r.text)          # anonymous -> home link, not raw JSON

    def test_missing_report_is_json_for_api_callers(self):
        r = self.client.get("/r/deadbeefdeadbeefdeadbeef01",
                            headers={"accept": "application/json"})
        self.assertEqual(r.status_code, 404)
        self.assertIn("application/json", r.headers.get("content-type", ""))


if __name__ == "__main__":
    unittest.main()

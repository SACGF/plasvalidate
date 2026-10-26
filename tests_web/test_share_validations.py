"""The owner can share a run's validation reports through its share links.

A signed-in run's share links (the run page's and each report's) never reached its validation
reports, so a core facility couldn't pass them to the scientist who ordered the clones. Now
the owner can turn on "Share validation reports with this run's links" on the run page (off
by default): the share links then open the samples' validation reports and their downloads,
read-only. Making a report or a new comparison stays the owner's (or a no-login run's).

Run (web env, repo root):  python -m unittest tests_web.test_share_validations -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import json

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, references
from plasvalidate.config import settings

from tests_web.harness import PortalTest


class ShareTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, (self.s,) = self.make_run(1, job_status=models.JOB_DONE)
        rs = references.create_set(self.db, self.run_.owner_id, "designs", None, ">pA\nACGT\n")
        self.run_.ref_set_id, self.run_.submitted = rs.id, True
        self.v = models.RefValidation(sample_id=self.s.id, set_id=rs.id,
                                      reference_id=rs.references[0].id, status=models.JOB_DONE,
                                      verdict="PASS",
                                      details=json.dumps({"downloads": ["differences.csv"]}))
        self.db.add(self.v)
        self.db.commit()
        d = settings.user_refval_dir(self.run_.owner_id)
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{self.v.id}.html").write_text("<html><head></head><body>the validation</body></html>")
        (d / f"{self.v.id}.differences.csv").write_text("plasmid_pos\n")
        self.v.report_path = str(d / f"{self.v.id}.html")
        self.db.commit()
        self.owner = self.db.get(models.User, self.run_.owner_id)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.base = f"/r/{self.s.public_id}/reference-validation/{self.v.id}"

    def as_owner(self):
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner

    def turn(self, on: bool):
        self.as_owner()
        r = self.client.post(f"/runs/{self.run_.id}/share-validations",
                             data={"on": "1"} if on else {})
        self.assertEqual(r.status_code, 303)
        webapp.app.dependency_overrides.clear()
        self.db.expire_all()

    def test_off_by_default(self):
        self.assertFalse(self.run_.share_validations)
        self.assertEqual(self.client.get(self.base).status_code, 404)
        self.assertIsNone(webapp._validation_info(self.s, self.s.public_id))
        (row,) = webapp._run_share_rows(self.run_)
        self.assertIsNone(row["validation_url"])

    def test_turned_on_the_links_open_them_read_only(self):
        self.turn(True)
        r = self.client.get(self.base)
        self.assertEqual(r.status_code, 200)
        self.assertIn("the validation", r.text)
        self.assertEqual(self.client.get(self.base + "/download/differences.csv").status_code, 200)
        self.assertEqual(self.client.get(self.base + "/report-data").json()["verdict"], "PASS")
        self.assertEqual(webapp._validation_info(self.s, self.s.public_id),
                         {"state": "done", "url": self.base})
        (row,) = webapp._run_share_rows(self.db.get(models.Run, self.run_.id))
        self.assertEqual(row["validation_url"], self.base)
        # and off again
        self.turn(False)
        self.assertEqual(self.client.get(self.base).status_code, 404)

    def test_never_an_offer_to_make_one(self):
        self.turn(True)
        self.db.delete(self.db.get(models.RefValidation, self.v.id))
        self.db.commit()
        self.assertIsNone(webapp._validation_info(self.s, self.s.public_id))
        self.assertEqual(self.client.post(f"/demo/validate/{self.s.public_id}").status_code, 404)
        self.assertEqual(self.client.get(f"/r/{self.s.public_id}/validate").status_code, 404)

    def test_only_the_owner_turns_it_on(self):
        stranger = models.User(email="stranger3@t.test", password_hash="x")
        self.db.add(stranger)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: stranger
        r = self.client.post(f"/runs/{self.run_.id}/share-validations", data={"on": "1"})
        self.assertEqual(r.status_code, 404)
        self.db.expire_all()
        self.assertFalse(self.db.get(models.Run, self.run_.id).share_validations)

    def test_the_run_page_offers_the_switch(self):
        self.as_owner()
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn(f'action="/runs/{self.run_.id}/share-validations"', page)
        self.assertIn("Share validation reports with this run's links", page)


if __name__ == "__main__":
    import unittest
    unittest.main()

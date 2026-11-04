"""A report checked against no reference says so, and shows a comparison made afterwards.

Without a reference the report showed a green PASS and nothing about what it meant, though
the guide warns that a PASS says the reads support the sequence, not that it is the design.
And comparing a finished sample with a design afterwards left its report saying no reference
was supplied, with no link to the comparison. Now the report says "Not checked against a
reference" with what a PASS means and a "Validate against a design" link, or draws the newest
comparison made since (its reference, identity, differences and verdict, linked).

Run (web env, repo root):  python -m unittest tests_web.test_no_reference_report -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
import json
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, references
from plasvalidate.config import settings
from plasvalidate.report import generate_report

from tests_web.harness import PortalTest

PKG = Path(webapp.__file__).parent


class _Run(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, (self.s,) = self.make_run(1, job_status=models.JOB_DONE)
        self.s.job.started_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(hours=1)
        self.db.commit()

    def comparison(self, *, before=False, diffs=2):
        rs = references.create_set(self.db, self.run_.owner_id, f"d{diffs}{before}", None,
                                   ">pA\nACGT\n")
        v = models.RefValidation(
            sample_id=self.s.id, set_id=rs.id, reference_id=rs.references[0].id,
            status=models.JOB_DONE, verdict="FAIL", identity=99.95,
            details=json.dumps({"differences": [{}] * diffs}),
            created_at=dt.datetime.now(dt.timezone.utc) - dt.timedelta(hours=2 if before else 0))
        self.db.add(v)
        self.db.commit()
        return v


class InfoTest(_Run):
    def test_a_compare_link_until_one_is_made(self):
        self.assertEqual(webapp._validation_info(self.s, None),
                         {"state": "compare", "url": f"/samples/{self.s.id}/validate"})
        self.comparison(before=True)                    # it compared the assembly replaced
        self.assertEqual(webapp._validation_info(self.s, None)["state"], "compare")

    def test_the_newest_comparison_since(self):
        v = self.comparison()
        info = webapp._validation_info(self.s, None)
        self.assertEqual({k: info[k] for k in ("state", "name", "identity", "n_differences",
                                                "verdict")},
                         {"state": "later", "name": "pA", "identity": 99.95, "n_differences": 2,
                          "verdict": "FAIL"})
        self.assertEqual(info["url"], f"/samples/{self.s.id}/reference-validation/{v.id}/report")

    def test_share_links(self):
        self.assertIsNone(webapp._validation_info(self.s, self.s.public_id))   # signed-in run
        su = webapp._sample_user(self.db)
        self.run_.owner_id = su.id
        self.db.commit()
        self.db.expire_all()
        self.assertEqual(webapp._validation_info(self.s, self.s.public_id)["url"],
                         f"/r/{self.s.public_id}/validate")

    def test_not_while_running(self):
        self.s.job.status = models.JOB_RUNNING
        self.assertIsNone(webapp._validation_info(self.s, None))


class ServedTest(_Run):
    def test_the_report_and_its_saved_copy_carry_it(self):
        ddir = settings.user_deliverables_dir(self.run_.owner_id) / f"run{self.run_.id}" / "barcode01"
        ddir.mkdir(parents=True, exist_ok=True)
        (ddir / "report.html").write_text("<html><head></head><body>report</body></html>")
        self.s.job.deliverables_path = str(ddir)
        self.db.commit()
        self.comparison()
        owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        c = TestClient(webapp.app)
        self.addCleanup(c.close)
        page = c.get(f"/samples/{self.s.id}/report").text
        self.assertIn('window.PV_VALIDATION={"state": "later"', page)
        self.assertIn('"state": "later"', webapp._static_report_html(self.s))

    def test_the_report_draws_both(self):
        js = (PKG / "report" / "src" / "report.js").read_text(encoding="utf-8")
        self.assertIn("if(!R)return done?noRefSummary():'';", js)
        self.assertIn("No reference given", js)
        self.assertIn("A PASS means the reads support this sequence, not that it is your design.", js)
        self.assertIn("add designs when you set up a run", js)
        self.assertIn("compared afterwards", js)
        self.assertIn("html+=refSummary(D.reference,vd.ready);", js)

    def test_the_methods_dont_go_stale(self):
        src = Path(generate_report.__file__).read_text(encoding="utf-8")
        self.assertIn("No reference sequence was supplied with the run", src)


if __name__ == "__main__":
    import unittest
    unittest.main()

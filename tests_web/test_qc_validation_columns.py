"""QC and Validation as two columns on the run page (1.3.5): the QC verdict with a ring of its
five steps, and the comparison with the design on its own, in the page, the console poll, the
share page, the results CSV, the API and the run-finished email.

Run (web env, repo root):  python -m unittest tests_web.test_qc_validation_columns -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import csv
import html
import io
import json

from plasvalidate import app as webapp
from plasvalidate import mail, models
from validation_engine import qc

from tests_web.test_mail import _FakeSMTP, _Mail
from tests_web.test_run_reference_summary import _Run


class ColumnsTest(_Run):
    def setUp(self):
        super().setUp()
        s1, s2, _s3, _s4 = self.samples
        s1.job.qc_steps = json.dumps(qc.qc_steps(
            [], ["homopolymer length uncertain at 2,115 (9 A); nanopore reads often miscount "
                 "runs this long"]))
        s1.job.verdict = "WARN"
        self.run_.submitted = True
        self.db.commit()

    def test_the_ring_beside_the_qc_verdict(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn('<button type="button" class="qcring" data-pop-key="qc-1" data-pop="', page)
        self.assertIn('aria-label="QC by step: Reads PASS, Assembly PASS, Consensus WARN', page)
        self.assertEqual(page.count('class="qcring"'), 1)     # only the sample that has steps
        self.assertIn('#B7791F', page)                         # the amber arc

    def test_the_ring_opens_each_step_and_why(self):
        ring = webapp._qc_ring(self.samples[0].job)
        pop = json.loads(html.unescape(ring.split('data-pop="')[1].split('"')[0]))
        self.assertEqual(pop["k"], "qc")
        self.assertEqual(pop["verdict"], "WARN")
        cons = next(st for st in pop["steps"] if st["label"] == "Consensus")
        self.assertIn("homopolymer length uncertain at 2,115", cons["reasons"][0])
        self.assertTrue(pop["url"].startswith(("/r/", "/samples/")))

    def test_the_validation_pill_opens_the_differences(self):
        s2 = self.samples[1]
        rr = json.loads(s2.job.reference_result)
        rr["diff_table"] = [{"pos": 2115, "change": "C→T", "where": "GFP: missense Ala72Val",
                             "reads": "98% of 184 reads", "doubt": ""}]
        s2.job.reference_result = json.dumps(rr)
        self.db.commit()
        pop = json.loads(webapp._val_pop(s2))
        self.assertEqual(pop["v"]["state"], "DIFFERS")
        self.assertEqual(pop["table"][0]["where"], "GFP: missense Ala72Val")
        self.assertEqual(pop["diffs"], [])
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn('<button type="button" class="pl vpill info"', page)
        self.assertIn("GFP: missense Ala72Val", page)
        self.assertIn("/static/pvpop.js", page)

    def test_the_ring_has_no_unescaped_text(self):
        s1 = self.samples[0]
        s1.job.qc_steps = json.dumps(qc.qc_steps([], ['<b>"x"</b> something new']))
        self.db.commit()
        html = webapp._qc_ring(s1.job)
        self.assertNotIn("<b>", html)
        self.assertIn("&lt;b&gt;", html)

    def test_the_poll_carries_both(self):
        rows = {r["barcode"]: r for r in self.client.get("/api/jobs").json()["rows"]}
        self.assertEqual(rows["barcode01"]["validation"]["state"], "MATCH")
        self.assertEqual(rows["barcode01"]["validation"]["cls"], "pass")
        self.assertEqual(rows["barcode02"]["validation"]["cls"], "info")
        self.assertEqual(rows["barcode03"]["validation"]["state"], "NO_MATCH")
        self.assertEqual([s["state"] for s in rows["barcode01"]["qc_steps"]],
                         ["pass", "pass", "warn", "pass", "pass"])
        self.assertIsNone(rows["barcode02"]["qc_steps"])     # finished before 1.3.5
        self.assertIsNone(rows["barcode04"]["validation"])   # still running

    def test_the_results_csv(self):
        rows = list(csv.reader(io.StringIO(webapp._run_results_csv(self.run_))))
        head = rows[0]
        by_bc = {r[0]: dict(zip(head, r)) for r in rows[1:]}
        self.assertEqual(by_bc["barcode01"]["qc_verdict"], "WARN")
        self.assertEqual(by_bc["barcode01"]["validation"], "MATCH")
        self.assertEqual(by_bc["barcode02"]["validation"], "DIFFERS")
        self.assertEqual(by_bc["barcode02"]["validation_reason"],
                         "DIFFERS: 1 difference from pB")
        self.assertEqual(by_bc["barcode04"]["validation"], "")

    def test_a_finished_sample_without_a_check_is_not_compared(self):
        s3 = self.samples[2]
        s3.job.reference_result = None
        self.db.commit()
        page = self.client.get(f"/runs/{self.run_.id}").text
        cell = page.split('id="ref-3"')[1].split("</td>")[0]
        self.assertIn("not compared", cell)
        self.assertNotIn("to come", cell)
        js = (webapp.Path(webapp.__file__).parent / "static" / "console.js").read_text()
        self.assertIn("function waitRef(r)", js)
        self.assertIn("else if (rf.querySelector('.vpill')) _setCell(rf, waitRef(r));", js)

    def test_blank_wells_are_left_out_of_the_tally(self):
        from plasvalidate import services
        before = sum(services.reference_tally(self.run_).values())
        self.samples[2].role = models.ROLE_NEGATIVE
        self.db.commit()
        self.assertEqual(sum(services.reference_tally(self.run_).values()), before - 1)

    def test_the_api_validation_has_no_css_class(self):
        from plasvalidate import api_v1
        v = api_v1._api_validation(self.samples[1].job)
        self.assertEqual(v["state"], "DIFFERS")
        self.assertNotIn("cls", v)
        self.assertIsNone(api_v1._api_validation(None))

    def test_validate_against_a_design_lists_the_validation(self):
        s2 = self.samples[1]
        check = {"verdict": "FAIL", "status": "ok", "identity": 99.97, "ref_len": 3000,
                 "plasmid_len": 3000, "ref_covered": 1.0, "plasmid_covered": 1.0,
                 "differences": [{"kind": "SNP", "plasmid_pos": 10, "design": "A",
                                  "plasmid": "C", "plasmid_share": 0.99, "depth": 100,
                                  "likely_artifact": False}],
                 "failures": [], "warnings": []}
        v = models.RefValidation(sample_id=s2.id, status=models.JOB_DONE, verdict="FAIL",
                                 reference_name="pB", details=json.dumps(check))
        self.db.add(v)
        self.db.commit()
        page = self.client.get(f"/samples/{s2.id}/reference-validation").text
        self.assertIn('<span class="pl info"', page)
        self.assertIn(">DIFFERS</span>", page)
        self.assertNotIn(">FAIL</span>", page)
        # named for another design of the set: NO MATCH
        v.details = json.dumps(dict(check, differences=[], intended="pA"))
        self.db.commit()
        self.assertEqual(webapp._refval_validation(v)["state"], "NO_MATCH")

    def test_each_trigger_has_a_stable_key(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn('class="qcring" data-pop-key="qc-1"', page)
        self.assertIn('data-pop-key="val-2"', page)
        pop = (webapp.Path(webapp.__file__).parent / "static" / "pvpop.js").read_text()
        for needle in ("data-pop-key", "pointerType !== 'mouse'", "pointerdown", "quiet = true",
                       "most serious of"):
            self.assertIn(needle, pop)

    def test_the_sort_ranks_and_scripts(self):
        js = (webapp.Path(webapp.__file__).parent / "static" / "console.js").read_text()
        self.assertIn("type === 'validation'", js)
        self.assertIn("function qcRing(r)", js)
        # unchecked rows last, whichever way the column sorts
        self.assertIn("return vp ? +vp.getAttribute('data-rank') : null;", js)
        self.assertIn("window.pvPop.val(", js)
        pop = (webapp.Path(webapp.__file__).parent / "static" / "pvpop.js").read_text()
        self.assertIn("window.pvPop", pop)
        share = self.client.get(f"/r/run/{self.run_.share_id}")
        self.assertEqual(share.status_code, 200)
        self.assertIn("/static/pvpop.js", share.text)
        self.assertIn("window.pvPop.qc(", share.text)
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn('data-sort="validation"', page)


class EmailTest(_Mail):
    def test_qc_then_validation(self):
        run, (a, b) = self.finished_run(verdicts=("PASS", "PASS"))
        a.job.reference_result = json.dumps({
            "name": "pA", "status": "ok", "aligned": True, "identity": 99.9,
            "n_differences": 1, "real_differences": 1, "possible_read_errors": 0,
            "unresolved_runs": 0, "ref_len": 5000, "plasmid_len": 5000})
        self.db.commit()
        self.assertTrue(mail.run_finished(self.db, run.id))
        body = _FakeSMTP.sent[0].get_content()
        self.assertIn("QC 2 PASS; validation 1 DIFFERS.", body)


if __name__ == "__main__":
    import unittest
    unittest.main()

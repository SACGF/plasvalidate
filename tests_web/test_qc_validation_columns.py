"""QC and Validation as two columns on the run page (1.3.5): the QC verdict with a ring of its
five steps, and the comparison with the design on its own, in the page, the console poll, the
share page, the results CSV, the API and the run-finished email.

Run (web env, repo root):  python -m unittest tests_web.test_qc_validation_columns -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import csv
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
        self.assertIn('<span class="qcring" title="Reads: PASS', page)
        self.assertIn("Consensus: WARN (homopolymer length uncertain at 2,115", page)
        self.assertEqual(page.count('class="qcring"'), 1)     # only the sample that has steps
        self.assertIn('#B7791F', page)                         # the amber arc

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

    def test_the_sort_ranks_and_scripts(self):
        js = (webapp.Path(webapp.__file__).parent / "static" / "console.js").read_text()
        self.assertIn("type === 'validation'", js)
        self.assertIn("function qcRing(steps)", js)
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

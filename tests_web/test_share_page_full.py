"""The run's share page shows what the owner's run page shows, read-only, and says why.

The share page gave each sample a bare status: WARN with no reason, Queued with no place, Error
with nothing else, no configuration, sizes or time, and no way to download the files except
report by report. Now it shows the owner's table (configuration, expected and recovered size,
reference, status with its reason or its place in the queue, time, and each sample's report,
FASTA, GenBank, export and link), the run's counts, and Export all. An error is said in plain
words with advice, the raw text under Details, on the share page and the owner's console.
Nothing on it changes the run.

Run (web env, repo root):  python -m unittest tests_web.test_share_page_full -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import io
import json
import zipfile
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import jobs, models, references
from plasvalidate.config import settings

from tests_web.harness import PortalTest

PKG = Path(webapp.__file__).parent


class ExplainTest(PortalTest):
    def test_known_errors_in_plain_words(self):
        e = jobs.explain_error
        self.assertEqual(e("JobTimeoutException: Task exceeded maximum timeout value (14400 seconds)")
                         ["headline"], "It ran longer than the 4-hour limit for one sample")
        self.assertIn("restart", e("worker lost communication - job vanished from the queue "
                                   "(auto-reaped)")["headline"])
        self.assertIn("damaged", e("FastqFormatError: Malformed FASTQ header in <path>")["headline"])
        self.assertIn("storage", e("OSError: [Errno 28] No space left on device")["headline"])
        self.assertIn("stopped making progress",
                      e("stalled - no pipeline activity for 41 min (auto-reaped)")["headline"])
        self.assertEqual(e("RuntimeError: something new")["headline"],
                         "The pipeline stopped with an error")
        self.assertIsNone(e(None))


class SharePageTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, (self.done, self.err, self.q) = self.make_run(3, job_status=models.JOB_DONE)
        self.done.job.verdict, self.done.job.verdict_reason = "WARN", "low depth 40x (min 60x)"
        self.done.job.length, self.done.approx_size = 5000, 4900
        self.err.job.status = models.JOB_ERROR
        self.err.job.error = "FastqFormatError: Malformed FASTQ header in /var/lib/plasvalidate/x"
        self.q.job.status, self.q.job.rq_id = models.JOB_QUEUED, "rq-9"
        self.run_.submitted = True
        self.db.commit()
        self._patch(jobs, "queue_positions", lambda: {"rq-9": 3})
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def rows(self):
        return {r["barcode"]: r for r in webapp._run_share_rows(self.run_)}

    def test_the_rows_carry_what_the_owners_table_shows(self):
        r = self.rows()
        d, e, q = r["barcode01"], r["barcode02"], r["barcode03"]
        self.assertEqual((d["config"], d["approx_size"], d["reason"]),
                         ("Default", 4900, "low depth 40x (min 60x)"))
        self.assertEqual(d["fasta_url"], f"/r/{self.done.public_id}/download/fasta")
        self.assertEqual(d["export_url"], f"/r/{self.done.public_id}/export")
        self.assertEqual(q["queue_pos"], 3)
        self.assertEqual(e["error_help"]["headline"], "A read file is damaged or isn't a FASTQ")
        self.assertNotIn("/var/lib", e["error"])                       # paths hidden
        self.assertIsNone(q["fasta_url"])

    def test_the_page_draws_them_and_changes_nothing(self):
        page = self.client.get(f"/r/run/{self.run_.share_id}").text
        for head in ("<th>Config</th>", "Approx size", "<th>Time</th>", "<th>Deliverables</th>"):
            self.assertIn(head, page)
        self.assertIn(f'href="/r/run/{self.run_.share_id}/export"', page)
        self.assertNotIn("/requeue", page)
        self.assertNotIn("/delete", page)
        html = (PKG / "templates" / "run_share.html").read_text(encoding="utf-8")
        self.assertIn("function why(r)", html)
        self.assertIn("function paintSummary(rows)", html)
        # the recovered size has its own cell (it used to overwrite the expected size)
        self.assertIn("var ln = tr.querySelector('.rs');", html)

    def test_export_all_through_the_share_link(self):
        rs = references.create_set(self.db, self.run_.owner_id, "s", None, ">pA\nACGT\n")
        v = models.RefValidation(sample_id=self.done.id, set_id=rs.id,
                                 reference_id=rs.references[0].id, status=models.JOB_DONE,
                                 details=json.dumps({"downloads": []}))
        self.db.add(v)
        client = models.Client(name="Acme Pty")
        self.db.add(client)
        self.db.flush()
        self.done.client_id = client.id
        self.db.commit()
        d = settings.user_refval_dir(self.run_.owner_id)
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{v.id}.html").write_text("<html>v</html>")
        v.report_path = str(d / f"{v.id}.html")
        self.db.commit()
        url = f"/r/run/{self.run_.share_id}/export"
        z = zipfile.ZipFile(io.BytesIO(self.client.get(url).content))
        self.assertNotIn("Acme Pty", z.read("results.csv").decode())     # client blank
        self.assertFalse(any("/validation" in n for n in z.namelist()))  # not shared
        self.run_.share_validations = True
        self.db.commit()
        z = zipfile.ZipFile(io.BytesIO(self.client.get(url).content))
        self.assertTrue(any(n.endswith("validation/report.html") for n in z.namelist()))
        # a report's own export through its link follows the same switch
        self.run_.share_validations = False
        self.db.commit()
        z = zipfile.ZipFile(io.BytesIO(self.client.get(f"/r/{self.done.public_id}/export").content))
        self.assertFalse(any("/validation" in n for n in z.namelist()))

    def test_the_owners_console_explains_errors_too(self):
        js = (PKG / "static" / "console.js").read_text(encoding="utf-8")
        self.assertIn("h.headline + '.\\n' + h.advice + '\\n\\nDetails:\\n'", js)
        row = webapp._job_row(self.err)
        self.assertEqual(row["error_help"]["headline"], "A read file is damaged or isn't a FASTQ")


if __name__ == "__main__":
    import unittest
    unittest.main()

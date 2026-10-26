"""Every run has a results CSV, and its exports carry the validation reports.

The only run-level CSV with results was the reference summary, offered only with references
and without the verdict's reason or the mixture flags. And a sample's validation report, with
its differences CSV, VCF and marked GenBank, was never in an export: the zips held only the
deliverables folder.

Run (web env, repo root):  python -m unittest tests_web.test_run_results -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import csv
import io
import json
import zipfile

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, references
from plasvalidate.config import settings

from tests_web.harness import PortalTest


class _Run(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, self.samples = self.make_run(3, job_status=models.JOB_DONE)
        s1, s2, s3 = self.samples
        s1.job.verdict, s1.job.length, s1.job.length_range = "PASS", 5000, "4999-5001"
        s2.job.verdict, s2.job.verdict_reason = "FAIL", "a second plasmid"
        s2.alias = "=cmd()"
        s3.job.status, s3.job.error = models.JOB_ERROR, "RuntimeError: /var/lib/x broke"
        self.db.commit()
        self.owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)


class ResultsCsvTest(_Run):
    def rows(self, url):
        r = self.client.get(url)
        self.assertEqual(r.status_code, 200)
        self.assertIn("text/csv", r.headers["content-type"])
        rows = list(csv.reader(io.StringIO(r.text)))
        self.assertEqual(rows[0], webapp.RESULTS_COLUMNS)
        return {row[0]: dict(zip(rows[0], row)) for row in rows[1:]}

    def test_every_sample_with_its_verdict_and_why(self):
        rows = self.rows(f"/runs/{self.run_.id}/results.csv")
        self.assertEqual((rows["barcode01"]["qc_verdict"], rows["barcode01"]["plasmid_bp"],
                          rows["barcode01"]["plasmid_bp_range"]), ("PASS", "5000", "4999-5001"))
        self.assertEqual(rows["barcode02"]["reason"], "a second plasmid")
        self.assertEqual(rows["barcode02"]["alias"], "'=cmd()")            # never a formula
        self.assertEqual(rows["barcode03"]["status"], "error")
        self.assertNotIn("/var/lib", rows["barcode03"]["error"])           # paths hidden

    def test_through_the_share_link_without_the_client(self):
        client = models.Client(name="Acme Pty")
        self.db.add(client)
        self.db.flush()
        self.samples[0].client_id = client.id
        self.db.commit()
        self.assertEqual(self.rows(f"/runs/{self.run_.id}/results.csv")["barcode01"]["client"],
                         "Acme Pty")
        rows = self.rows(f"/r/run/{self.run_.share_id}/results.csv")
        self.assertEqual(rows["barcode01"]["client"], "")

    def test_the_run_page_offers_it(self):
        self.run_.submitted = True
        self.db.commit()
        self.assertIn(f'href="/runs/{self.run_.id}/results.csv"',
                      self.client.get(f"/runs/{self.run_.id}").text)


class ExportTest(_Run):
    def setUp(self):
        super().setUp()
        rs = references.create_set(self.db, self.run_.owner_id, "set", None, ">pA\nACGT\n")
        self.v = models.RefValidation(
            sample_id=self.samples[0].id, set_id=rs.id, reference_id=rs.references[0].id,
            status=models.JOB_DONE, verdict="PASS",
            details=json.dumps({"downloads": ["differences.csv", "variants.vcf"]}))
        self.db.add(self.v)
        self.db.commit()
        d = settings.user_refval_dir(self.run_.owner_id)
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{self.v.id}.html").write_text("<html>the validation</html>")
        self.v.report_path = str(d / f"{self.v.id}.html")
        (d / f"{self.v.id}.differences.csv").write_text("plasmid_pos\n")
        (d / f"{self.v.id}.vcf").write_text("##fileformat=VCFv4.2\n")
        (d / f"{self.v.id}.gbk").write_text("LOCUS")                      # not listed: left out
        self.db.commit()

    def names(self, url):
        r = self.client.get(url)
        self.assertEqual(r.status_code, 200)
        return zipfile.ZipFile(io.BytesIO(r.content))

    def test_a_sample_export_carries_its_validation(self):
        z = self.names(f"/samples/{self.samples[0].id}/export")
        names = set(z.namelist())
        self.assertTrue({"s1/validation/report.html", "s1/validation/differences.csv",
                         "s1/validation/variants.vcf"} <= names, names)
        self.assertNotIn("s1/validation/differences.gbk", names)
        self.assertEqual(z.read("s1/validation/report.html"), b"<html>the validation</html>")

    def test_a_run_export_has_results_and_an_index(self):
        z = self.names(f"/runs/{self.run_.id}/export")
        names = set(z.namelist())
        self.assertIn("results.csv", names)
        self.assertIn("barcode01_s1/validation/report.html", names)
        index = z.read("index.html").decode()
        self.assertIn('href="barcode01_s1/report.html"', index)
        self.assertIn("a second plasmid", index)


if __name__ == "__main__":
    import unittest
    unittest.main()

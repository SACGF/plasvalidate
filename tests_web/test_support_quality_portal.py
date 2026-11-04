"""1.3.1 (F4): <alias>.final.fastq, the delivered bases with their read-support quality.

Export writes it beside the FASTA when the support track is of the delivered bases, so the
portal's deliverables hold it: it downloads as ``fastq`` from the owner and the share routes,
it is in the sample and run zips, and the report's data carry the mean as
``read_support_quality``.

Run (web env, repo root):  python -m unittest tests_web.test_support_quality_portal -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import io
import shutil
import tempfile
import zipfile
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, jobs, models, reporting

from tests_web.harness import PortalTest

SEQ = "ACGTTGCA" * 100


def _subtree(root: Path, barcode: str) -> Path:
    """A finished barcode's subtree: the sequence and its support track (every base at 100
    reads, 99 agreeing)."""
    sub = root / barcode
    (sub / "09_polish").mkdir(parents=True)
    (sub / "09_polish" / f"{barcode}.fasta").write_text(f">c\n{SEQ}\n")
    sup = sub / "13_support"
    sup.mkdir()
    rows = []
    for i, b in enumerate(SEQ):
        counts = {x: (99 if x == b else 0) for x in "ACGT"}
        rows.append(f"{i}\t{b}\t100\t" + "\t".join(str(counts[x]) for x in "ACGT") + "\t0\t0")
    (sup / f"{barcode}.base_support.tsv").write_text(
        "pos\tbase\tdepth\tA\tC\tG\tT\tmd\tins\n" + "\n".join(rows) + "\n")
    (sup / "support_summary.tsv").write_text(
        "barcode\tlength\treads_total\treads_used\tmean_depth\tstatus\n"
        f"{barcode}\t{len(SEQ)}\t200\t150\t100.0\tok\n")
    return sub


class SupportFastqTest(PortalTest):
    def setUp(self):
        super().setUp()
        self._share_max = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(setattr, auth, "SHARE_MAX_LOOKUPS", self._share_max)
        self.run_, (self.s1,) = self.make_run(1, job_status=models.JOB_DONE)
        self.run_.submitted = True
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.sub = _subtree(self.tmp, self.s1.barcode)
        self.s1.job.deliverables_path = str(jobs._flush_deliverables(self.sub, self.s1, None))
        self.db.commit()
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_it_downloads_from_the_owner_and_the_share_routes(self):
        r = self.client.get(f"/r/{self.s1.public_id}/download/fastq")
        self.assertEqual(r.status_code, 200)
        lines = r.text.splitlines()
        self.assertEqual(lines[:3], ["@s1 quality=read-support", SEQ, "+"])
        self.assertEqual(lines[3], chr(33 + 17) * len(SEQ))        # (1+1)/102 -> Q17
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.run_.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.assertEqual(self.client.get(f"/samples/{self.s1.id}/download/fastq").status_code,
                         200)

    def test_it_is_in_the_sample_and_the_run_zip(self):
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.run_.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        z = zipfile.ZipFile(io.BytesIO(self.client.get(f"/samples/{self.s1.id}/export").content))
        self.assertIn("s1/s1.final.fastq", z.namelist())
        z = zipfile.ZipFile(io.BytesIO(self.client.get(f"/runs/{self.run_.id}/export").content))
        self.assertIn("barcode01_s1/s1.final.fastq", z.namelist())

    def test_the_report_data_carry_the_mean(self):
        data = reporting.extract(self.sub, self.s1.barcode, None)
        self.assertEqual(data["read_support_quality"], 17.0)
        reporting.add_download_urls(data, self.s1.id)
        urls = [f.get("url") for f in data["deliverables"].get("files", [])
                if f["ext"] == "FASTQ"] if data["deliverables"].get("ready") else []
        # the deliverables list waits for the whole pipeline; the key maps once it is listed
        self.assertTrue(urls == [] or urls == [f"/samples/{self.s1.id}/download/fastq"], urls)
        self.assertEqual(reporting._ARTIFACT_KEY["FASTQ"], "fastq")

    def test_the_demo_serves_it(self):
        r = self.client.get("/demo/download/fastq")
        self.assertEqual(r.status_code, 200)
        self.assertTrue(r.text.startswith("@barcode01 quality=read-support\n"))


if __name__ == "__main__":
    import unittest
    unittest.main()

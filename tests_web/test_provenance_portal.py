"""1.3.1 (P1a): every sample's results carry <alias>.provenance.json.

The pipeline writes provenance.json (schema_version 1: versions and every setting less the
private ones) at the start of each barcode. The deliverables copy it under the sample's alias,
so it downloads as ``provenance`` from the owner and the share routes, travels in the sample
and run zips, and an errored sample has it too. Through a share link it must name no server
path and no account.

Run (web env, repo root):  python -m unittest tests_web.test_provenance_portal -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import io
import json
import shutil
import tempfile
import zipfile
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, configs, jobs, models, reporting
from plasvalidate.config import settings
from validation_engine import pipeline

from tests_web.harness import PortalTest


def _subtree(root: Path, barcode: str, config) -> Path:
    """A finished barcode's scratch subtree: a sequence and the provenance the pipeline
    writes."""
    sub = root / barcode
    (sub / "09_polish").mkdir(parents=True)
    (sub / "09_polish" / f"{barcode}.fasta").write_text(">c\n" + "ACGT" * 300 + "\n")
    pipeline._write_provenance(sub, False, 12.0, config, barcode)
    return sub


class ProvenanceDeliverableTest(PortalTest):
    def setUp(self):
        super().setUp()
        self._share_max = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(setattr, auth, "SHARE_MAX_LOOKUPS", self._share_max)
        self.run_, (self.s1, self.s2) = self.make_run(2, job_status=models.JOB_DONE)
        self.run_.submitted = True
        self.db.commit()
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        # the portal's own config, with its server-side annotation cache for this owner
        config = configs.merge_pipeline_config(None, threads=2)
        jobs._set_annotate_cache(config, self.run_.owner_id)
        self.config = config
        for s in (self.s1, self.s2):
            sub = _subtree(self.tmp, s.barcode, config)
            s.job.deliverables_path = str(jobs._flush_deliverables(sub, s, None))
        self.db.commit()
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _as_owner(self):
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.run_.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)

    def test_it_is_in_the_deliverables_under_the_alias(self):
        deliv = Path(self.s1.job.deliverables_path)
        prov = json.loads((deliv / "s1.provenance.json").read_text())
        self.assertEqual(prov["schema_version"], 1)
        self.assertEqual(prov["barcode"], "barcode01")
        self.assertIn("settings", prov)

    def test_it_names_no_server_path_or_account(self):
        text = (Path(self.s1.job.deliverables_path) / "s1.provenance.json").read_text()
        self.assertNotIn(str(settings.data_dir), text)
        self.assertNotIn(str(settings.annotate_cache_dir), text)
        settings_ = json.loads(text)["settings"]
        for key in ("annotate_cache_dir", "annotate_cache_scope", "medaka_cmd"):
            self.assertNotIn(key, settings_)

    def test_downloads_from_the_owner_and_the_share_routes(self):
        r = self.client.get(f"/r/{self.s1.public_id}/download/provenance")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.json()["barcode"], "barcode01")
        self.assertIn("s1.provenance.json", r.headers["content-disposition"])
        self._as_owner()
        r = self.client.get(f"/samples/{self.s1.id}/download/provenance")
        self.assertEqual(r.status_code, 200)

    def test_the_report_lists_and_links_it(self):
        sub = self.tmp / "barcode01"
        data = reporting.add_download_urls(
            {"deliverables": {"ready": True, "files": [
                {"ext": "JSON", "name": "s1.provenance.json"}]}}, self.s1.id)
        self.assertEqual(data["deliverables"]["files"][0]["url"],
                         f"/samples/{self.s1.id}/download/provenance")
        self.assertTrue(sub.is_dir())

    def test_it_is_in_the_sample_and_the_run_zip(self):
        self._as_owner()
        z = zipfile.ZipFile(io.BytesIO(self.client.get(f"/samples/{self.s1.id}/export").content))
        self.assertIn("s1/s1.provenance.json", z.namelist())
        z = zipfile.ZipFile(io.BytesIO(self.client.get(f"/runs/{self.run_.id}/export").content))
        names = z.namelist()
        self.assertIn("barcode01_s1/s1.provenance.json", names)
        self.assertIn("barcode02_s2/s2.provenance.json", names)


class ErroredSampleTest(PortalTest):
    def test_an_errored_sample_has_it(self):
        run, [s] = self.make_run(1, job_status=models.JOB_ERROR)
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        sub = tmp / s.barcode
        sub.mkdir()
        pipeline._write_provenance(sub, False, None, pipeline.PipelineConfig(), s.barcode)
        s.job.subtree_path = str(sub)
        s.job.error = "RuntimeError: medaka broke"
        self.db.commit()
        deliv = jobs._flush_partial_report(s, s.job.error)
        prov = json.loads((deliv / "s1.provenance.json").read_text())
        self.assertEqual((prov["schema_version"], prov["barcode"]), (1, "barcode01"))

    def test_no_file_when_the_run_wrote_none(self):
        run, [s] = self.make_run(1, job_status=models.JOB_ERROR)
        shutil.rmtree(settings.user_deliverables_dir(run.owner_id), ignore_errors=True)
        deliv = jobs._flush_partial_report(s, "boom")
        self.assertFalse((deliv / "s1.provenance.json").exists())


if __name__ == "__main__":
    import unittest
    unittest.main()

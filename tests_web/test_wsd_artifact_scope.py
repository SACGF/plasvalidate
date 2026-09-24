"""Downloads and exports only ever read a sample's own deliverables.

A sample's files were read from whatever directory its job's deliverables_path named. Nothing
points it elsewhere today, but a database edit or a future bug could: the export then zipped
every file there (the data directory holds the database and the session secret), and behind
NGINX the download redirect reaches anything under the data directory. Only a directory inside
the run owner's deliverables tree is used now."""

from __future__ import annotations

import io
import os
import shutil
import zipfile
from unittest import mock

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, models
from plasvalidate.config import settings


class ArtifactScopeTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0                      # keep Redis out of the test
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        self.client = TestClient(webapp.app, follow_redirects=False, raise_server_exceptions=False)
        self.addCleanup(self.client.close)
        run, [s] = self.make_run(1, job_status=models.JOB_DONE)
        run.submitted = True
        s.alias = "p1"
        self.sample = s
        self.elsewhere = settings.data_dir / "elsewhere"
        self.elsewhere.mkdir(parents=True, exist_ok=True)
        self.addCleanup(shutil.rmtree, self.elsewhere, ignore_errors=True)
        (self.elsewhere / "p1.final.fasta").write_text(">not yours\nACGT\n")
        (self.elsewhere / "report.html").write_text("<html>not yours</html>")
        (self.elsewhere / "secret.txt").write_text("session secret")
        s.job.deliverables_path = str(self.elsewhere)
        self.db.commit()

    def test_a_download_never_reads_outside_the_deliverables_tree(self):
        r = self.client.get(f"/r/{self.sample.public_id}/download/fasta")
        self.assertIn(r.status_code, (404, 409))
        self.assertNotIn(b"not yours", r.content)

    def test_nor_does_the_nginx_redirect(self):
        with mock.patch.dict(os.environ, {"PLASVALIDATE_XACCEL_PREFIX": "/protected"}):
            r = self.client.get(f"/r/{self.sample.public_id}/download/fasta")
        self.assertIn(r.status_code, (404, 409))
        self.assertNotIn("x-accel-redirect", r.headers)

    def test_an_export_never_zips_files_from_elsewhere(self):
        r = self.client.get(f"/r/{self.sample.public_id}/export")
        self.assertEqual(r.status_code, 200)
        names = zipfile.ZipFile(io.BytesIO(r.content)).namelist()
        self.assertFalse([n for n in names if n.endswith(("secret.txt", "p1.final.fasta"))], names)

    def test_the_owners_own_deliverables_still_download(self):
        own = settings.user_deliverables_dir(self.sample.run.owner_id) / f"run{self.sample.run_id}" / "barcode01"
        own.mkdir(parents=True, exist_ok=True)
        (own / "p1.final.fasta").write_text(">p1\nACGT\n")
        self.sample.job.deliverables_path = str(own)
        self.db.commit()
        r = self.client.get(f"/r/{self.sample.public_id}/download/fasta")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.content, b">p1\nACGT\n")

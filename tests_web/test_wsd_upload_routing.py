"""Uploaded files land where the pipeline will find them, and samples are never merged.

A flat folder of differently named FASTQs (sampleA, sampleB), or sample subfolders without
barcode names, all went into barcode01, silently validating a mixture as one clone. Reads
under fastq_fail were mixed in with the pass reads. A valid gzip named ".GZ" was refused as
"not a valid FASTQ", and ".FASTQ" was accepted but invisible to the pipeline, whose FASTQ
test is case-sensitive."""

from __future__ import annotations

import gzip
import shutil
from collections import namedtuple

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, jobs, models
from plasvalidate.config import settings

_READS = b"".join(b"@r%d\nACGTTGCAACGT\n+\nIIIIIIIIIIII\n" % i for i in range(20))


class _UploadRoutingBase(PortalTest):
    def setUp(self):
        super().setUp()
        # a fresh data tree per test: earlier tests' open no-login sessions would count
        # against this client's open-session cap (the DB is fresh too, ids restart)
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self._patch(shutil, "disk_usage", lambda _p: du)
        self._patch(jobs, "sample_run_guard", lambda ip: (True, None))
        self._patch(jobs, "store_sample_run", lambda ip, pid: None)
        self._patch(jobs, "peek_sample_run", lambda ip: None)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.addCleanup(webapp.app.dependency_overrides.clear)


class NoLoginRoutingTest(_UploadRoutingBase):
    def setUp(self):
        super().setUp()
        self.token = self.client.post("/demo/upload").json()["token"]
        su = webapp._sample_user(self.db)
        self.base = settings.user_uploads_dir(su.id) / f"session-{self.token}"

    def _send(self, relpath, body=_READS):
        name = relpath.rsplit("/", 1)[-1]
        return self.client.post(f"/demo/upload/{self.token}/file", data={"relpath": relpath},
                                files={"file": (name, body, "application/octet-stream")})

    def _finalize(self):
        return self.client.post(f"/demo/upload/{self.token}/finalize")

    def _stored(self):
        root = self.base / "fastq_pass"
        return sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file())

    def test_upper_case_gzip_extension_is_accepted_and_normalised(self):
        r = self._send("run/barcode03/READS.FASTQ.GZ", gzip.compress(_READS))
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(self._stored(), ["barcode03/READS.fastq.gz"])

    def test_upper_case_plain_extensions_are_normalised(self):
        self.assertEqual(self._send("run/barcode01/a.FASTQ").status_code, 200)
        self.assertEqual(self._send("run/barcode01/b.Fq").status_code, 200)
        self.assertEqual(self._stored(), ["barcode01/a.fastq", "barcode01/b.fq"])

    def test_fastq_fail_reads_are_skipped(self):
        r = self._send("run/fastq_fail/barcode01/x.fastq")
        self.assertEqual(r.json(), {"skipped": True})
        self.assertEqual(self._send("run/fastq_pass/barcode01/y.fastq").status_code, 200)
        self.assertEqual(self._stored(), ["barcode01/y.fastq"])

    def test_a_flat_folder_of_two_samples_is_refused_not_merged(self):
        self.assertEqual(self._send("mine/sampleA.fastq").status_code, 200)
        self.assertEqual(self._send("mine/sampleB.fastq").status_code, 200)
        r = self._finalize()
        self.assertEqual(r.status_code, 400)
        self.assertIn("sampleA", r.json()["detail"])
        self.assertIn("sampleB", r.json()["detail"])

    def test_sample_subfolders_without_barcodes_are_refused(self):
        self._send("run/clone7/reads.fastq")
        self._send("run/clone8/reads.fastq")
        r = self._finalize()
        self.assertEqual(r.status_code, 400)
        self.assertIn("clone7", r.json()["detail"])

    def test_minknow_chunks_of_one_sample_are_one_barcode(self):
        for i in range(3):
            self.assertEqual(self._send(f"mine/FAW12345_pass_1a2b3c4d_{i}.fastq").status_code, 200)
        r = self._finalize()
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual({p.split("/")[0] for p in self._stored()}, {"barcode01"})

    def test_barcoded_folders_are_unaffected(self):
        self._send("fastq_pass/barcode01/a.fastq")
        self._send("fastq_pass/barcode02/b.fastq")
        self.assertEqual(self._finalize().status_code, 200)


class SignedInRoutingTest(_UploadRoutingBase):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="route@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        shutil.rmtree(settings.user_root(self.user.id), ignore_errors=True)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.token = self.client.post("/runs/upload").json()["token"]

    def _send(self, relpath):
        name = relpath.rsplit("/", 1)[-1]
        return self.client.post(f"/runs/upload/{self.token}/file", data={"relpath": relpath},
                                files={"file": (name, _READS, "application/octet-stream")})

    def test_a_flat_folder_of_two_samples_is_refused_at_finalize(self):
        self._send("mine/sampleA.fastq")
        self._send("mine/sampleB.fastq")
        r = self.client.post(f"/runs/upload/{self.token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("sampleA", r.json()["error"])
        self.assertEqual(self.db.query(models.Run).count(), 0)

    def test_one_flat_sample_still_registers(self):
        self._send("mine/reads_0.fastq")
        self._send("mine/reads_1.fastq")
        r = self.client.post(f"/runs/upload/{self.token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 200, r.text)

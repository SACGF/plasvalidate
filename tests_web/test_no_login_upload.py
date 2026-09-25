"""No-login own-reads upload: session -> file (anon-capped) -> finalize (low-priority run).

Mirrors the anonymous sample-run guarantees but for user-uploaded FASTQs: the run is owned by
the internal sample user, submitted to the low-priority lane, capped at MAX_ANON_BARCODES, and
handed back a login-free /r/<public_id> report link. Redis-backed guards (sample_run_guard,
store_sample_run) are faked, as in the sample-run tests.
"""

from __future__ import annotations

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, jobs, models


class _NoLoginBase(PortalTest):
    def setUp(self):
        super().setUp()
        # Each test starts from a fresh DB (user ids restart at 1), so start from a fresh
        # data tree too: earlier tests' open no-login sessions would count against this
        # client's open-session cap.
        import shutil as _shutil
        from plasvalidate.config import settings as _settings
        _shutil.rmtree(_settings.data_dir / "user", ignore_errors=True)
        from fastapi.testclient import TestClient
        self.client = TestClient(webapp.app)
        self._patch(jobs, "sample_run_guard", lambda ip: (True, None))
        self._patch(jobs, "store_sample_run", lambda ip, pid: None)
        # Make the disk checks deterministic (near-empty volume) so the test doesn't depend on
        # the host's ambient free space -- same approach as tests_web/test_upload_cap.py.
        import shutil
        from collections import namedtuple
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self._orig_du = shutil.disk_usage
        shutil.disk_usage = lambda _p: du
        self.addCleanup(setattr, shutil, "disk_usage", self._orig_du)

    def _fastq(self, n=4):
        return b"".join(b"@r%d\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n" % i for i in range(n))

    def _file(self, token, relpath, content=None, name=None):
        name = name or relpath.split("/")[-1]
        return self.client.post(
            f"/demo/upload/{token}/file",
            data={"relpath": relpath},
            files={"file": (name, content if content is not None else self._fastq(), "application/octet-stream")},
        )


class NoLoginUploadTest(_NoLoginBase):
    def test_session_file_and_finalize_happy_path(self):
        token = self.client.post("/demo/upload").json()["token"]
        # a flat FASTQ name routes to barcode01
        r = self._file(token, "reads.fastq")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.json()["barcode"], "barcode01")
        self.assertGreater(r.json()["bytes"], 0)
        # a non-FASTQ is skipped, not an error
        self.assertTrue(self._file(token, "notes.txt", content=b"hi", name="notes.txt").json().get("skipped"))
        # finalize -> low-priority run owned by the sample user + a login-free report link
        r = self.client.post(f"/demo/upload/{token}/finalize")
        self.assertEqual(r.status_code, 200)
        self.assertTrue(r.json()["report_url"].startswith("/r/"))
        self.db.expire_all()
        su = webapp._sample_user(self.db)
        run = (self.db.query(models.Run).filter_by(owner_id=su.id)
               .order_by(models.Run.id.desc()).first())
        self.assertIsNotNone(run)
        self.assertTrue(self.enqueued_low, "run was not submitted to the low-priority lane")

    def test_barcode_route_from_path(self):
        token = self.client.post("/demo/upload").json()["token"]
        self.assertEqual(self._file(token, "fastq_pass/barcode07/r.fastq").json()["barcode"], "barcode07")

    def test_finalize_rejects_empty_session(self):
        token = self.client.post("/demo/upload").json()["token"]
        self.assertEqual(self.client.post(f"/demo/upload/{token}/finalize").status_code, 400)

    def test_barcode_cap_enforced(self):
        orig = webapp.MAX_ANON_BARCODES
        webapp.MAX_ANON_BARCODES = 1
        try:
            token = self.client.post("/demo/upload").json()["token"]
            self._file(token, "barcode01/r.fastq")
            self._file(token, "barcode02/r.fastq")
            r = self.client.post(f"/demo/upload/{token}/finalize")
            self.assertEqual(r.status_code, 400)
            self.assertIn("barcode", r.json()["detail"].lower())
        finally:
            webapp.MAX_ANON_BARCODES = orig

    def test_missing_session_is_404(self):
        r = self.client.post("/demo/upload/" + "0" * 32 + "/finalize")
        self.assertEqual(r.status_code, 404)

    def test_demo_page_offers_the_upload(self):
        r = self.client.get("/demo")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Validate your own reads", r.text)
        self.assertIn("/demo/upload", r.text)


if __name__ == "__main__":
    import unittest
    unittest.main()


class RefusedUploadReleasesItsBytesTest(_NoLoginBase):
    """A refused or failed no-login upload used to keep its session, and its bytes, for 6
    hours: the re-upload the refusal asked for got 413 (its bytes still counted against the
    client's 5 GB), and after three refusals every new upload got 429 for 6 hours, for everyone
    behind the same address. A refusal at finalize now removes the session, and the page
    cancels a session whose upload failed."""

    def _session(self):
        return self.client.post("/demo/upload").json()["token"]

    def test_a_refused_finalize_removes_the_session(self):
        for _ in range(4):                       # a fourth start used to get 429
            token = self._session()
            self._file(token, "mine/sampleA.fastq")
            self._file(token, "mine/sampleB.fastq")
            r = self.client.post(f"/demo/upload/{token}/finalize")
            self.assertEqual(r.status_code, 400)
            su = webapp._sample_user(self.db)
            from plasvalidate.config import settings
            self.assertFalse((settings.user_uploads_dir(su.id) / f"session-{token}").exists())

    def test_cancel_removes_an_unfinished_session(self):
        from plasvalidate.config import settings
        token = self._session()
        self._file(token, "barcode01/r.fastq")
        r = self.client.post(f"/demo/upload/{token}/cancel")
        self.assertEqual(r.status_code, 200)
        su = webapp._sample_user(self.db)
        self.assertFalse((settings.user_uploads_dir(su.id) / f"session-{token}").exists())
        for _ in range(3):
            self.assertEqual(self.client.post("/demo/upload").status_code, 200)

    def test_cancel_never_touches_a_run(self):
        from plasvalidate.config import settings
        token = self._session()
        self._file(token, "barcode01/r.fastq")
        self.assertEqual(self.client.post(f"/demo/upload/{token}/finalize").status_code, 200)
        self.assertEqual(self.client.post(f"/demo/upload/{token}/cancel").status_code, 404)
        su = webapp._sample_user(self.db)
        self.assertTrue((settings.user_uploads_dir(su.id) / f"session-{token}").exists())

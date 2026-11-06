"""Upload bodies are read only once the request is known to be allowed, and straight to disk.

FastAPI parsed File()/Form() bodies before resolving the auth dependency, and Starlette
spooled every file part to a temp file with no size limit. So a client with no session, or
with a made-up upload token, made the server write the whole body to TMPDIR (normally the
data volume, and invisible to the disk guards) before getting its 401 or 404; and every
legitimate upload needed twice its size on disk. The upload routes now read the multipart
stream themselves after their checks, and a request-size limit bounds every other route."""

from __future__ import annotations

import shutil
import tempfile
from collections import namedtuple

import starlette.formparsers as fp
from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, jobs, models
from plasvalidate.config import settings

_BODY = b"@r\n" + b"A" * (3 * 1024 * 1024) + b"\n+\n" + b"I" * (3 * 1024 * 1024) + b"\n"


class _Counting(tempfile.SpooledTemporaryFile):
    """Counts every byte Starlette's form parser spools, wherever it is spooled."""
    written = 0

    def write(self, b):
        _Counting.written += len(b)
        return super().write(b)


class UploadStreamingTest(PortalTest):
    def setUp(self):
        super().setUp()
        # a fresh data tree per test: earlier tests' open no-login sessions would count
        # against this client's open-session cap (the DB is fresh too, ids restart)
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self._patch(fp, "SpooledTemporaryFile", _Counting)
        _Counting.written = 0
        # A near-empty volume, so the host's own disk use can't trip the upload ceilings.
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self._patch(shutil, "disk_usage", lambda _p: du)
        self._patch(jobs, "sample_run_guard", lambda ip: (True, None))
        self._patch(jobs, "store_sample_run", lambda ip, pid: None)
        self._patch(jobs, "peek_sample_run", lambda ip: None)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.addCleanup(webapp.app.dependency_overrides.clear)

    def _sign_in(self):
        user = models.User(email="up@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        shutil.rmtree(settings.user_root(user.id), ignore_errors=True)
        webapp.app.dependency_overrides[auth.current_user] = lambda: user
        return user

    def _post(self, url, body=_BODY, relpath="barcode01/x.fastq", name="x.fastq"):
        return self.client.post(url, data={"relpath": relpath},
                                files={"file": (name, body, "application/octet-stream")},
                                headers={"accept": "application/json"})

    def test_unauthenticated_upload_is_not_read(self):
        r = self._post("/runs/upload/" + "a" * 32 + "/file")
        self.assertEqual(r.status_code, 401)
        self.assertEqual(_Counting.written, 0)

    def test_unauthenticated_sample_sheet_is_not_read(self):
        r = self.client.post("/runs/upload/" + "a" * 32 + "/sheet",
                             files={"file": ("s.csv", b"x" * (2 * 1024 * 1024), "text/csv")},
                             headers={"accept": "application/json"})
        self.assertEqual(r.status_code, 401)
        self.assertEqual(_Counting.written, 0)

    def test_unknown_no_login_session_is_not_read(self):
        r = self._post("/demo/upload/" + "b" * 32 + "/file")
        self.assertEqual(r.status_code, 404)
        self.assertEqual(_Counting.written, 0)

    def test_signed_in_upload_streams_to_its_destination(self):
        user = self._sign_in()
        token = self.client.post("/runs/upload").json()["token"]
        r = self._post(f"/runs/upload/{token}/file")
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(r.json()["bytes"], len(_BODY))
        self.assertEqual(_Counting.written, 0, "the file part was spooled to a temp file")
        dest = settings.user_uploads_dir(user.id) / f"session-{token}" / "fastq_pass" / "barcode01" / "x.fastq"
        self.assertEqual(dest.read_bytes(), _BODY)

    def test_no_login_upload_streams_to_its_destination(self):
        token = self.client.post("/demo/upload").json()["token"]
        r = self._post(f"/demo/upload/{token}/file")
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(_Counting.written, 0)
        self.assertEqual(r.json()["bytes"], len(_BODY))

    def test_sample_sheet_streams_to_its_destination(self):
        user = self._sign_in()
        token = self.client.post("/runs/upload").json()["token"]
        sheet = b"barcode,alias,approx_size\nbarcode01,s1,5000\n"
        r = self.client.post(f"/runs/upload/{token}/sheet",
                             files={"file": ("sheet.csv", sheet, "text/csv")})
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(_Counting.written, 0)
        got = settings.user_uploads_dir(user.id) / f"session-{token}" / "sample_sheet.csv"
        self.assertEqual(got.read_bytes(), sheet)

    def _assert_nothing_kept(self, base):
        self.assertFalse((base / "fastq_pass" / "barcode01").exists())
        counter = base / ".uploaded_bytes"
        self.assertIn(counter.read_text().strip() if counter.exists() else "", ("", "0"))

    def test_a_body_over_the_run_cap_is_refused_before_reading(self):
        user = self._sign_in()
        token = self.client.post("/runs/upload").json()["token"]
        self._patch(webapp, "MAX_RUN_BYTES", 1024 * 1024)       # a 1 MiB per-run cap
        r = self._post(f"/runs/upload/{token}/file")
        self.assertEqual(r.status_code, 413)
        self.assertEqual(_Counting.written, 0)
        self._assert_nothing_kept(settings.user_uploads_dir(user.id) / f"session-{token}")

    def test_a_body_that_does_not_fit_the_disk_is_refused_before_reading(self):
        user = self._sign_in()
        token = self.client.post("/runs/upload").json()["token"]
        # 1 MiB of headroom left under the 90% ceiling: the 6 MiB file can't fit
        self._patch(webapp, "_MAX_DISK_PCT", 90)        # the default, whatever the shell sets
        total = 1000 * 1024**3
        du = namedtuple("usage", "total used free")(total, int(total * 0.9) - 1024**2, 0)
        self._patch(shutil, "disk_usage", lambda _p: du)
        r = self._post(f"/runs/upload/{token}/file")
        self.assertEqual(r.status_code, 413)
        self._assert_nothing_kept(settings.user_uploads_dir(user.id) / f"session-{token}")

    def test_an_oversized_form_post_elsewhere_is_refused(self):
        self._sign_in()
        r = self.client.post("/configurations", data={"name": "x" * (8 * 1024 * 1024)},
                             headers={"accept": "application/json"})
        self.assertEqual(r.status_code, 413)
        self.assertEqual(_Counting.written, 0)

"""An upload whose connection keeps dropping pauses, and resumes, instead of being thrown away.

On 16 Oct 2026 an upload of 413 files was lost after 47 minutes: the page retried a dropped file
twice (2 s, 5 s) and then cancelled the session, deleting every file already sent. Now the page
retries for about 2 minutes, then pauses with Resume and Discard; only Discard deletes. The
server records each file it keeps, so Resume (in the page, or after a reload within the 6 hours
an unfinished upload is kept) sends only the rest, and a file still arriving can't bring a
discarded session back. (The page logic was checked in headless Chrome against a fake server
that drops the connection part-way, 26 Oct 2026: pause after 6 tries, Resume sends only the
missing files one at a time and then three, a reload offers the upload back.)

Run (web env, repo root):  python -m unittest tests_web.test_upload_resume -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import asyncio
import re
import shutil
from collections import namedtuple
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, jobs, models, services
from plasvalidate.config import settings

from tests_web.harness import PortalTest

_DU = namedtuple("usage", "total used free")
_READS = b"".join(b"@r%d\nACGTTGCAACGT\n+\nIIIIIIIIIIII\n" % i for i in range(400))
PKG = Path(webapp.__file__).parent


def _multipart(relpath: str, data: bytes, boundary: str = "pvresume") -> bytes:
    name = relpath.rsplit("/", 1)[-1]
    return (f"--{boundary}\r\nContent-Disposition: form-data; name=\"relpath\"\r\n\r\n"
            f"{relpath}\r\n--{boundary}\r\nContent-Disposition: form-data; name=\"file\"; "
            f"filename=\"{name}\"\r\nContent-Type: application/octet-stream\r\n\r\n").encode() \
        + data + f"\r\n--{boundary}--\r\n".encode()


def _cut_off(path: str, body: bytes, cut: int, *, swallow: bool = True) -> list:
    """POST *body* to the app, but the connection drops after *cut* bytes. Returns the ASGI
    messages the app sent."""
    sent, out = [], []

    async def receive():
        if not sent:
            sent.append(1)
            return {"type": "http.request", "body": body[:cut], "more_body": True}
        return {"type": "http.disconnect"}

    async def send(msg):
        out.append(msg)

    scope = {"type": "http", "asgi": {"version": "3.0"}, "http_version": "1.1",
             "method": "POST", "scheme": "http", "path": path, "raw_path": path.encode(),
             "root_path": "", "query_string": b"",
             "headers": [(b"host", b"testserver"),
                         (b"content-type", b"multipart/form-data; boundary=pvresume"),
                         (b"content-length", str(len(body)).encode())],
             "client": ("127.0.0.1", 50000), "server": ("testserver", 80)}
    try:
        asyncio.run(webapp.app(scope, receive, send))
    except Exception:
        if not swallow:
            raise
    return out


class _Base(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)


class SignedInResumeTest(_Base):
    def setUp(self):
        super().setUp()
        self.owner = models.User(email="resume@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.token = self.client.post("/runs/upload").json()["token"]
        self.base = settings.user_uploads_dir(self.owner.id) / f"session-{self.token}"

    def send(self, relpath, data=_READS):
        return self.client.post(f"/runs/upload/{self.token}/file", data={"relpath": relpath},
                                files={"file": (relpath.rsplit("/", 1)[-1], data, "text/plain")})

    def status(self):
        return self.client.get(f"/runs/upload/{self.token}/status")

    def test_the_status_lists_each_file_kept_with_its_size(self):
        self.assertEqual(self.status().json()["files"], {})
        self.send("fastq_pass/barcode01/a.fastq")
        self.send("fastq_pass/barcode02/b.fastq", _READS[:300])
        self.send("fastq_pass/barcode01/a.fastq")                     # a resend: still one
        st = self.status().json()
        self.assertEqual(st["files"], {"fastq_pass/barcode01/a.fastq": len(_READS),
                                       "fastq_pass/barcode02/b.fastq": 300})
        self.assertFalse(st["sheet"])
        self.assertEqual(st["references"], 0)
        self.assertTrue(0 < st["expires_in"] <= services.ORPHAN_UPLOAD_AGE)

    def test_a_file_cut_off_is_not_listed_and_its_resend_is(self):
        rel = "fastq_pass/barcode01/a.fastq"
        body = _multipart(rel, _READS)
        _cut_off(f"/runs/upload/{self.token}/file", body, len(body) // 2)
        self.assertEqual(self.status().json()["files"], {})
        self.assertEqual(list((self.base / "fastq_pass").rglob("*.fastq")), [])
        self.assertEqual(webapp._session_bytes(self.base), 0, "the reservation is given back")
        self.assertEqual(self.send(rel).status_code, 200)
        self.assertEqual(self.status().json()["files"], {rel: len(_READS)})

    def test_a_dropped_connection_is_one_log_line_not_a_traceback(self):
        rel = "fastq_pass/barcode01/a.fastq"
        body = _multipart(rel, _READS)
        with self.assertLogs("plasvalidate", "WARNING") as cm:
            out = _cut_off(f"/runs/upload/{self.token}/file", body, len(body) // 2,
                           swallow=False)
        self.assertEqual(out[0]["status"], 400)
        line, = [m for m in cm.output if "cut off" in m]
        self.assertIn(f"session {self.token[:8]}…", line)
        self.assertNotIn(self.token, line)                  # the token is a capability
        self.assertIn(repr(rel), line)
        got = int(re.search(r"(\d+) of \d+ bytes", line).group(1))
        self.assertTrue(0 < got < len(_READS), line)
        self.assertRegex(line, rf"of {len(body)} bytes received in \d+\.\d s")

    def test_a_refused_file_is_not_listed(self):
        r = self.send("fastq_pass/barcode01/bad.fastq", b">not a fastq\n")
        self.assertEqual(r.status_code, 400)
        self.assertEqual(self.status().json()["files"], {})

    def test_no_status_once_discarded_or_registered(self):
        self.send("fastq_pass/barcode01/a.fastq")
        r = self.client.post(f"/runs/upload/{self.token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(self.status().status_code, 404)
        other = self.client.post("/runs/upload").json()["token"]
        self.client.post(f"/runs/upload/{other}/cancel")
        self.assertEqual(self.client.get(f"/runs/upload/{other}/status").status_code, 404)

    def test_another_users_token_shows_nothing(self):
        stranger = models.User(email="stranger@t.test", password_hash="x")
        self.db.add(stranger)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: stranger
        self.assertEqual(self.status().status_code, 404)


class DiscardedSessionTest(_Base):
    """A file still arriving when the session is discarded doesn't bring it back."""

    def setUp(self):
        super().setUp()
        self.base = settings.data_dir / "user" / "9" / "uploads" / "session-x"
        (self.base / "fastq_pass").mkdir(parents=True)

    def sink(self):
        return webapp._UploadSink(self.base / "fastq_pass" / "barcode01" / "a.fastq",
                                  require_first=b"@", session=self.base)

    def test_discarded_before_its_first_bytes(self):
        sink = self.sink()
        shutil.rmtree(self.base)
        with self.assertRaises(webapp._UploadRejected) as cm:
            sink._write(_READS)
        self.assertEqual(cm.exception.status_code, 409)
        sink.abort()
        self.assertFalse(self.base.exists())

    def test_discarded_while_it_arrives(self):
        sink = self.sink()
        sink._write(_READS[:500])
        shutil.rmtree(self.base)
        sink._write(_READS[500:])
        with self.assertRaises(webapp._UploadRejected) as cm:
            sink._finish()
        self.assertEqual(cm.exception.status_code, 409)
        sink.abort()
        self.assertFalse(self.base.exists())

    def test_the_record_isnt_written_into_a_discarded_session(self):
        shutil.rmtree(self.base)
        webapp._note_committed(self.base, "fastq_pass/barcode01/a.fastq", 10)
        self.assertFalse(self.base.exists())

    def test_a_line_cut_short_is_skipped(self):
        (self.base / webapp._COMMITTED_FILE).write_text(
            '{"relpath": "a.fastq", "bytes": 5}\n{"relpath": "b.fa')
        self.assertEqual(webapp._committed_files(self.base), {"a.fastq": 5})


class NoLoginResumeTest(_Base):
    def setUp(self):
        super().setUp()
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)
        self.slots = {}
        self._patch(jobs, "sample_run_guard",
                    lambda ip: (False, None) if ip in self.slots
                    else (self.slots.__setitem__(ip, "1") or (True, None)))
        self._patch(jobs, "store_sample_run", lambda ip, v: self.slots.__setitem__(ip, v))
        self._patch(jobs, "peek_sample_run", lambda ip: None)
        self._patch(jobs, "release_sample_run", lambda ip: self.slots.pop(ip, None))

    def test_status_then_gone_once_it_is_a_run(self):
        token = self.client.post("/demo/upload").json()["token"]
        rel = "fastq_pass/barcode01/a.fastq"
        self.client.post(f"/demo/upload/{token}/file", data={"relpath": rel},
                         files={"file": ("a.fastq", _READS, "text/plain")})
        st = self.client.get(f"/demo/upload/{token}/status")
        self.assertEqual(st.json()["files"], {rel: len(_READS)})
        r = self.client.post(f"/demo/upload/{token}/finalize")
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(self.client.get(f"/demo/upload/{token}/status").status_code, 404)

    def test_a_bad_token_is_refused(self):
        self.assertEqual(self.client.get("/demo/upload/nope/status").status_code, 400)
        self.assertEqual(self.client.get(f"/demo/upload/{'a' * 32}/status").status_code, 404)


class PagesTest(PortalTest):
    def test_the_helper_waits_about_two_minutes_then_pauses(self):
        js = (PKG / "static" / "dropfiles.js").read_text(encoding="utf-8")
        self.assertIn("var RETRY_WAITS = [2000, 5000, 15000, 30000, 60000];", js)
        self.assertIn("holdUntil = Math.max(holdUntil, Date.now() + wait);", js)
        self.assertIn("err.paused = true;", js)
        self.assertIn("fetch(url, { method: 'POST', body: makeForm(), signal: signal })", js)

    def test_both_pages_pause_and_only_discard_cancels(self):
        for page, prefix, saved in (("new_run.html", "/runs/upload/", "'pv-upload'"),
                                    ("demo.html", "/demo/upload/", "'pv-demo-upload'")):
            html = (PKG / "templates" / page).read_text(encoding="utf-8")
            self.assertIn(f"fetch('{prefix}' + token + '/status')", html, page)
            self.assertIn("e.paused", html, page)
            self.assertIn("ctl.abort()", html, page)
            self.assertIn(saved, html, page)
            self.assertIn("Discard", html, page)


if __name__ == "__main__":
    import unittest
    unittest.main()

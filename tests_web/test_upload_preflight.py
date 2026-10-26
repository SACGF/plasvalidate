"""The upload pages check a chosen folder before sending it, and look after a long upload.

A 6 GB or 97-barcode folder was refused without an account only once it had been sent; reads
in "unclassified" were sent and counted but never processed; with a sample sheet, barcodes it
doesn't list were sent and then dropped. Now both pages total the files, barcodes and bytes
first and disable Upload over a limit, skip unclassified reads (the server skips them too),
and New run offers to leave out the barcodes the sheet doesn't list. During an upload the page
asks before it is left, keeps the screen awake where it can, and shows MB/s and time left. The
guide has a "Large uploads" section. (The page logic was checked in headless Chrome,
26 Oct 2026: totals, the sheet's unlisted barcode left out, the limits, and the rate line.)

Run (web env, repo root):  python -m unittest tests_web.test_upload_preflight -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import json
import re
import shutil
from collections import namedtuple
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models
from plasvalidate.config import settings

from tests_web.harness import PortalTest

_DU = namedtuple("usage", "total used free")
PKG = Path(webapp.__file__).parent
JS = (PKG / "static" / "dropfiles.js").read_text(encoding="utf-8")


class _Signed(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)
        self.owner = models.User(email="pre@t.test", password_hash="x", is_superuser=True)
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        webapp.app.dependency_overrides[auth.require_superuser] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)


class ServerTest(_Signed):
    def test_unclassified_reads_are_skipped_not_stored(self):
        token = self.client.post("/runs/upload").json()["token"]
        r = self.client.post(f"/runs/upload/{token}/file",
                             data={"relpath": "fastq_pass/unclassified/r.fastq"},
                             files={"file": ("r.fastq", b"@r\nACGT\n+\nIIII\n", "text/plain")})
        self.assertEqual(r.json(), {"skipped": True})
        base = settings.user_uploads_dir(self.owner.id) / f"session-{token}"
        self.assertFalse((base / "fastq_pass" / "unclassified").exists())

    def test_the_page_carries_the_limits(self):
        html = self.client.get("/runs/new").text
        m = re.search(r"var LIMITS = (\{.*?\});", html)
        limits = json.loads(m.group(1))
        self.assertEqual((limits["bytes"], limits["files"]),
                         (webapp.MAX_RUN_BYTES, webapp.MAX_UPLOAD_FILES))
        self.assertGreater(limits["quota"], 0)

    def test_a_refused_server_path_still_renders_the_page(self):
        r = self.client.post("/runs", data={"raw_path": "/nonexistent/fastq_pass"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("var LIMITS = {", r.text)

    def test_the_no_login_page_carries_its_limits(self):
        html = (PKG / "templates" / "demo.html").read_text(encoding="utf-8")
        self.assertIn("var ANON_LIMITS = {{ anon_limits | tojson }};", html)
        page = self.client.get("/demo").text
        if "ANON_LIMITS" in page:            # the upload may be paused in this environment
            m = re.search(r"var ANON_LIMITS = (\{.*?\});", page)
            self.assertEqual(json.loads(m.group(1)),
                             {"bytes": webapp.MAX_ANON_RUN_BYTES,
                              "barcodes": webapp.MAX_ANON_BARCODES,
                              "files": webapp.MAX_ANON_UPLOAD_FILES})


class PagesTest(PortalTest):
    def test_the_shared_helpers(self):
        for name in ("window.pvReadsToSend", "window.pvSheetBarcodes", "window.pvBarcodeKey",
                     "window.pvTransfer", "window.pvUploadGuard", "window.pvFmtBytes"):
            self.assertIn(name + " = function", JS)
        self.assertIn("if (bc === 'unclassified') { unclassified++; return; }", JS)
        self.assertIn("navigator.wakeLock.request('screen')", JS)
        self.assertIn("window.addEventListener('beforeunload', warn);", JS)

    def test_both_pages_use_them(self):
        for page in ("new_run.html", "demo.html"):
            html = (PKG / "templates" / page).read_text(encoding="utf-8")
            self.assertIn("pvReadsToSend(", html, page)
            self.assertIn("pvUploadGuard()", html, page)
            self.assertIn("pvTransfer(", html, page)
            self.assertIn('role="status"', html, page)
            self.assertIn("/guide#large-uploads", html, page)
        html = (PKG / "templates" / "new_run.html").read_text(encoding="utf-8")
        self.assertIn("pvSheetBarcodes(t)", html)
        self.assertIn('id="skip-unlisted" checked', html)

    def test_the_guide_section_states_the_defaults(self):
        guide = (PKG / "templates" / "guide.html").read_text(encoding="utf-8")
        section = guide[guide.index('id="large-uploads"'):]
        section = section[:section.index("</div>")]
        gb = 1024**3
        self.assertIn(f"{webapp.MAX_RUN_BYTES // gb} GB of reads with an account", section)
        self.assertIn(f"({webapp.MAX_ANON_RUN_BYTES // gb} GB and {webapp.MAX_ANON_BARCODES} "
                      "barcodes without one)", section)
        self.assertIn(f"{webapp.MAX_UPLOAD_FILES:,}\n      files ({webapp.MAX_ANON_UPLOAD_FILES:,} "
                      "without an account)", section)


if __name__ == "__main__":
    import unittest
    unittest.main()

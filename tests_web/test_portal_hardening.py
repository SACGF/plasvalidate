"""Four small hardening fixes from the portal review.

- The run-level labels were inserted straight after <head>, ahead of <meta charset>, so a
  downloaded report could be read in the wrong encoding before the browser saw the charset.
- A FASTQ whose name starts with a dot passed the upload filter, but the pipeline skips
  hidden files, so a folder of them failed at finalize with an error naming the server path.
- An ID beyond the database's integers (/samples/<huge>/...) was a 500 (SQLite raises
  OverflowError binding it); it is now the 404 any missing ID gets.
- Pages carried no X-Content-Type-Options or frame-ancestors policy. Nothing in the portal
  frames a page (the report's plasmid map is drawn inline), so frames are same-origin only.

Run:  python -m unittest tests_web.test_portal_hardening -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from fastapi.testclient import TestClient
from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, jobs, models, reporting
from plasvalidate.config import settings


class CharsetFirstTest(PortalTest):
    def test_the_labels_go_after_the_charset(self):
        html = reporting.build_static({"sample": {"barcode": "barcode01"}, "_done": True})
        out = reporting.with_crosscheck(html, '{"lines": [{"text": "x", "level": "mix"}]}')
        self.assertIn("PV_CROSSCHECK", out)
        self.assertLess(out.index('<meta charset="utf-8">'), out.index("PV_CROSSCHECK"))
        self.assertLess(out.index("PV_CROSSCHECK"), out.index("</head>"))
        self.assertLess(out.index("PV_CROSSCHECK"), out.index("render("))

    def test_a_page_without_a_head_still_gets_them(self):
        out = reporting.with_crosscheck("<p>r</p>", '{"lines": [{"text": "x"}]}')
        self.assertTrue(out.startswith("<script>window.PV_CROSSCHECK="), out)


class DotNameTest(PortalTest):
    def setUp(self):
        super().setUp()
        import shutil
        from collections import namedtuple
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self._patch(shutil, "disk_usage", lambda _p: du)
        self._patch(jobs, "sample_run_guard", lambda ip: (True, None))
        self._patch(jobs, "store_sample_run", lambda ip, pid: None)
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def _send(self, url, relpath):
        name = relpath.split("/")[-1]
        return self.client.post(url, data={"relpath": relpath}, files={
            "file": (name, b"@r\nACGT\n+\nIIII\n", "application/octet-stream")})

    def test_a_dot_led_fastq_is_refused_up_front_without_a_path(self):
        token = self.client.post("/demo/upload").json()["token"]
        r = self._send(f"/demo/upload/{token}/file", "barcode01/.reads.fastq")
        self.assertEqual(r.status_code, 400)
        detail = r.json()["detail"]
        self.assertIn(".reads.fastq", detail)
        self.assertIn("starts with a dot", detail)
        self.assertNotIn(str(settings.data_dir), detail)
        self.assertNotIn("/", detail)

    def test_the_signed_in_upload_refuses_it_too(self):
        user = models.User(email="u@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        token = self.client.post("/runs/upload").json()["token"]
        r = self._send(f"/runs/upload/{token}/file", ".reads.fq.gz")
        self.assertEqual(r.status_code, 400)
        self.assertIn("starts with a dot", r.json()["detail"])

    def test_a_macos_twin_is_still_skipped_quietly(self):
        token = self.client.post("/demo/upload").json()["token"]
        r = self._send(f"/demo/upload/{token}/file", "barcode01/._reads.fastq")
        self.assertEqual(r.status_code, 200)
        self.assertTrue(r.json().get("skipped"))

    def test_an_ordinary_name_is_kept(self):
        token = self.client.post("/demo/upload").json()["token"]
        r = self._send(f"/demo/upload/{token}/file", "barcode01/reads.fastq")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.json()["barcode"], "barcode01")


class HugeIdTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.run, (self.sample,) = self.make_run(1, job_status=models.JOB_DONE)
        owner = self.run.owner
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, raise_server_exceptions=False,
                                 follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_a_huge_validation_id_is_a_404(self):
        for big in (2 ** 31, 2 ** 63, 2 ** 70):
            for tail in ("report", "report.html", "report-data"):
                r = self.client.get(
                    f"/samples/{self.sample.id}/reference-validation/{big}/{tail}")
                self.assertEqual(r.status_code, 404, (big, tail))

    def test_a_huge_sample_run_or_configuration_id_is_a_404(self):
        big = 2 ** 70
        for url in (f"/samples/{big}/report", f"/runs/{big}", f"/configurations/{big}",
                    f"/samples/{big}/download/fasta"):
            self.assertEqual(self.client.get(url).status_code, 404, url)
        r = self.client.post(f"/samples/{big}/set-alias", data={"alias": "x"})
        self.assertEqual(r.status_code, 404)

    def test_the_largest_id_the_database_holds_is_an_ordinary_404(self):
        r = self.client.get(f"/samples/{self.sample.id}/reference-validation/{2**31 - 1}/report")
        self.assertEqual(r.status_code, 404)

    def test_a_real_id_still_works(self):
        self.assertEqual(self.client.get(f"/runs/{self.run.id}").status_code, 200)


class SecurityHeadersTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.client = TestClient(webapp.app, raise_server_exceptions=False,
                                 follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_every_response_carries_them(self):
        for url in ("/", "/demo", "/demo/report", "/static/app.css", "/no-such-page",
                    "/r/not-a-real-link"):
            r = self.client.get(url)
            self.assertEqual(r.headers.get("x-content-type-options"), "nosniff", url)
            self.assertEqual(r.headers.get("content-security-policy"),
                             "frame-ancestors 'self'", url)

    def test_the_share_routes_keep_their_own_headers(self):
        r = self.client.get("/r/not-a-real-link")
        self.assertEqual(r.headers.get("x-robots-tag"), "noindex, nofollow")
        self.assertEqual(r.headers.get("x-content-type-options"), "nosniff")

    def test_nothing_in_the_portal_frames_a_page(self):
        from pathlib import Path
        root = Path(webapp.__file__).parent
        for f in [*root.glob("templates/*.html"), *root.glob("static/*.js"),
                  *root.glob("report/src/*")]:
            self.assertNotIn("<iframe", f.read_text(encoding="utf-8").lower(), f)

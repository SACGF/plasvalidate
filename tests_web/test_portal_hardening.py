"""Four small hardening fixes from the portal review.

- The run-level labels were inserted straight after <head>, ahead of <meta charset>, so a
  downloaded report could be read in the wrong encoding before the browser saw the charset.
- A FASTQ whose name starts with a dot passed the upload filter, but the pipeline skips
  hidden files, so a folder of them failed at finalize with an error naming the server path.
- An ID beyond the database's integers (/samples/<huge>/...) was a 500 (SQLite raises
  OverflowError binding it); it is now the 404 any missing ID gets.
- Pages carried no X-Content-Type-Options or frame-ancestors policy. Nothing in the portal
  frames a page (the report's plasmid map is drawn inline), so frames are same-origin only.
  (The CSP has since grown into a full policy: tests_web.test_security_headers.)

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

    def test_an_old_report_opens_at_a_position(self):
        """#39: a report baked before #pos= gets the handler as it is served, once."""
        html = "<html><head></head><body><p>r</p></body></html>"
        out = reporting.with_goto(html)
        self.assertIn("window.pvHashGoto=function", out)
        self.assertLess(out.index("pvHashGoto"), out.index("</body>"))
        self.assertEqual(reporting.with_goto(out), out)
        from plasvalidate.report import generate_report
        from pathlib import Path
        tpl = Path(generate_report.__file__).with_name("report_template.html").read_text()
        self.assertIn("pvHashGoto", tpl)                     # a new one has its own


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

    def test_a_name_too_long_for_the_filesystem_is_a_400(self):
        # past 255 bytes the server couldn't create the file (ENAMETOOLONG): a 500
        # 306, 266 and 253 bytes: the last fits only while it is stored as sent, and a plain
        # FASTQ is gzipped on arrival once the disk fills
        for name in ("a" * 300 + ".fastq", "é" * 130 + ".fastq", "a" * 247 + ".fastq"):
            for url in ("/demo/upload", "/runs/upload"):
                if url == "/runs/upload":
                    user = models.User(email=f"long{len(name)}@t.test", password_hash="x")
                    self.db.add(user)
                    self.db.commit()
                    webapp.app.dependency_overrides[auth.current_user] = lambda u=user: u
                    self.addCleanup(webapp.app.dependency_overrides.clear)
                token = self.client.post(url).json()["token"]
                with self.subTest(name=name[:10], url=url):
                    r = self._send(f"{url}/{token}/file", "barcode01/" + name)
                    self.assertEqual(r.status_code, 400, r.text[:200])
                    detail = r.json()["detail"]
                    self.assertIn("255 bytes", detail)
                    self.assertNotIn(str(settings.data_dir), detail)
                    self.assertLess(len(detail), 300)

    def test_a_gzipped_name_of_255_bytes_is_kept(self):
        # a gzipped file is stored as sent, so it was charged 3 bytes of ".gz" it never gets
        token = self.client.post("/demo/upload").json()["token"]
        import gzip
        name = "a" * 246 + ".fastq.gz"              # 255 bytes
        r = self.client.post(f"/demo/upload/{token}/file", data={"relpath": "barcode01/" + name},
                             files={"file": (name, gzip.compress(b"@r\nACGT\n+\nIIII\n"),
                                             "application/octet-stream")})
        self.assertEqual(r.status_code, 200, r.text[-200:])

    def test_a_long_name_that_fits_is_kept(self):
        token = self.client.post("/demo/upload").json()["token"]
        name = "a" * 240 + ".fastq"                 # 246 bytes, 249 if gzipped on arrival
        r = self._send(f"/demo/upload/{token}/file", "barcode01/" + name)
        self.assertEqual(r.status_code, 200, r.text[:200])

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


# Integer path IDs that are not plain ASCII digits in the database's range. Each was a 500:
# '²' passes str.isdigit() but int() refuses it, and the rest parse to an integer SQLite
# can't bind (OverflowError). A digit string past Python's int() limit too.
_BAD_IDS = ("%C2%B2", "%D9%A1%D9%A2", "-99999999999999999999", "+99999999999999999999",
            "9_999_999_999_999_999_999", "%2099999999999999999999", "99999999999999999999.0",
            "1e30", "abc", "0", "-1", "9" * 5000)


class BadIdTest(HugeIdTest):
    """Every integer path parameter parses safely: anything that isn't a whole number from 1 to
    the database's largest ID is the 404 a missing ID gets, never a 500."""

    def test_a_bad_id_signed_in_is_a_404(self):
        for raw in _BAD_IDS:
            for url in (f"/samples/{raw}/report", f"/runs/{raw}", f"/runs/{raw}/samplesheet",
                        f"/samples/{self.sample.id}/reference-validation/{raw}/report",
                        f"/samples/{raw}/size/6000/report",
                        f"/samples/{self.sample.id}/size/{raw}/report",
                        f"/configurations/{raw}"):
                with self.subTest(url=url[:90]):
                    self.assertEqual(self.client.get(url).status_code, 404)
            for url in (f"/samples/{raw}/set-alias", f"/configurations/{raw}",
                        f"/configurations/{raw}/delete"):
                with self.subTest(post=url[:90]):
                    r = self.client.post(url, data={"alias": "x"})
                    self.assertEqual(r.status_code, 404)

    def test_a_bad_id_signed_out_is_never_a_500(self):
        webapp.app.dependency_overrides.clear()
        for raw in _BAD_IDS:
            for url in (f"/samples/{raw}/report", f"/r/{raw}", f"/r/run/{raw}",
                        f"/r/{raw}/report-data", f"/r/run/{raw}/status",
                        f"/r/{raw}/size/6000/report", f"/r/{raw}/size/{raw}/report",
                        f"/configurations/{raw}"):
                with self.subTest(url=url[:90]):
                    self.assertIn(self.client.get(url).status_code, (302, 401, 404))
            with self.subTest(post=raw[:40]):
                self.assertIn(self.client.post(f"/demo/compare/{raw}").status_code,
                              (400, 404, 422))

    def test_a_bad_size_on_a_shared_sample_is_a_404(self):
        self.sample.public_id = "a" * 32
        self.db.commit()
        webapp.app.dependency_overrides.clear()
        for raw in _BAD_IDS:
            with self.subTest(raw=raw[:40]):
                r = self.client.get(f"/r/{'a' * 32}/size/{raw}/report")
                self.assertEqual(r.status_code, 404)

    def test_the_range_is_checked_before_the_database_sees_it(self):
        # SQLite holds 64-bit integers, so 2**31 or 0 reach it as a plain miss; Postgres's
        # INTEGER refuses 2**31. The guard itself refuses both.
        from types import SimpleNamespace
        from fastapi import HTTPException
        route = next(r for r in webapp.app.routes
                     if getattr(r, "path", "") == "/samples/{sample_id}/report")
        for raw, ok in (("1", True), (str(2 ** 31 - 1), True), (str(2 ** 31), False),
                        ("0", False), ("0001", True)):
            req = SimpleNamespace(scope={"route": route}, path_params={"sample_id": raw})
            with self.subTest(raw=raw):
                if ok:
                    webapp._ids_in_range(req)
                else:
                    with self.assertRaises(HTTPException) as cm:
                        webapp._ids_in_range(req)
                    self.assertEqual(cm.exception.status_code, 404)

    def test_an_overflow_anywhere_is_a_404(self):
        @webapp.app.get("/_test_overflow")
        def _boom():
            raise OverflowError("Python int too large to convert to SQLite INTEGER")
        self.addCleanup(webapp.app.router.routes.pop)
        r = self.client.get("/_test_overflow")
        self.assertEqual(r.status_code, 404)


class NewerFastApiTest(HugeIdTest):
    """The ID guard read each route's integer path parameters through FastAPI's private
    get_flat_dependant, which FastAPI 0.142 removed: on a fresh install every page with an ID
    in its path was a 500. It walks the route's dependencies itself now."""

    def setUp(self):
        super().setUp()
        import fastapi.dependencies.utils as fdu
        self._fdu = fdu
        self._had = getattr(fdu, "get_flat_dependant", None)
        webapp._INT_PATH_PARAMS.clear()
        self.addCleanup(webapp._INT_PATH_PARAMS.clear)

    def _without_the_private_helper(self):
        if self._had is not None:
            delattr(self._fdu, "get_flat_dependant")
            self.addCleanup(setattr, self._fdu, "get_flat_dependant", self._had)

    def test_ids_still_parse_without_fastapis_private_helper(self):
        self._without_the_private_helper()
        self.assertEqual(self.client.get(f"/runs/{self.run.id}").status_code, 200)
        for raw in ("abc", "0", str(2 ** 31)):
            with self.subTest(raw=raw):
                self.assertEqual(self.client.get(f"/runs/{raw}").status_code, 404)
                self.assertEqual(
                    self.client.get(f"/samples/{self.sample.id}/size/{raw}/report").status_code,
                    404)

    def test_an_id_taken_by_a_dependency_is_checked_too(self):
        from fastapi import Depends

        def _thing(thing_id: int):
            return thing_id

        @webapp.app.get("/_test_dep/{thing_id}")
        def _route(t: int = Depends(_thing)):
            return {"t": t}
        self.addCleanup(webapp.app.router.routes.pop)
        self._without_the_private_helper()
        self.assertEqual(self.client.get("/_test_dep/7").status_code, 200)
        self.assertEqual(self.client.get(f"/_test_dep/{2 ** 31}").status_code, 404)

    def test_every_route_finds_the_same_integer_parameters_as_fastapi(self):
        if self._had is None:
            self.skipTest("this FastAPI has no get_flat_dependant to compare with")
        for route in webapp.app.routes:
            dependant = getattr(route, "dependant", None)
            if dependant is None:
                continue
            expected = frozenset(p.alias for p in self._had(dependant).path_params
                                 if p.field_info.annotation is int)
            with self.subTest(path=route.path):
                self.assertEqual(webapp._int_path_params(route), expected)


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
            # the full policy is pinned in tests_web.test_security_headers
            self.assertEqual(r.headers.get("content-security-policy"), (
                "default-src 'self'; script-src 'self' 'unsafe-inline'; "
                "style-src 'self' 'unsafe-inline'; img-src 'self' data:; connect-src 'self'; "
                "font-src 'self'; object-src 'none'; base-uri 'none'; form-action 'self'; "
                "frame-src 'none'; frame-ancestors 'self'"), url)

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

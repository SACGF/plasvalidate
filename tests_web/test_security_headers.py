"""The security headers every portal response carries, and the routes that set their own.

From the rendering and headers review (area C):

- C-10: the header layer replaced any header a route set itself, so no page could have its
  own policy. It now adds each header only when the response lacks it.
- C-1: the bundled demo plasmid map rendered inline on the portal, so the Bokeh script it
  loads from cdn.bokeh.org ran on the portal's origin with a signed-in visitor's cookies.
  It now downloads, like a user's own map.
- C-3: the CSP was frame-ancestors only. It now limits scripts, styles, images, fetches,
  fonts, forms, frames, plugins and <base> to the portal itself (inline script and style
  are still allowed); a scan of the templates, static files and report sources checks that
  nothing the portal uses needs another origin.
- C-2: Strict-Transport-Security, only when the portal runs HTTPS-only, max-age from
  PLASVALIDATE_HSTS_MAX_AGE (one day by default), never includeSubDomains or preload.
- C-6: Referrer-Policy same-origin everywhere; no-referrer (and X-Robots-Tag) on the share
  routes and on the no-login design upload, whose path carries a share token.
- C-5: Cache-Control no-store on everything a route doesn't cache itself, except /static.
- C-11: Permissions-Policy and Cross-Origin-Opener-Policy.

Run (web env, repo root):  python -m unittest tests_web.test_security_headers -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import os
import re
import unittest
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient
from starlette.applications import Starlette
from starlette.responses import PlainTextResponse
from starlette.routing import Route

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth
from plasvalidate.config import load_settings, settings

CSP = ("default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; "
       "img-src 'self' data:; connect-src 'self'; font-src 'self'; object-src 'none'; "
       "base-uri 'none'; form-action 'self'; frame-src 'none'; frame-ancestors 'self'")
PAGES = ("/", "/demo", "/demo/report", "/login", "/guide", "/privacy", "/no-such-page",
         "/r/not-a-real-link", "/static/app.css", "/api/jobs")
ROOT = Path(webapp.__file__).parent


class _Client(PortalTest):
    def setUp(self):
        super().setUp()
        self._orig_share_max = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0                 # keep the share throttle (Redis) out of it
        self.addCleanup(setattr, auth, "SHARE_MAX_LOOKUPS", self._orig_share_max)
        self.client = TestClient(webapp.app, raise_server_exceptions=False,
                                 follow_redirects=False)
        self.addCleanup(self.client.close)


class RouteHeadersWinTest(unittest.TestCase):
    """C-10: a header the route set is left alone; only missing ones are added."""

    def _client(self, headers):
        def page(_request):
            return PlainTextResponse("x", headers=headers)
        inner = Starlette(routes=[Route("/p", page), Route("/static/f", page)])
        client = TestClient(webapp._SecurityHeaders(inner))
        self.addCleanup(client.close)
        return client

    def test_a_routes_own_policy_and_caching_are_kept(self):
        r = self._client({"Content-Security-Policy": "sandbox; default-src 'none'",
                          "Referrer-Policy": "no-referrer",
                          "Cache-Control": "public, max-age=60"}).get("/p")
        self.assertEqual(r.headers["content-security-policy"], "sandbox; default-src 'none'")
        self.assertEqual(r.headers["referrer-policy"], "no-referrer")
        self.assertEqual(r.headers["cache-control"], "public, max-age=60")
        self.assertEqual(r.headers["x-content-type-options"], "nosniff")     # still added
        for name in ("content-security-policy", "referrer-policy", "cache-control"):
            self.assertEqual(len(r.headers.get_list(name)), 1, name)       # not doubled

    def test_missing_ones_are_added(self):
        r = self._client({}).get("/p")
        self.assertEqual(r.headers["content-security-policy"], CSP)
        self.assertEqual(r.headers["referrer-policy"], "same-origin")
        self.assertEqual(r.headers["cache-control"], "no-store")

    def test_static_files_are_not_marked_no_store(self):
        self.assertNotIn("cache-control", self._client({}).get("/static/f").headers)


class EveryResponseTest(_Client):
    def test_the_policy_headers_are_on_every_response(self):
        for url in PAGES:
            r = self.client.get(url)
            with self.subTest(url=url):
                self.assertEqual(r.headers.get("content-security-policy"), CSP)
                self.assertEqual(r.headers.get("x-content-type-options"), "nosniff")
                self.assertEqual(r.headers.get("permissions-policy"),
                                 "camera=(), microphone=(), geolocation=(), payment=()")
                self.assertEqual(r.headers.get("cross-origin-opener-policy"), "same-origin")

    def test_referrer_policy_same_origin_outside_the_share_routes(self):
        for url in ("/", "/demo", "/login", "/guide", "/privacy", "/demo/report"):
            with self.subTest(url=url):
                r = self.client.get(url)
                self.assertEqual(r.headers.get("referrer-policy"), "same-origin")
                self.assertIsNone(r.headers.get("x-robots-tag"))

    def test_no_referrer_on_the_share_routes_and_the_design_upload(self):
        for r in (self.client.get("/r/not-a-real-link"), self.client.get("/r"),
                  self.client.post("/demo/compare/AAAAAAAAAAAAAAAAAAAAAA", files={
                      "full_fasta": ("d.fasta", b">d\nACGT\n", "text/plain")})):
            with self.subTest(url=str(r.request.url)):
                self.assertEqual(r.headers.get_list("referrer-policy"), ["no-referrer"])
                self.assertEqual(r.headers.get("x-robots-tag"), "noindex, nofollow")


class CachingTest(_Client):
    def test_dynamic_responses_are_not_stored(self):
        for url in ("/", "/demo", "/login", "/guide", "/privacy", "/api/jobs", "/dashboard",
                    "/r/not-a-real-link", "/no-such-page"):
            with self.subTest(url=url):
                self.assertEqual(self.client.get(url).headers.get("cache-control"), "no-store")

    def test_static_files_keep_their_validators(self):
        r = self.client.get("/static/app.css")
        self.assertEqual(r.status_code, 200)
        self.assertIsNone(r.headers.get("cache-control"))
        self.assertTrue(r.headers.get("etag"))

    def test_the_bundled_demo_files_keep_their_public_caching(self):
        for url in ("/demo/report", "/demo/report?download=1", "/demo/download/fasta",
                    "/demo/download/map"):
            with self.subTest(url=url):
                r = self.client.get(url)
                self.assertEqual(r.status_code, 200)
                self.assertEqual(r.headers.get_list("cache-control"), ["public, max-age=300"])
        again = self.client.get("/demo/download/map",
                                headers={"if-none-match": r.headers["etag"]})
        self.assertEqual(again.status_code, 304)


class DemoMapTest(_Client):
    """C-1: the demo map downloads; the portal never renders the Bokeh page itself."""

    def test_the_demo_map_is_an_attachment(self):
        r = self.client.get("/demo/download/map")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.headers["content-disposition"],
                         'attachment; filename="barcode01.plasmid_map.html"')
        self.assertTrue(r.headers["content-type"].startswith("text/html"))
        self.assertNotIn("cdn.bokeh.org", r.text)           # BokehJS inside it (1.3.1)
        self.assertIn("Bokeh", r.text)

    def test_every_demo_file_downloads(self):
        for kind, (name, _type) in webapp._DEMO_FILES.items():
            with self.subTest(kind=kind):
                r = self.client.get(f"/demo/download/{kind}")
                self.assertEqual(r.headers.get("content-disposition"),
                                 f'attachment; filename="{name}"')

    def test_the_example_report_still_renders_and_downloads(self):
        self.assertNotIn("content-disposition", self.client.get("/demo/report").headers)
        r = self.client.get("/demo/report?download=1")
        self.assertEqual(r.headers.get("content-disposition"),
                         'attachment; filename="plasvalidate_example_report.html"')


class HstsTest(_Client):
    def _set(self, **values):
        for name, value in values.items():          # Settings is unhashable: not _patch
            patcher = mock.patch.object(settings, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)

    def test_not_sent_over_plain_http(self):
        self._set(session_https_only=False)
        self.assertIsNone(self.client.get("/").headers.get("strict-transport-security"))

    def test_sent_when_https_only_with_a_one_day_default(self):
        self._set(session_https_only=True, hsts_max_age=86400)
        for url in ("/", "/static/app.css", "/r/not-a-real-link", "/demo/download/map"):
            with self.subTest(url=url):
                self.assertEqual(self.client.get(url).headers.get("strict-transport-security"),
                                 "max-age=86400")

    def test_the_operator_sets_the_max_age(self):
        self._set(session_https_only=True, hsts_max_age=31536000)
        value = self.client.get("/").headers.get("strict-transport-security")
        self.assertEqual(value, "max-age=31536000")
        self.assertNotIn("includeSubDomains", value)
        self.assertNotIn("preload", value)

    def test_the_environment_sets_it(self):
        for raw, want in (("", 86400), ("31536000", 31536000), ("soon", 86400), ("-5", 0)):
            with self.subTest(raw=raw), mock.patch.dict(os.environ,
                                                         {"PLASVALIDATE_HSTS_MAX_AGE": raw}):
                self.assertEqual(load_settings().hsts_max_age, want)
        with mock.patch.dict(os.environ):
            os.environ.pop("PLASVALIDATE_HSTS_MAX_AGE", None)
            self.assertEqual(load_settings().hsts_max_age, 86400)


class NothingNeedsAnotherOriginTest(unittest.TestCase):
    """C-3: the CSP allows only the portal's own origin (and data: images). Guard that the
    templates, static files and the report sources keep to that, so the policy breaks
    nothing the portal ships."""

    def _sources(self):
        files = [*ROOT.glob("templates/*.html"), *ROOT.glob("static/*.js"),
                 *ROOT.glob("static/*.css"), *ROOT.glob("report/src/*")]
        self.assertTrue(files)
        return [(f, f.read_text(encoding="utf-8")) for f in files]

    def test_no_script_style_image_font_or_frame_from_elsewhere(self):
        loads = re.compile(r"""<(?:script|img|iframe|frame|embed|object|source|audio|video)\b[^>]*"""
                           r"""\bsrc\s*=\s*["']?\s*(?:https?:)?//"""
                           r"""|<link\b[^>]*\bhref\s*=\s*["']?\s*(?:https?:)?//"""
                           r"""|url\(\s*["']?\s*(?:https?:)?//|@import""", re.I)
        for f, text in self._sources():
            with self.subTest(file=f.name):
                self.assertIsNone(loads.search(text))

    def test_no_fetch_worker_or_blob_to_elsewhere(self):
        bad = re.compile(r"""fetch\(\s*["'`]\s*(?:https?:)?//|new\s+(?:Shared)?Worker\b|"""
                         r"""serviceWorker|blob:|createObjectURL|WebSocket|EventSource|"""
                         r"""data:font|@font-face""", re.I)
        for f, text in self._sources():
            with self.subTest(file=f.name):
                self.assertIsNone(bad.search(text))

    def test_every_form_posts_to_the_portal(self):
        action = re.compile(r"""\b(?:form)?action\s*=\s*["']([^"']*)["']""", re.I)
        for f, text in self._sources():
            for target in action.findall(text):
                with self.subTest(file=f.name, action=target):
                    self.assertTrue(target.startswith(("/", "{{")), target)

    def test_data_images_are_the_only_other_source(self):
        # img-src allows data: for the select chevron; no other data: URL is loaded. The one
        # exception is not loaded: a report opened as a saved file (no portal, no CSP) offers
        # its sequence as a FASTA download link, data:text/plain, made only on file://.
        for f, text in self._sources():
            for m in re.finditer(r"data:([a-z]+/[a-z0-9.+-]+)", text, re.I):
                with self.subTest(file=f.name, type=m.group(1)):
                    if f.name == "report.js" and m.group(1) == "text/plain":
                        self.assertIn("t.download=name", text[m.end():m.end() + 200])
                        continue
                    self.assertTrue(m.group(1).startswith("image/"))


if __name__ == "__main__":
    unittest.main()

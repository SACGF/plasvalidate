"""Portal share-link tests: the login-free ``/r/<public_id>`` read/download-only family.

Sharing is PER REPORT (per sample): a sample's own ``public_id`` addresses exactly that one
report and its own downloads - never a sibling sample in the same run, and never a run-wide
listing (there is none). Exercises the real FastAPI app over a temp SQLite DB (via the shared
harness) with a ``TestClient`` and NO session, covering:
  * a valid sample public_id serves report / report.html / export / report-data / download,
  * the report's baked links are rewritten onto the per-report token routes,
  * a wrong / malformed / absent token is an opaque 404,
  * a sample's token exposes ONLY that sample: a sibling in the SAME run (and its id/token) is
    unreachable through it, and there is no run listing (the IDOR guarantee),
  * no mutation route is reachable under ``/r/`` (the whole family is GET-only),
  * the security hardening (X-Robots-Tag, Referrer-Policy, robots.txt, noindex meta),
  * the owner's run page surfaces each report's own share link, not a run-level one,
  * and that the owner-gated routes still require a session.

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

import os
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as app_mod, auth, models
from plasvalidate.config import settings

from tests_web.harness import PortalTest


class ShareLinkTest(PortalTest):
    def setUp(self):
        super().setUp()
        # Disable the per-IP share throttle for deterministic tests (and to keep Redis out of
        # the test path entirely - the <=0 guard short-circuits before any Redis call).
        self._orig_share_max = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", self._orig_share_max))
        # No context manager -> startup events (watchdog loop) don't run; follow_redirects off
        # so an owner-route 401->/login redirect isn't mistaken for a 200.
        self.client = TestClient(app_mod.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _bake(self, run, s):
        """Lay down one sample's baked report + a FASTA deliverable in the owner-keyed
        deliverables tree, exactly as the pipeline leaves them, with per-sample content so the
        tests can tell one report's bytes from another's."""
        job = s.job
        job.verdict = "PASS"
        job.length = 5000
        ddir = settings.user_deliverables_dir(run.owner_id) / f"run{run.id}" / s.barcode
        ddir.mkdir(parents=True, exist_ok=True)
        # A baked report carries owner-gated /samples/<id>/... links (download + size); the
        # share view must rewrite them onto the per-report token routes.
        (ddir / "report.html").write_text(
            "<html><head><title>r</title></head><body>"
            f"<h1>Report body for {s.alias}</h1>"
            f"<a href='/samples/{s.id}/download/fasta'>FASTA</a></body></html>",
            encoding="utf-8",
        )
        (ddir / f"{s.alias}.final.fasta").write_text(f">{s.alias}\nACGT{s.id}\n", encoding="utf-8")
        job.deliverables_path = str(ddir)

    def _finished_run(self, n=1):
        """A submitted run with *n* finished (DONE) samples, each with a baked report + FASTA.
        Returns (run, [samples])."""
        run, samples = self.make_run(n, job_status=models.JOB_DONE)
        run.submitted = True
        for s in samples:
            self._bake(run, s)
        self.db.commit()
        return run, samples

    # -- happy path: no session needed ---------------------------------------
    def test_report_served_without_session(self):
        run, [s] = self._finished_run()
        r = self.client.get(f"/r/{s.public_id}")
        self.assertEqual(r.status_code, 200)
        self.assertIn(f"Report body for {s.alias}", r.text)
        # The baked /samples/<id>/ link is rewritten onto the per-report token route; the raw
        # owner link is gone (it would 404 for an anonymous viewer).
        self.assertIn(f"/r/{s.public_id}/download/fasta", r.text)
        self.assertNotIn(f"/samples/{s.id}/download/fasta", r.text)
        # Share chrome: un-indexable meta; no dashboard/back-link leaks the owner's console.
        self.assertIn('name="robots"', r.text)
        self.assertNotIn('href="/dashboard"', r.text)

    def test_report_html_export_report_data_download_without_session(self):
        run, [s] = self._finished_run()
        rh = self.client.get(f"/r/{s.public_id}/report.html")
        self.assertEqual(rh.status_code, 200)
        self.assertIn("attachment", rh.headers.get("content-disposition", ""))

        ex = self.client.get(f"/r/{s.public_id}/export")
        self.assertEqual(ex.status_code, 200)
        self.assertEqual(ex.headers.get("content-type"), "application/zip")

        rd = self.client.get(f"/r/{s.public_id}/report-data")
        self.assertEqual(rd.status_code, 200)
        self.assertTrue(rd.json().get("_done"))

        dl = self.client.get(f"/r/{s.public_id}/download/fasta")
        self.assertEqual(dl.status_code, 200)
        self.assertIn(f"ACGT{s.id}", dl.text)

    # -- opaque 404s ---------------------------------------------------------
    def test_wrong_and_malformed_tokens_404(self):
        run, [s] = self._finished_run()
        # A well-formed but wrong token: no such sample.
        wrong = "A" * 22
        self.assertEqual(self.client.get(f"/r/{wrong}").status_code, 404)
        self.assertEqual(self.client.get(f"/r/{wrong}/export").status_code, 404)
        self.assertEqual(self.client.get(f"/r/{wrong}/download/fasta").status_code, 404)
        # A malformed token (too short / bad chars) is rejected before any DB hit -> 404.
        self.assertEqual(self.client.get("/r/short").status_code, 404)
        self.assertEqual(self.client.get("/r/bad*token!!/export").status_code, 404)

    # -- the IDOR guarantee: a token exposes ONLY its own report -------------
    def test_sibling_in_same_run_unreachable_via_token(self):
        """A sample's token must not expose any other sample in the SAME run. Because every
        share URL is addressed by the sample's OWN token (no sample_id in the path), a sibling
        is reachable only by its own separate token - and there is no run-wide listing."""
        run, [s1, s2] = self._finished_run(2)
        self.assertEqual(s1.run_id, s2.run_id)                 # same run

        r1 = self.client.get(f"/r/{s1.public_id}")
        self.assertEqual(r1.status_code, 200)
        self.assertIn(f"Report body for {s1.alias}", r1.text)
        # s1's page never mentions s2: not its report, not its token, not a link to it.
        self.assertNotIn(f"Report body for {s2.alias}", r1.text)
        self.assertNotIn(s2.public_id, r1.text)
        self.assertNotIn(f"/r/{s2.public_id}", r1.text)
        # s1's token serves s1's OWN FASTA, and there is no way to pull s2's bytes through it.
        d1 = self.client.get(f"/r/{s1.public_id}/download/fasta")
        self.assertIn(f"ACGT{s1.id}", d1.text)
        self.assertNotIn(f"ACGT{s2.id}", d1.text)
        # s2 is reachable ONLY by its own token (which serves s2's report, not s1's).
        r2 = self.client.get(f"/r/{s2.public_id}")
        self.assertEqual(r2.status_code, 200)
        self.assertIn(f"Report body for {s2.alias}", r2.text)
        self.assertNotIn(f"Report body for {s1.alias}", r2.text)

    def test_no_run_scoped_sample_route(self):
        """The retired run-then-sample URL shape (`/r/<token>/s/<id>/...`) is gone: a raw
        integer sample id grants nothing, whether appended to a real token or not."""
        run, [s1, s2] = self._finished_run(2)
        for path in (
            f"/r/{s1.public_id}/s/{s2.id}/report",
            f"/r/{s1.public_id}/s/{s1.id}/report",
            f"/r/{s1.public_id}/s/{s2.id}/download/fasta",
        ):
            self.assertEqual(self.client.get(path).status_code, 404, path)

    def test_sample_from_other_run_only_via_own_token(self):
        run_a, [sa] = self._finished_run()
        run_b, [sb] = self._finished_run()
        # sa's token never serves sb, and vice versa; each is reachable only by its own token.
        ra = self.client.get(f"/r/{sa.public_id}")
        self.assertEqual(ra.status_code, 200)
        self.assertIn(f"Report body for {sa.alias}", ra.text)
        self.assertNotIn(sb.public_id, ra.text)
        self.assertEqual(self.client.get(f"/r/{sb.public_id}").status_code, 200)

    # -- no mutation via a token route ---------------------------------------
    def test_share_family_is_get_only(self):
        """Every registered route under /r/ is GET-only: no POST/PUT/DELETE surface exists in
        the token family, so mutation simply isn't addressable there."""
        for route in app_mod.app.routes:
            path = getattr(route, "path", "")
            methods = getattr(route, "methods", None)
            if path == "/r" or path.startswith("/r/"):
                self.assertTrue(methods.issubset({"GET", "HEAD"}),
                                f"{path} exposes non-GET methods: {methods}")

    def test_mutation_urls_not_reachable_via_token(self):
        run, [s] = self._finished_run()
        # POST to a share route -> 405 (method not allowed); the mutation verbs aren't wired.
        self.assertEqual(self.client.post(f"/r/{s.public_id}").status_code, 405)
        self.assertEqual(self.client.post(f"/r/{s.public_id}/export").status_code, 405)
        # A would-be mutation path under the token has no route at all -> 404/405.
        for path in (
            f"/r/{s.public_id}/rerun-size/5000",
            f"/r/{s.public_id}/set-config",
            f"/r/{s.public_id}/delete",
            f"/r/{s.public_id}/submit",
        ):
            self.assertIn(self.client.get(path).status_code, (404, 405), path)
            self.assertIn(self.client.post(path).status_code, (404, 405), path)

    # -- prod X-Accel streaming path stays owner-keyed -----------------------
    def test_xaccel_redirect_includes_owner_keyed_segment(self):
        """With PLASVALIDATE_XACCEL_PREFIX set (the documented prod streaming path), the
        internal X-Accel-Redirect URI must be the file's path RELATIVE to data_dir, INCLUDING
        the user/<owner_id>/deliverables segment. NGINX cannot inject the per-sample owner id,
        so an owner-less tail resolves to a nonexistent path and every download 404s on deploy
        while the local FileResponse path (no env var) still passes."""
        run, [s] = self._finished_run()
        prefix = "/_protected_deliverables"
        with mock.patch.dict(os.environ, {"PLASVALIDATE_XACCEL_PREFIX": prefix}):
            r = self.client.get(f"/r/{s.public_id}/download/fasta")
        self.assertEqual(r.status_code, 200)
        internal = r.headers.get("x-accel-redirect")
        self.assertIsNotNone(internal)
        # The internal path must be data_dir-relative and owner-keyed, matching where the file
        # actually lives (settings.user_deliverables_dir(owner)/run<id>/<barcode>/<file>).
        tail = f"user/{run.owner_id}/deliverables/run{run.id}/{s.barcode}/{s.alias}.final.fasta"
        self.assertEqual(internal, f"{prefix}/{tail}")
        # And it must NOT be the old owner-less path that 404s in prod.
        self.assertNotEqual(
            internal, f"{prefix}/run{run.id}/{s.barcode}/{s.alias}.final.fasta")

    # -- security hardening --------------------------------------------------
    def test_security_headers_on_share_responses(self):
        run, [s] = self._finished_run()
        for url in (f"/r/{s.public_id}", f"/r/{s.public_id}/export",
                    f"/r/{'A' * 22}"):   # even the 404 is marked un-indexable
            resp = self.client.get(url)
            self.assertEqual(resp.headers.get("x-robots-tag"), "noindex, nofollow", url)
            self.assertEqual(resp.headers.get("referrer-policy"), "no-referrer", url)

    def test_robots_txt_disallows_share_routes(self):
        r = self.client.get("/robots.txt")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Disallow: /r/", r.text)

    # -- owner's run page surfaces PER-REPORT share links --------------------
    def test_owner_run_page_report_link_is_the_public_hash(self):
        run, [s1, s2] = self._finished_run(2)
        user = self.db.get(models.User, run.owner_id)
        app_mod.app.dependency_overrides[auth.current_user] = lambda: user
        self.addCleanup(app_mod.app.dependency_overrides.clear)
        r = self.client.get(f"/runs/{run.id}")
        self.assertEqual(r.status_code, 200)
        # The report's canonical link IS the public hash now - opening it and sharing it are the
        # same /r/{public_id} URL. The owner-route report link is no longer emitted on the row.
        self.assertIn(f'href="/r/{s1.public_id}" target="_blank">Report', r.text)
        self.assertIn(f'href="/r/{s2.public_id}" target="_blank">Report', r.text)
        self.assertNotIn(f'href="/samples/{s1.id}/report"', r.text)
        self.assertNotIn(f'href="/samples/{s2.id}/report"', r.text)
        # A compact "Copy link" convenience action still surfaces the same hash link.
        self.assertIn(f'data-share="/r/{s1.public_id}"', r.text)
        self.assertIn(f'data-share="/r/{s2.public_id}"', r.text)
        # Management stays owner-gated on the run page (downloads keep the owner routes).
        self.assertIn(f'/samples/{s1.id}/download/fasta', r.text)
        # The retired run-level share affordance is gone (no run token surfaced anywhere).
        self.assertNotIn(run.public_id, r.text)
        self.assertNotIn('id="sharelink"', r.text)

    # -- owner routes unchanged: still gated ---------------------------------
    def test_owner_routes_still_require_session(self):
        run, [s] = self._finished_run()
        # No session -> not 200 (401 JSON or a 302 to /login, depending on Accept).
        r = self.client.get(f"/samples/{s.id}/report")
        self.assertNotEqual(r.status_code, 200)
        self.assertIn(r.status_code, (401, 302, 307))

"""Portal share-link tests: the login-free ``/r/<public_id>`` read/download-only family.

Exercises the real FastAPI app over a temp SQLite DB (via the shared harness) with a
``TestClient`` and NO session, covering:
  * a valid public_id serves report / report.html / export / report-data / download,
  * the report's baked links are rewritten onto the token routes,
  * a wrong / malformed / absent token is an opaque 404,
  * a sample_id from a DIFFERENT run under a valid token is 404 (the token, not the id,
    grants access),
  * no mutation route is reachable under ``/r/`` (the whole family is GET-only),
  * the security hardening (X-Robots-Tag, Referrer-Policy, robots.txt, noindex meta),
  * and that the owner-gated routes still require a session.

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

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

    def _finished_run(self):
        """A submitted run with one finished (DONE) sample whose baked report + a FASTA
        deliverable sit in the owner-keyed deliverables tree, exactly as the pipeline leaves
        them. Returns (run, sample)."""
        run, [s] = self.make_run(1, job_status=models.JOB_DONE)
        run.submitted = True
        job = s.job
        job.verdict = "PASS"
        job.length = 5000
        ddir = settings.user_deliverables_dir(run.owner_id) / f"run{run.id}" / s.barcode
        ddir.mkdir(parents=True, exist_ok=True)
        # A baked report carries owner-gated /samples/<id>/... links (download + size); the
        # share view must rewrite them onto the token routes.
        (ddir / "report.html").write_text(
            "<html><head><title>r</title></head><body><h1>Report body</h1>"
            f"<a href='/samples/{s.id}/download/fasta'>FASTA</a></body></html>",
            encoding="utf-8",
        )
        (ddir / f"{s.alias}.final.fasta").write_text(">x\nACGT\n", encoding="utf-8")
        job.deliverables_path = str(ddir)
        self.db.commit()
        return run, s

    # -- happy path: no session needed ---------------------------------------
    def test_report_served_without_session(self):
        run, s = self._finished_run()
        r = self.client.get(f"/r/{run.public_id}/s/{s.id}/report")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Report body", r.text)
        # The baked /samples/<id>/ link is rewritten onto the token route; the raw owner link
        # is gone (it would 404 for an anonymous viewer).
        self.assertIn(f"/r/{run.public_id}/s/{s.id}/download/fasta", r.text)
        self.assertNotIn(f"/samples/{s.id}/download/fasta", r.text)
        # Share chrome: un-indexable meta + the public back-link to the run view.
        self.assertIn('name="robots"', r.text)
        self.assertIn(f'href="/r/{run.public_id}"', r.text)

    def test_report_html_export_report_data_without_session(self):
        run, s = self._finished_run()
        rh = self.client.get(f"/r/{run.public_id}/s/{s.id}/report.html")
        self.assertEqual(rh.status_code, 200)
        self.assertIn("attachment", rh.headers.get("content-disposition", ""))

        ex = self.client.get(f"/r/{run.public_id}/s/{s.id}/export")
        self.assertEqual(ex.status_code, 200)
        self.assertEqual(ex.headers.get("content-type"), "application/zip")

        rd = self.client.get(f"/r/{run.public_id}/s/{s.id}/report-data")
        self.assertEqual(rd.status_code, 200)
        self.assertTrue(rd.json().get("_done"))

        dl = self.client.get(f"/r/{run.public_id}/s/{s.id}/download/fasta")
        self.assertEqual(dl.status_code, 200)
        self.assertIn("ACGT", dl.text)

        whole = self.client.get(f"/r/{run.public_id}/export")
        self.assertEqual(whole.status_code, 200)
        self.assertEqual(whole.headers.get("content-type"), "application/zip")

    def test_public_run_view_lists_sample(self):
        run, s = self._finished_run()
        r = self.client.get(f"/r/{run.public_id}")
        self.assertEqual(r.status_code, 200)
        self.assertIn(s.alias, r.text)
        self.assertIn(f"/r/{run.public_id}/s/{s.id}/report", r.text)
        # honest, plain-language notice
        self.assertIn("Anyone with this link", r.text)

    # -- opaque 404s ---------------------------------------------------------
    def test_wrong_and_malformed_tokens_404(self):
        run, s = self._finished_run()
        # A well-formed but wrong token: no such run.
        wrong = "A" * 22
        self.assertEqual(self.client.get(f"/r/{wrong}").status_code, 404)
        self.assertEqual(self.client.get(f"/r/{wrong}/s/{s.id}/report").status_code, 404)
        # A malformed token (too short / bad chars) is rejected before any DB hit -> 404.
        self.assertEqual(self.client.get("/r/short").status_code, 404)
        self.assertEqual(self.client.get(f"/r/bad*token!!/s/{s.id}/report").status_code, 404)

    def test_sample_from_other_run_404(self):
        run_a, _sa = self._finished_run()
        run_b, sb = self._finished_run()
        # A valid token for run A + a real sample id that belongs to run B -> 404. The token,
        # not the guessable integer id, is what grants access.
        r = self.client.get(f"/r/{run_a.public_id}/s/{sb.id}/report")
        self.assertEqual(r.status_code, 404)
        # sanity: sb IS reachable under its own token
        self.assertEqual(
            self.client.get(f"/r/{run_b.public_id}/s/{sb.id}/report").status_code, 200)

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
        run, s = self._finished_run()
        # POST to a share route -> 405 (method not allowed); the mutation verbs aren't wired.
        self.assertEqual(
            self.client.post(f"/r/{run.public_id}/s/{s.id}/report").status_code, 405)
        # A would-be mutation path under the token has no route at all -> 404.
        for path in (
            f"/r/{run.public_id}/s/{s.id}/rerun-size/5000",
            f"/r/{run.public_id}/s/{s.id}/set-config",
            f"/r/{run.public_id}/delete",
            f"/r/{run.public_id}/submit",
        ):
            self.assertIn(self.client.get(path).status_code, (404, 405), path)
            self.assertIn(self.client.post(path).status_code, (404, 405), path)

    # -- security hardening --------------------------------------------------
    def test_security_headers_on_share_responses(self):
        run, s = self._finished_run()
        for url in (f"/r/{run.public_id}", f"/r/{run.public_id}/s/{s.id}/report",
                    f"/r/{'A' * 22}"):   # even the 404 is marked un-indexable
            resp = self.client.get(url)
            self.assertEqual(resp.headers.get("x-robots-tag"), "noindex, nofollow", url)
            self.assertEqual(resp.headers.get("referrer-policy"), "no-referrer", url)

    def test_robots_txt_disallows_share_routes(self):
        r = self.client.get("/robots.txt")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Disallow: /r/", r.text)

    # -- owner routes unchanged: still gated ---------------------------------
    def test_owner_routes_still_require_session(self):
        run, s = self._finished_run()
        # No session -> not 200 (401 JSON or a 302 to /login, depending on Accept).
        r = self.client.get(f"/samples/{s.id}/report")
        self.assertNotEqual(r.status_code, 200)
        self.assertIn(r.status_code, (401, 302, 307))

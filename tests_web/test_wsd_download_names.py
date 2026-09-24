"""Downloads must work whatever the sample or run is called.

Plasmid names routinely carry characters outside latin-1 ("pUC19-ΔlacZ"). Content-Disposition
and X-Accel-Redirect were built by hand from the alias, and Starlette encodes header values as
latin-1, so Export, Save HTML and (behind NGINX) every deliverable download returned 500. A
quote, '?' or '#' in an alias also broke the header or misrouted the internal redirect."""

from __future__ import annotations

import os
from unittest import mock
from urllib.parse import unquote

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as app_mod, auth, models
from plasvalidate.config import settings


def _bake_finished(test, run, sample, alias):
    """Lay down a finished sample's baked report + FASTA where the worker leaves them."""
    sample.alias = alias
    job = sample.job
    job.status = models.JOB_DONE
    job.verdict = "PASS"
    job.length = 5000
    ddir = settings.user_deliverables_dir(run.owner_id) / f"run{run.id}" / sample.barcode
    ddir.mkdir(parents=True, exist_ok=True)
    (ddir / "report.html").write_text("<html><head></head><body>r</body></html>", encoding="utf-8")
    (ddir / f"{app_mod._alias_stem(sample)}.final.fasta").write_text(">x\nACGT\n", encoding="utf-8")
    job.deliverables_path = str(ddir)
    run.submitted = True
    test.db.commit()


class DownloadNamesTest(PortalTest):
    def setUp(self):
        super().setUp()
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0                      # keep Redis out of the test
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        self.client = TestClient(app_mod.app, follow_redirects=False,
                                 raise_server_exceptions=False)
        self.addCleanup(self.client.close)
        self.addCleanup(app_mod.app.dependency_overrides.clear)

    def _finished(self, alias, run_name="test run"):
        run, [s] = self.make_run(1)
        run.name = run_name
        _bake_finished(self, run, s, alias)
        return run, s

    def _as_owner(self, run):
        owner = self.db.get(models.User, run.owner_id)
        app_mod.app.dependency_overrides[auth.current_user] = lambda: owner

    def assertAttachment(self, resp, expected_name):
        self.assertEqual(resp.status_code, 200, resp.text[:200])
        cd = resp.headers["content-disposition"]
        cd.encode("ascii")                              # a header any client can parse
        self.assertIn('filename="', cd)
        fallback = cd.split('filename="', 1)[1].split('"', 1)[0]
        self.assertTrue(fallback and all(c.isalnum() or c in "._-" for c in fallback), cd)
        if "filename*=" in cd:
            exact = unquote(cd.split("filename*=UTF-8''", 1)[1].split(";")[0])
            self.assertEqual(exact, expected_name)
        else:
            self.assertEqual(fallback, expected_name)

    def test_share_export_and_save_html_with_a_greek_alias(self):
        _, s = self._finished("pUC19-ΔlacZ")
        self.assertAttachment(self.client.get(f"/r/{s.public_id}/export"),
                              "pUC19-ΔlacZ_validation.zip")
        self.assertAttachment(self.client.get(f"/r/{s.public_id}/report.html"),
                              "pUC19-ΔlacZ.report.html")

    def test_fasta_download_behind_nginx_with_a_greek_alias(self):
        _, s = self._finished("pUC19-ΔlacZ")
        with mock.patch.dict(os.environ, {"PLASVALIDATE_XACCEL_PREFIX": "/protected"}):
            resp = self.client.get(f"/r/{s.public_id}/download/fasta")
        self.assertAttachment(resp, "pUC19-ΔlacZ.final.fasta")
        internal = resp.headers["x-accel-redirect"]
        internal.encode("ascii")
        self.assertTrue(unquote(internal).endswith("/pUC19-ΔlacZ.final.fasta"), internal)

    def test_fasta_download_direct_with_a_greek_alias(self):
        _, s = self._finished("pUC19-ΔlacZ")
        resp = self.client.get(f"/r/{s.public_id}/download/fasta")
        self.assertEqual(resp.status_code, 200)
        self.assertEqual(resp.content, b">x\nACGT\n")

    def test_awkward_characters_cannot_break_the_headers(self):
        alias = 'odd "name" ?#%\r\nx'
        _, s = self._finished(alias)
        stem = app_mod._alias_stem(s)
        with mock.patch.dict(os.environ, {"PLASVALIDATE_XACCEL_PREFIX": "/protected"}):
            resp = self.client.get(f"/r/{s.public_id}/download/fasta")
        self.assertAttachment(resp, f"{stem}.final.fasta")
        internal = resp.headers["x-accel-redirect"]
        for raw in ('?', '#', '"', '\r', '\n', ' '):
            self.assertNotIn(raw, internal)
        self.assertTrue(unquote(internal).endswith(f"/{stem}.final.fasta"), internal)
        self.assertAttachment(self.client.get(f"/r/{s.public_id}/report.html"),
                              f"{app_mod._safe_filename(alias)}.report.html")

    def test_owner_run_downloads_with_a_greek_run_name(self):
        run, s = self._finished("pUC19-ΔlacZ", run_name="Δ plate 7")
        self._as_owner(run)
        self.assertAttachment(self.client.get(f"/runs/{run.id}/export"),
                              "Δ_plate_7_all_validations.zip")
        self.assertAttachment(self.client.get(f"/runs/{run.id}/samplesheet"),
                              "Δ_plate_7_samplesheet.csv")
        self.assertAttachment(self.client.get(f"/samples/{s.id}/export"),
                              "pUC19-ΔlacZ_validation.zip")

"""The run page (/r/run/<share_id>): every upload lands on it, it lists every barcode of THAT
run with its own per-report link, it is reachable only by its unguessable token, and it offers
anonymous visitors an account for future runs. Signed-in owners get the same link.

Run (web env, repo root):  python -m unittest tests_web.test_run_share -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

import shutil
from collections import namedtuple

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, auth, db as dbmod, jobs, models

_DU = namedtuple("usage", "total used free")


class RunShareTest(PortalTest):
    def setUp(self):
        super().setUp()
        # Each test starts from a fresh DB (user ids restart at 1), so start from a fresh
        # data tree too: earlier tests' open no-login sessions would count against this
        # client's open-session cap.
        import shutil as _shutil
        from plasvalidate.config import settings as _settings
        _shutil.rmtree(_settings.data_dir / "user", ignore_errors=True)
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)
        self._patch(jobs, "sample_run_guard", lambda ip: (True, None))
        self._patch(jobs, "store_sample_run", lambda ip, pid: None)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)

    def _fastq(self):
        return b"@r\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n"

    def _upload(self, barcodes):
        token = self.client.post("/demo/upload").json()["token"]
        for bc in barcodes:
            r = self.client.post(f"/demo/upload/{token}/file", data={"relpath": f"{bc}/r.fastq"},
                                 files={"file": ("r.fastq", self._fastq(), "text/plain")})
            self.assertEqual(r.status_code, 200)
        r = self.client.post(f"/demo/upload/{token}/finalize")
        self.assertEqual(r.status_code, 200)
        return r.json()["report_url"]

    def _latest_run(self):
        self.db.expire_all()
        return self.db.query(models.Run).order_by(models.Run.id.desc()).first()

    def test_multi_barcode_upload_lands_on_run_page_listing_all(self):
        url = self._upload(["barcode01", "barcode02", "barcode03"])
        run = self._latest_run()
        self.assertEqual(url, f"/r/run/{run.share_id}")
        page = self.client.get(url)
        self.assertEqual(page.status_code, 200)
        self.assertEqual(page.headers.get("x-robots-tag"), "noindex, nofollow")
        for s in run.samples:
            self.assertIn(s.barcode, page.text)
            self.assertIn(f"/r/{s.public_id}", page.text)     # each report's own link
        status = self.client.get(url + "/status").json()["samples"]
        self.assertEqual([r["barcode"] for r in status], ["barcode01", "barcode02", "barcode03"])
        self.assertEqual({r["report_url"] for r in status},
                         {f"/r/{s.public_id}" for s in run.samples})

    def test_single_barcode_upload_also_lands_on_run_page(self):
        url = self._upload(["barcode01"])
        self.assertTrue(url.startswith("/r/run/"))

    def test_account_prompt_for_anonymous_visitor_only(self):
        url = self._upload(["barcode01"])
        self.assertIn('id="account-prompt"', self.client.get(url).text)
        user = models.User(email="viewer@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.optional_user] = lambda: user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.assertNotIn('id="account-prompt"', self.client.get(url).text)

    def test_run_page_shows_only_its_own_run(self):
        a = self._upload(["barcode01"])
        run_a = self._latest_run()
        for s in run_a.samples:            # one no-login run per client at a time: A finishes
            s.job.status = models.JOB_DONE
        self.db.commit()
        b = self._upload(["barcode02"])
        run_b = self._latest_run()
        self.assertNotEqual(a, b)
        page_a = self.client.get(a).text
        self.assertIn(f"/r/{run_a.samples[0].public_id}", page_a)
        self.assertNotIn(f"/r/{run_b.samples[0].public_id}", page_a)

    def test_unknown_malformed_and_other_tokens_are_404(self):
        self._upload(["barcode01"])
        run = self._latest_run()
        self.assertEqual(self.client.get("/r/run/" + "A" * 22).status_code, 404)
        self.assertEqual(self.client.get("/r/run/bad!token").status_code, 404)
        # the retired run-level public_id and a per-report token grant no run access
        self.assertEqual(self.client.get(f"/r/run/{run.public_id}").status_code, 404)
        self.assertEqual(self.client.get(f"/r/run/{run.samples[0].public_id}").status_code, 404)
        self.assertEqual(self.client.get(f"/r/run/{run.public_id}/status").status_code, 404)

    def test_signed_in_owner_sees_the_same_run_link(self):
        run, _ = self.make_run(2, job_status=models.JOB_DONE)
        run.submitted = True
        self.db.commit()
        owner = self.db.get(models.User, run.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn(f"/r/run/{run.share_id}", page)
        self.assertEqual(self.client.get(f"/r/run/{run.share_id}").status_code, 200)

    def test_backfill_gives_an_existing_run_a_share_id(self):
        r1, _ = self.make_run(1)
        r2, _ = self.make_run(1)
        keep = r2.share_id
        from sqlalchemy import text
        # simulate a row from before the column (an upgraded DB adds it nullable/empty; this
        # fresh test DB has it NOT NULL, so use the empty value the backfill also fills)
        with dbmod.engine.begin() as conn:
            conn.execute(text("UPDATE run SET share_id = '' WHERE id = :i"), {"i": r1.id})
        dbmod._backfill_token("run", "share_id")
        self.db.expire_all()
        new = self.db.get(models.Run, r1.id).share_id
        self.assertTrue(new and models.PUBLIC_ID_RE.match(new))
        self.assertNotEqual(new, keep)
        self.assertEqual(self.db.get(models.Run, r2.id).share_id, keep)   # filled rows untouched

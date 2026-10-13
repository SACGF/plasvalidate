"""An expected (approx) size is a whole number of bp from 500 to 500,000, wherever it is entered.

The run page's inline edit and bulk edit took int(float(x)) of anything, so '-5' and
'1e15' were stored and handed to the pipeline and 'inf' was a 500 (OverflowError); the
tandem-repeat re-run took any integer in its path; a sample sheet took any whole number.
Out of range is now a 400 that gives the range. A configuration's default keeps to the same
range, and a sheet's 0 still means "predict the size", as it always did.

Run:  python -m unittest tests_web.test_approx_size_bounds -v
"""

from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, models, services
from plasvalidate.config import settings

_BAD = ("-5", "0", "499", "500001", "1e15", "inf", "1e400", "nan", "abc", "3000.5")


class _Owner(PortalTest):
    def setUp(self):
        super().setUp()
        self.run, [self.sample] = self.make_run(1)
        self.user = self.db.get(models.User, self.run.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def size(self):
        self.db.expire_all()
        return self.db.get(models.Sample, self.sample.id).approx_size


class RunPageTest(_Owner):
    def test_set_approx(self):
        for bad in _BAD:
            with self.subTest(bad=bad):
                r = self.client.post(f"/samples/{self.sample.id}/set-approx", data={"approx_size": bad})
                self.assertEqual(r.status_code, 400, r.text)
                self.assertIn("between 500 and 500,000 bp", r.json()["error"])
                self.assertIsNone(self.size())
        for good, want in (("500", 500), ("500,000", 500_000), ("6361", 6361), ("3000.0", 3000)):
            with self.subTest(good=good):
                r = self.client.post(f"/samples/{self.sample.id}/set-approx", data={"approx_size": good})
                self.assertEqual(r.status_code, 200, r.text)
                self.assertEqual(self.size(), want)
        r = self.client.post(f"/samples/{self.sample.id}/set-approx", data={"approx_size": ""})
        self.assertEqual(r.status_code, 200)
        self.assertIsNone(self.size())                     # blank clears it: predict

    def test_bulk_size(self):
        for bad in ("-5", "1e15", "inf"):
            with self.subTest(bad=bad):
                r = self.client.post(f"/runs/{self.run.id}/bulk-size",
                                     data={"all": "1", "approx_size": bad})
                self.assertEqual(r.status_code, 400, r.text)
                self.assertIn("between 500 and 500,000 bp", r.text)
                self.assertIsNone(self.size())
        r = self.client.post(f"/runs/{self.run.id}/bulk-size", data={"all": "1", "approx_size": "4321"})
        self.assertEqual(r.status_code, 302)
        self.assertEqual(self.size(), 4321)

    def test_rerun_size(self):
        for bad in (1, 499, 500_001, 2**31 - 1):
            with self.subTest(bad=bad):
                r = self.client.post(f"/samples/{self.sample.id}/rerun-size/{bad}")
                self.assertEqual(r.status_code, 400, r.text)
                self.assertIn("between 500 and 500,000 bp", r.json()["error"])
                self.assertIsNone(self.size())
        # below 1 or past a database id, the path guard already answers 404
        for bad in (-5, 0, 10**12):
            with self.subTest(bad=bad):
                r = self.client.post(f"/samples/{self.sample.id}/rerun-size/{bad}")
                self.assertEqual(r.status_code, 404, r.text)
                self.assertIsNone(self.size())

    def test_the_services_refuse_too(self):
        with self.assertRaises(ValueError):
            services.set_sample_approx(self.db, self.sample.id, -5)
        with self.assertRaises(ValueError):
            services.bulk_set_size(self.db, [self.sample.id], 10**9)
        self.assertIsNone(self.size())


class SheetTest(PortalTest):
    def _sheet(self, size: str) -> Path:
        d = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, d, True)
        p = d / "sheet.csv"
        p.write_text(f'barcode,alias,approx_size\nbarcode01,x,"{size}"\n')
        return p

    def test_a_size_out_of_range_is_refused_with_the_barcode_named(self):
        for bad in ("100", "499", "500001", "1,000,000"):
            with self.subTest(bad=bad), self.assertRaises(ValueError) as ctx:
                services._read_sheet(self._sheet(bad))
            self.assertIn("barcode01", str(ctx.exception))
            self.assertIn("between 500 and 500,000 bp", str(ctx.exception))

    def test_zero_still_means_predict_and_the_range_ends_are_kept(self):
        got = {s: services._read_sheet(self._sheet(s))["barcode01"]["approx_size"]
               for s in ("0", "500", "500,000")}
        self.assertEqual(got, {"0": None, "500": 500, "500,000": 500_000})

    def test_registering_a_run_with_one_is_a_400(self):
        user = models.User(email="sheetsize@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self._patch(webapp, "_storage_full", lambda: False)
        client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(client.close)
        token = client.post("/runs/upload").json()["token"]
        base = settings.user_uploads_dir(user.id) / f"session-{token}"
        (base / "fastq_pass" / "barcode01").mkdir(parents=True, exist_ok=True)
        (base / "fastq_pass" / "barcode01" / "r.fastq").write_text("@r\nACGT\n+\nIIII\n")
        (base / "sample_sheet.csv").write_text("barcode,alias,approx_size\nbarcode01,x,90000000\n")
        r = client.post(f"/runs/upload/{token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("90000000", r.json()["error"])
        self.assertEqual(self.db.query(models.Run).count(), 0)


class ConfigurationDefaultTest(PortalTest):
    def test_the_default_keeps_to_the_same_range(self):
        for bad in ("300", "600000"):
            with self.subTest(bad=bad), self.assertRaises(ValueError) as ctx:
                webapp._config_form_values({"default_approx_size": bad})
            self.assertIn("between 500 and 500,000 bp", str(ctx.exception))
        self.assertEqual(webapp._config_form_values({"default_approx_size": "500"})[1], 500)


if __name__ == "__main__":
    import unittest
    unittest.main()

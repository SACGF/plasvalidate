"""A problem the user can fix doesn't throw away an upload.

Some problems were only found after every read had arrived: a typo in the sample sheet, a
sheet naming none of the uploaded barcodes, a second no-login run while the first is still
going. The whole upload was deleted, and gigabytes had to be sent again. Now the sheet is read
the moment it arrives (before any reads), the upload is kept when registration hits a fixable
problem (the page offers to replace the sheet or try again), a flat folder holding two samples
is refused at the second sample's first file, and the no-login limit doesn't count reads
basecalling couldn't assign (unclassified).

Run (web env, repo root):  python -m unittest tests_web.test_keep_fixable_uploads -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import shutil
from collections import namedtuple

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, jobs, models
from plasvalidate.config import settings

from tests_web.harness import PortalTest

_DU = namedtuple("usage", "total used free")
_FASTQ = b"@r\nACGT\n+\nIIII\n"


class _Base(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)


class SignedInTest(_Base):
    def setUp(self):
        super().setUp()
        self.owner = models.User(email="keep@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.token = self.client.post("/runs/upload").json()["token"]
        self.base = settings.user_uploads_dir(self.owner.id) / f"session-{self.token}"

    def sheet(self, text):
        return self.client.post(f"/runs/upload/{self.token}/sheet",
                                files={"file": ("s.csv", text.encode(), "text/csv")})

    def fastq(self, relpath):
        return self.client.post(f"/runs/upload/{self.token}/file", data={"relpath": relpath},
                                files={"file": (relpath.rsplit("/", 1)[-1], _FASTQ, "text/plain")})

    def test_a_bad_sheet_is_refused_before_any_reads(self):
        r = self.sheet("barcode,alias,approx_size\nbarcode01,a,lots\n")
        self.assertEqual(r.status_code, 400)
        self.assertIn("approx_size 'lots'", r.json()["detail"])
        self.assertFalse((self.base / "sample_sheet.csv").exists())
        self.assertEqual(self.sheet("alias\nx\n").status_code, 400)       # no barcode column
        self.assertEqual(self.sheet("barcode,alias\nbarcode01,a\n").json(),
                         {"ok": True, "samples": 1})

    def test_a_sheet_naming_none_of_the_barcodes_keeps_the_upload(self):
        self.fastq("fastq_pass/barcode02/r.fastq")
        self.sheet("barcode,alias\nbarcode07,a\n")
        r = self.client.post(f"/runs/upload/{self.token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 400)
        self.assertTrue(r.json()["keep"])
        self.assertTrue((self.base / "fastq_pass" / "barcode02").is_dir(), "the reads stay")
        # replace the sheet, register again
        self.sheet("barcode,alias\nbarcode02,a\n")
        r = self.client.post(f"/runs/upload/{self.token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 200, r.text)

    def test_a_flat_folder_of_two_samples_is_refused_at_the_second_samples_first_file(self):
        self.assertEqual(self.fastq("reads/sampleA_0.fastq").status_code, 200)
        self.assertEqual(self.fastq("reads/sampleA_1.fastq").status_code, 200)
        r = self.fastq("reads/sampleB_0.fastq")
        self.assertEqual(r.status_code, 400)
        self.assertIn("look like 2 different samples", r.json()["detail"])


class NoLoginTest(_Base):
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

    def upload(self, relpaths):
        token = self.client.post("/demo/upload").json()["token"]
        for rel in relpaths:
            self.client.post(f"/demo/upload/{token}/file", data={"relpath": rel},
                             files={"file": ("r.fastq", _FASTQ, "text/plain")})
        return token

    def test_unclassified_isnt_counted_against_the_limit(self):
        self._patch(webapp, "MAX_ANON_BARCODES", 1)
        token = self.upload(["fastq_pass/barcode01/r.fastq", "fastq_pass/unclassified/r.fastq"])
        r = self.client.post(f"/demo/upload/{token}/finalize")
        self.assertEqual(r.status_code, 200, r.text)

    def test_a_busy_refusal_keeps_the_upload(self):
        token = self.upload(["fastq_pass/barcode01/r.fastq"])
        self.slots["testclient"] = "run/x"                 # this client's earlier run
        su = webapp._sample_user(self.db)
        base = settings.user_uploads_dir(su.id) / f"session-{token}"
        self._patch(webapp, "_claim_anon_slot", lambda db, key: (False, None))
        r = self.client.post(f"/demo/upload/{token}/finalize")
        self.assertEqual(r.status_code, 409)
        self.assertTrue(r.json()["keep"])
        self.assertTrue(base.is_dir())


if __name__ == "__main__":
    import unittest
    unittest.main()

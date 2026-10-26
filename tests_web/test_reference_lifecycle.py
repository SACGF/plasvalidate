"""Reference sets: validation reports outlive their set, and the same designs reuse one set.

Deleting a reference set deleted every validation report made with it, on runs long finished,
without the confirmation saying so. Now a finished validation stays, detached, with the
design's name and length and the set's name copied, so its report and downloads still open.
And every upload with designs made a new set, so the same designs uploaded with each run
filled the account's 100 sets with copies; now designs identical (by name and sequence) to a
set the account keeps reuse it.

Run (web env, repo root):  python -m unittest tests_web.test_reference_lifecycle -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
import json
import shutil
from collections import namedtuple

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, references
from plasvalidate.config import settings

from tests_web.harness import PortalTest

_DU = namedtuple("usage", "total used free")
_FASTQ = b"@r\nACGT\n+\nIIII\n"


class DetachedValidationTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, (self.s,) = self.make_run(1, job_status=models.JOB_DONE)
        self.rs = references.create_set(self.db, self.run_.owner_id, "my designs", None,
                                        ">pA\nACGTACGT\n>pB\nTTGA\n")
        ref = self.rs.references[0]
        self.v = models.RefValidation(
            sample_id=self.s.id, set_id=self.rs.id, reference_id=ref.id, status=models.JOB_DONE,
            verdict="PASS", identity=100.0, n_candidates=2,
            details=json.dumps({"downloads": ["differences.csv"]}))
        self.db.add(self.v)
        self.db.flush()
        self.db.add(models.RefCandidate(validation_id=self.v.id, reference_id=ref.id, rank=1,
                                        is_best=True))
        self.db.commit()
        d = settings.user_refval_dir(self.run_.owner_id)
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{self.v.id}.differences.csv").write_text("plasmid_pos\n")
        owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def test_the_report_outlives_its_set(self):
        references.delete_set(self.db, self.rs.id)
        self.db.expire_all()
        v = self.db.get(models.RefValidation, self.v.id)
        self.assertIsNotNone(v)
        self.assertEqual((v.reference_id, v.set_id), (None, None))
        self.assertEqual((v.ref_name, v.ref_length, v.ref_set_name), ("pA", 8, "my designs"))
        self.assertEqual(v.candidates, [])
        base = f"/samples/{self.s.id}/reference-validation/{v.id}"
        html = self.client.get(base + "/report").text      # rebuilt from the row
        self.assertIn("pA", html)
        r = self.client.get(base + "/download/differences.csv")
        self.assertEqual(r.status_code, 200)
        self.assertIn(".pA.differences.csv", r.headers["content-disposition"])
        self.assertEqual(self.client.get(base + "/report-data").json()["reference"], "pA")

    def test_the_list_says_its_set_was_deleted(self):
        references.delete_set(self.db, self.rs.id)
        page = self.client.get(f"/samples/{self.s.id}/reference-validation").text
        self.assertIn("my designs (deleted)", page)

    def test_the_confirmation_says_reports_are_kept(self):
        page = self.client.get("/references").text
        self.assertIn("Validation reports made with it are kept.", page)


class ReuseTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)
        self.owner = models.User(email="reuse@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def upload(self, designs: bytes, name="b"):
        token = self.client.post("/runs/upload").json()["token"]
        self.client.post(f"/runs/upload/{token}/file",
                         data={"relpath": "fastq_pass/barcode01/r.fastq"},
                         files={"file": ("r.fastq", _FASTQ, "text/plain")})
        self.client.post(f"/runs/upload/{token}/references",
                         files={"file": ("d.fasta", designs, "text/plain")})
        r = self.client.post(f"/runs/upload/{token}/finalize", data={"name": name})
        self.db.expire_all()
        return self.db.get(models.Run, r.json()["run_id"])

    def n_sets(self):
        return self.db.query(models.ReferenceSet).filter_by(owner_id=self.owner.id).count()

    def test_the_same_designs_in_any_order_reuse_the_set(self):
        a = self.upload(b">pA\nACGT\n>pB\nTTGA\n")
        b = self.upload(b">pB\nttga\n>pA\nACGT\n")
        self.assertEqual(a.ref_set_id, b.ref_set_id)
        c = self.upload(b">pA\nACGT\n>pB\nTTGG\n")          # one base differs
        self.assertNotEqual(a.ref_set_id, c.ref_set_id)
        self.assertEqual(self.n_sets(), 2)

    def test_a_set_kept_before_its_hash_was_is_found_too(self):
        a = self.upload(b">pA\nACGT\n")
        a.ref_set.content_hash = None
        self.db.commit()
        self.assertEqual(self.upload(b">pA\nACGT\n").ref_set_id, a.ref_set_id)

    def test_the_configure_screen_reuses_it_too(self):
        a = self.upload(b">pA\nACGT\n")
        a.submitted = True
        self.db.commit()
        token = self.client.post("/runs/upload").json()["token"]
        self.client.post(f"/runs/upload/{token}/file",
                         data={"relpath": "fastq_pass/barcode01/r.fastq"},
                         files={"file": ("r.fastq", _FASTQ, "text/plain")})
        run = self.db.get(models.Run, self.client.post(f"/runs/upload/{token}/finalize",
                                                       data={"name": "c"}).json()["run_id"])
        self.client.post(f"/runs/{run.id}/references/upload",
                         files=[("designs", ("d.fasta", b">pA\nACGT\n", "text/plain"))])
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Run, run.id).ref_set_id, a.ref_set_id)

    def test_discarding_a_draft_keeps_a_set_it_reused(self):
        a = self.upload(b">pA\nACGT\n")
        set_id = a.ref_set_id
        self.client.post(f"/runs/{a.id}/discard")           # its own set goes with it
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.ReferenceSet, set_id))
        lib = references.create_set(self.db, self.owner.id, "library", "uploaded with a run",
                                    ">pA\nACGT\n")
        lib.created_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=3)
        self.db.commit()
        b = self.upload(b">pA\nACGT\n")
        self.assertEqual(b.ref_set_id, lib.id)
        self.client.post(f"/runs/{b.id}/discard")
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.ReferenceSet, lib.id))

    def test_a_failed_registration_keeps_a_set_it_reused(self):
        a = self.upload(b">pA\nACGT\n")
        token = self.client.post("/runs/upload").json()["token"]
        self.client.post(f"/runs/upload/{token}/file",
                         data={"relpath": "fastq_pass/barcode01/r.fastq"},
                         files={"file": ("r.fastq", _FASTQ, "text/plain")})
        self.client.post(f"/runs/upload/{token}/references",
                         files={"file": ("d.fasta", b">pA\nACGT\n", "text/plain")})
        self.client.post(f"/runs/upload/{token}/sheet",
                         files={"file": ("s.csv", b"barcode,alias\nbarcode07,x\n", "text/csv")})
        r = self.client.post(f"/runs/upload/{token}/finalize", data={"name": "x"})
        self.assertTrue(r.json()["keep"])                    # the sheet names no barcode
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.ReferenceSet, a.ref_set_id))


if __name__ == "__main__":
    import unittest
    unittest.main()

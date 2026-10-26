"""A sample sheet can be replaced on the configure screen and sent with a no-login upload, and
designs can be added to a run's set.

A forgotten or mistaken sheet meant uploading the reads again; a no-login upload had no sheet
at all, so no aliases, sizes or per-sample references; and "Upload other references" replaced
the run's set when the user wanted to add one design to it.

Run (web env, repo root):  python -m unittest tests_web.test_sheet_and_sets -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import shutil
from collections import namedtuple
from pathlib import Path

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


class _Signed(_Base):
    def setUp(self):
        super().setUp()
        self.owner = models.User(email="sheets@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def draft(self, barcodes=("barcode01", "barcode02", "barcode03"), designs=None):
        token = self.client.post("/runs/upload").json()["token"]
        for bc in barcodes:
            self.client.post(f"/runs/upload/{token}/file",
                             data={"relpath": f"fastq_pass/{bc}/r.fastq"},
                             files={"file": ("r.fastq", _FASTQ, "text/plain")})
        if designs:
            self.client.post(f"/runs/upload/{token}/references",
                             files={"file": ("d.fasta", designs, "text/plain")})
        r = self.client.post(f"/runs/upload/{token}/finalize", data={"name": "b"})
        self.db.expire_all()
        return self.db.get(models.Run, r.json()["run_id"])

    def replace(self, run, text):
        r = self.client.post(f"/runs/{run.id}/samplesheet",
                             files={"sheet": ("new.csv", text.encode(), "text/csv")})
        self.db.expire_all()
        return r

    def samples(self, run):
        run = self.db.get(models.Run, run.id)
        return {s.barcode: (s.alias, s.approx_size) for s in run.samples}


class ReplaceSheetTest(_Signed):
    def test_the_new_sheet_is_applied_as_if_registered_with_it(self):
        run = self.draft()
        r = self.replace(run, "barcode,alias,approx_size\nbarcode1,a,5000\nbarcode02,b,\n"
                              "barcode09,c,\n")
        self.assertIn("The sample sheet was applied. barcode09 is in the sample sheet but has "
                      "no reads in this run.", r.text)
        self.assertEqual(self.samples(run), {"barcode01": ("a", 5000), "barcode02": ("b", None)})
        # a barcode left out comes back with the next sheet
        r = self.replace(run, "barcode,alias\nbarcode03,z\n")
        self.assertEqual(r.status_code, 303)
        self.assertEqual(self.samples(run), {"barcode03": ("z", None)})
        self.assertTrue(Path(self.db.get(models.Run, run.id).sample_sheet_path).is_file())

    def test_a_sheet_naming_none_of_the_barcodes_changes_nothing(self):
        run = self.draft()
        before = self.samples(run)
        r = self.replace(run, "barcode,alias\nbarcode40,x\n")
        self.assertIn("none of this run&#39;s barcodes are in the sample sheet", r.text)
        self.assertEqual(self.samples(run), before)
        self.assertIn("approx_size &#39;lots&#39;",
                      self.replace(run, "barcode,approx_size\nbarcode01,lots\n").text)

    def test_its_reference_column_chooses_designs(self):
        run = self.draft(designs=b">pA\nACGT\n>pB\nTTGA\n")
        self.replace(run, "barcode,reference\nbarcode01,pB\nbarcode02,none\nbarcode03,\n")
        got = {s.barcode: (s.reference_mode, s.reference.name if s.reference else None)
               for s in self.db.get(models.Run, run.id).samples}
        self.assertEqual(got, {"barcode01": ("chosen", "pB"), "barcode02": ("none", None),
                               "barcode03": ("closest", None)})

    def test_only_before_submitting(self):
        run = self.draft()
        run.submitted = True
        self.db.commit()
        self.assertEqual(self.replace(run, "barcode\nbarcode01\n").status_code, 409)

    def test_the_configure_screen_offers_it(self):
        run = self.draft()
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn(f'action="/runs/{run.id}/samplesheet"', page)


class AddToSetTest(_Signed):
    def test_designs_are_added_not_replaced(self):
        run = self.draft(designs=b">pA\nACGT\n")
        rs_id = run.ref_set_id
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn(f'formaction="/runs/{run.id}/references/add"', page)
        r = self.client.post(f"/runs/{run.id}/references/add",
                             files=[("designs", ("more.fasta", b">pA\nGGCC\n>pC\nTTTT\n",
                                                 "text/plain"))])
        self.assertEqual(r.status_code, 303, r.text)
        self.db.expire_all()
        rs = self.db.get(models.ReferenceSet, rs_id)
        self.assertEqual(self.db.get(models.Run, run.id).ref_set_id, rs_id)
        self.assertEqual(sorted(x.name for x in rs.references), ["pA", "pA_2", "pC"])
        self.assertTrue(all(Path(x.full_path).is_file() for x in rs.references))
        self.assertEqual(len({x.full_path for x in rs.references}), 3)
        self.assertIsNone(rs.content_hash)

    def test_the_sheet_can_name_an_added_design(self):
        run = self.draft(designs=b">pA\nACGT\n")
        self.replace(run, "barcode,reference\nbarcode01,pC\nbarcode02,\nbarcode03,\n")
        self.client.post(f"/runs/{run.id}/references/add",
                         files=[("designs", ("c.fasta", b">pC\nTTTT\n", "text/plain"))])
        self.db.expire_all()
        s1 = next(s for s in self.db.get(models.Run, run.id).samples if s.barcode == "barcode01")
        self.assertEqual((s1.reference_mode, s1.reference.name), ("chosen", "pC"))

    def test_nothing_to_add_to(self):
        run = self.draft()
        r = self.client.post(f"/runs/{run.id}/references/add",
                             files=[("designs", ("c.fasta", b">pC\nTTTT\n", "text/plain"))])
        self.assertIn("no reference set to add to", r.text)


class NoLoginSheetTest(_Base):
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
        self._patch(webapp.services, "submit_run", lambda db, run_id, **kw: None)

    def test_the_sheet_names_the_samples_but_sets_no_shared_labels(self):
        token = self.client.post("/demo/upload").json()["token"]
        for bc in ("barcode01", "barcode02"):
            self.client.post(f"/demo/upload/{token}/file",
                             data={"relpath": f"fastq_pass/{bc}/r.fastq"},
                             files={"file": ("r.fastq", _FASTQ, "text/plain")})
        r = self.client.post(f"/demo/upload/{token}/sheet", files={"file": (
            "s.csv", b"barcode,alias,approx_size,client\nbarcode01,mine,4200,ACME Pty\n"
                     b"barcode02,yours,,\n", "text/csv")})
        self.assertEqual(r.json(), {"ok": True, "samples": 2})
        r = self.client.post(f"/demo/upload/{token}/finalize")
        self.assertEqual(r.status_code, 200, r.text)
        from sqlalchemy import select
        run = self.db.scalars(select(models.Run).order_by(models.Run.id.desc())).first()
        got = {s.barcode: (s.alias, s.approx_size, s.client_id) for s in run.samples}
        self.assertEqual(got, {"barcode01": ("mine", 4200, None),
                               "barcode02": ("yours", None, None)})
        self.assertIsNone(self.db.scalar(select(models.Client).where(
            models.Client.name == "ACME Pty")))

    def test_a_bad_sheet_is_refused_before_the_reads(self):
        token = self.client.post("/demo/upload").json()["token"]
        r = self.client.post(f"/demo/upload/{token}/sheet",
                             files={"file": ("s.csv", b"alias\nx\n", "text/csv")})
        self.assertEqual(r.status_code, 400)

    def test_the_page_sends_it(self):
        html = (Path(webapp.__file__).parent / "templates" / "demo.html").read_text()
        self.assertIn('id="anon-sheet"', html)
        self.assertIn("fetch('/demo/upload/' + token + '/sheet'", html)


if __name__ == "__main__":
    import unittest
    unittest.main()

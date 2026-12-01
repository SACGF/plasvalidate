"""Fixes to 1.1.0 found by the 1.2 review, before it was deployed.

* A validation's CSV, VCF and marked GenBank (the plasmid's sequence) outlived it, and on
  SQLite a reused id could serve one visitor's files under another's link.
* The run page's tally called a clone with a second plasmid "identical", a matching insert
  "not compared" and a difference that only sits where reads go wrong "differs".
* A discarded draft's reference set stayed in the account and could fill its 100-set limit,
  after which references uploaded with a run were dropped without a word.
* The sample sheet's reference column was ignored when references were added on the
  configure screen.
* The reference a sample was checked against, and the differences from it, were exported but
  not downloadable.
* A library design (NNK) tied with the specific variant a clone carries and won by name.

Run (web env, repo root):  python -m unittest tests_web.test_release_1_1_1 -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import json
import shutil
from collections import namedtuple
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models, references, services
from plasvalidate.config import settings

from tests_web.harness import PortalTest

_DU = namedtuple("usage", "total used free")


class ValidationFilesTest(PortalTest):
    def _validation(self):
        run, (s,) = self.make_run(1, job_status=models.JOB_DONE)
        rs = references.create_set(self.db, run.owner_id, "set", None, ">pA\nACGT\n")
        v = models.RefValidation(sample_id=s.id, set_id=rs.id,
                                 reference_id=rs.references[0].id, status=models.JOB_DONE,
                                 details=json.dumps({"downloads": ["differences.csv"]}))
        self.db.add(v)
        self.db.commit()
        d = settings.user_refval_dir(run.owner_id)
        d.mkdir(parents=True, exist_ok=True)
        files = [d / f"{v.id}{x}" for x in (".html", ".differences.csv", ".vcf", ".gbk")]
        for f in files:
            f.write_text("x")
        return run, s, rs, v, files

    def test_deleting_the_run_deletes_every_file(self):
        run, _s, _rs, _v, files = self._validation()
        services.delete_run(self.db, run.id)
        self.assertEqual([f for f in files if f.exists()], [])

    def test_deleting_the_set_keeps_a_finished_one_and_drops_an_unfinished_one(self):
        # (1.2: a validation outlives its set; see test_reference_lifecycle)
        _run, _s, rs, v, files = self._validation()
        references.delete_set(self.db, rs.id)
        self.assertEqual([f for f in files if not f.exists()], [])
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.RefValidation, v.id))
        _run, _s, rs, v, files = self._validation()
        v.status = models.JOB_QUEUED
        self.db.commit()
        references.delete_set(self.db, rs.id)
        self.assertEqual([f for f in files if f.exists()], [])
        self.assertIsNone(self.db.get(models.RefValidation, v.id))

    def test_only_the_files_a_validation_listed_are_served(self):
        _run, s, _rs, v, _files = self._validation()
        self.assertEqual(webapp._ref_download(s, v, "differences.csv").status_code, 200)
        from fastapi import HTTPException
        with self.assertRaises(HTTPException):             # on disk, but not this one's
            webapp._ref_download(s, v, "variants.vcf")


class TallyTest(PortalTest):
    def _rr(self, **kw):
        base = {"aligned": True, "status": "identical", "n_differences": 0, "verdict": "PASS",
                "likely_artifacts": 0}
        base.update(kw)
        return base

    def _job(self, verdict="PASS"):
        return models.Job(status=models.JOB_DONE, verdict=verdict)

    def test_the_classes(self):
        # 1.3.5: the tally is the Validation, apart from QC (a clone that matches its
        # design but fails QC is a match here and a FAIL in the QC tally)
        rc = services.reference_class
        self.assertEqual(rc(self._rr(), self._job()), "match")
        self.assertEqual(rc(self._rr(), self._job("FAIL")), "match")
        self.assertEqual(rc(self._rr(status="region", verdict="WARN"), self._job("WARN")),
                         "match")
        self.assertEqual(rc(self._rr(status="ok", n_differences=2, likely_artifacts=2,
                                     verdict="FAIL"), self._job("FAIL")), "match")
        self.assertEqual(rc(self._rr(status="ok", n_differences=2, likely_artifacts=1,
                                     verdict="FAIL"), self._job("FAIL")), "differs")
        self.assertEqual(rc(self._rr(status="partial", verdict="FAIL"), self._job("FAIL")),
                         "partial")
        self.assertEqual(rc(self._rr(intended="pB"), self._job()), "no_match")
        self.assertEqual(rc(self._rr(status="no_alignment", aligned=False), self._job()),
                         "no_match")
        self.assertEqual(rc(None, models.Job(status=models.JOB_RUNNING)), "waiting")

    def test_the_words(self):
        t = {k: 0 for k, _a, _b in services.REFERENCE_CLASSES}
        t.update(match=3, differs=1, partial=2, other=1)
        self.assertEqual(
            webapp._ref_tally_text(t),
            '<span class="ok">3 match their design</span> · <span class="info">1 differs</span>'
            ' · <span class="warn">2 partial</span> · 1 not compared')


class _Http(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.owner = models.User(email="fix111@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)

    def session(self, sheet=None):
        token = self.client.post("/runs/upload").json()["token"]
        base = settings.user_uploads_dir(self.owner.id) / f"session-{token}"
        for bc in ("barcode01", "barcode02"):
            (base / "fastq_pass" / bc).mkdir(parents=True, exist_ok=True)
            (base / "fastq_pass" / bc / "r.fastq").write_text("@r\nACGT\n+\nIIII\n")
        if sheet:
            (base / "sample_sheet.csv").write_text(sheet)
        return token, base

    def finalize(self, token):
        r = self.client.post(f"/runs/upload/{token}/finalize", data={"name": "b"})
        self.db.expire_all()
        return self.db.get(models.Run, r.json()["run_id"])


class DraftSetTest(_Http):
    def test_a_discarded_draft_takes_its_own_set_with_it(self):
        token, _ = self.session()
        self.client.post(f"/runs/upload/{token}/references",
                         files={"file": ("s.fasta", b">pA\nACGT\n", "text/plain")})
        run = self.finalize(token)
        set_id = run.ref_set_id
        self.client.post(f"/runs/{run.id}/discard")
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.ReferenceSet, set_id))

    def test_a_submitted_runs_set_stays_in_the_library(self):
        token, _ = self.session()
        self.client.post(f"/runs/upload/{token}/references",
                         files={"file": ("s.fasta", b">pA\nACGT\n", "text/plain")})
        run = self.finalize(token)
        run.submitted = True
        self.db.commit()
        set_id = run.ref_set_id
        services.delete_run(self.db, run.id)
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.ReferenceSet, set_id))

    def test_a_set_that_couldnt_be_kept_is_said_on_the_configure_screen(self):
        token, _ = self.session()
        self.client.post(f"/runs/upload/{token}/references",
                         files={"file": ("s.fasta", b">pA\nACGT\n", "text/plain")})
        with mock.patch.object(references, "MAX_REF_SETS_PER_USER", 0):
            run = self.finalize(token)
        self.assertIsNone(run.ref_set_id)
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn("The references couldn&#39;t be kept", page)


class SheetColumnTest(_Http):
    def test_references_added_later_take_the_sheets_column(self):
        token, _ = self.session("barcode,alias,reference\nbarcode01,a,pB\nbarcode02,b,none\n")
        run = self.finalize(token)
        self.assertIsNone(run.ref_set_id)
        self.client.post(f"/runs/{run.id}/references/upload",
                         files=[("designs", ("d.fasta", b">pA\nACGT\n>pB\nTTGA\n", "text/plain"))])
        self.db.expire_all()
        got = {s.barcode: (s.reference_mode, s.reference.name if s.reference else None)
               for s in run.samples}
        self.assertEqual(got, {"barcode01": ("chosen", "pB"), "barcode02": ("none", None)})


class DownloadsTest(PortalTest):
    def test_the_reference_and_differences_are_downloads(self):
        self.assertIn("design", webapp._ARTIFACTS)
        self.assertIn("differences", webapp._ARTIFACTS)
        from plasvalidate import reporting
        data = {"deliverables": {"ready": True, "files": [
            {"ext": "REF", "name": "s.design.fasta"}, {"ext": "TSV", "name": "s.differences.tsv"}]}}
        reporting.add_download_urls(data, 5)
        self.assertEqual([f["url"] for f in data["deliverables"]["files"]],
                         ["/samples/5/download/design", "/samples/5/download/differences"])


class LibraryTieTest(PortalTest):
    def test_the_specific_variant_beats_the_library_design(self):
        import random
        from validation_engine.reference_match import rank
        rng = random.Random(4)
        plasmid = "".join(rng.choice("ACGT") for _ in range(4000))
        library = plasmid[:1200] + "NNN" + plasmid[1203:]
        ranked = rank(plasmid, [("aaa_library", library), ("zzz_variant", plasmid)])
        self.assertEqual(ranked[0].name, "zzz_variant")
        self.assertEqual(ranked[1].ambiguous, 3)


if __name__ == "__main__":
    import unittest
    unittest.main()

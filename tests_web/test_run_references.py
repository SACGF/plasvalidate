"""References uploaded with a run: each sample checked against its closest design, or its own.

Users asked for "identical to the reference: yes or no" on every clone of a batch (4 plasmids
x 12 clones), for the FASTA to come out the same way round as their design, and for no
naming rules. A run now takes one or many designs (FASTA or GenBank) on New run, on the
no-login upload or on the configure screen; each sample is checked against the design its
plasmid differs from least, or the one chosen for it (configure screen, or the sample sheet's
reference column), or none. A design can be marked as an insert. Once a sample finishes, its
reference validation report can be made automatically.

Run (web env, repo root):  python -m unittest tests_web.test_run_references -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import os
import shutil
from collections import namedtuple
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, jobs, models, references, services
from plasvalidate.config import settings
from validation_engine import pipeline

from tests_web.harness import PortalTest
from tests._support import temp_dir

_DU = namedtuple("usage", "total used free")
_FASTQ = b"@r\nACGT\n+\nIIII\n"


def _genbank(name: str, seq: str) -> str:
    """A design as SnapGene or Benchling exports it."""
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    rec = SeqRecord(Seq(seq), id=name, name=name, description="test design",
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    return buf.getvalue()


_GENBANK = _genbank("pGB_one", "ACGT" * 10)


class _Base(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.owner = models.User(email="refrun@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)

    def session(self, barcodes=("barcode01", "barcode02")):
        token = self.client.post("/runs/upload").json()["token"]
        base = settings.user_uploads_dir(self.owner.id) / f"session-{token}"
        for bc in barcodes:
            (base / "fastq_pass" / bc).mkdir(parents=True, exist_ok=True)
            (base / "fastq_pass" / bc / "r.fastq").write_bytes(_FASTQ)
        return token, base

    def design(self, token, name, body, route="/runs/upload/{t}/references"):
        return self.client.post(route.format(t=token),
                                files={"file": (name, body, "text/plain")})

    def finalize(self, token, name="batch"):
        r = self.client.post(f"/runs/upload/{token}/finalize", data={"name": name})
        self.assertEqual(r.status_code, 200, r.text)
        self.db.expire_all()
        return self.db.get(models.Run, r.json()["run_id"])


class UploadWithARunTest(_Base):
    def test_designs_become_the_runs_reference_set(self):
        token, _ = self.session()
        self.assertEqual(self.design(token, "set.fasta", b">pA\nACGTACGTAC\n>pB\nTTGACCA\n")
                         .json(), {"ok": True, "designs": 2})
        self.assertEqual(self.design(token, "one.gbk", _GENBANK.encode()).json()["designs"], 3)
        run = self.finalize(token)
        self.assertIsNotNone(run.ref_set)
        self.assertEqual(sorted(r.name for r in run.ref_set.references), ["pA", "pB", "pGB_one"])
        self.assertEqual(run.ref_set.name, "batch designs")
        self.assertTrue(all(s.reference_mode == models.REF_CLOSEST for s in run.samples))

    def test_a_file_that_isnt_a_design_is_refused_before_any_reads(self):
        token, base = self.session()
        r = self.design(token, "notes.fasta", b">x\nthis is not DNA!\n")
        self.assertEqual(r.status_code, 400)
        self.assertIn("notes.fasta couldn't be read as a design", r.json()["detail"])
        self.assertEqual(webapp._session_designs(base), [])
        r = self.design(token, "reads.fastq", _FASTQ)
        self.assertEqual(r.status_code, 400)
        self.assertIn("FASTA", r.json()["detail"])

    def test_more_designs_than_a_set_holds_are_refused(self):
        token, _ = self.session()
        many = "".join(f">d{i}\nACGT\n" for i in range(references.MAX_REF_RECORDS + 1))
        r = self.design(token, "many.fasta", many.encode())
        self.assertEqual(r.status_code, 400)
        self.assertIn(str(references.MAX_REF_RECORDS), r.json()["detail"])

    def test_a_resent_design_replaces_itself(self):
        token, base = self.session()
        self.design(token, "set.fasta", b">pA\nACGT\n")
        self.assertEqual(self.design(token, "set.fasta", b">pA\nACGT\n").json()["designs"], 1)
        self.assertEqual(len(webapp._session_designs(base)), 1)

    def test_the_sample_sheet_reference_column_chooses_per_sample(self):
        token, base = self.session(("barcode01", "barcode02", "barcode03"))
        (base / "sample_sheet.csv").write_text(
            "barcode,alias,reference\nbarcode01,a,pb\nbarcode02,b,none\nbarcode03,c,pZ\n")
        self.design(token, "set.fasta", b">pA\nACGTACGTAC\n>pB\nTTGACCA\n")
        run = self.finalize(token)
        got = {s.barcode: (s.reference_mode, s.reference.name if s.reference else None)
               for s in run.samples}
        self.assertEqual(got, {"barcode01": ("chosen", "pB"), "barcode02": ("none", None),
                               "barcode03": ("closest", None)})
        (problem,) = services.sheet_reference_problems(run)
        self.assertIn("barcode03 names the reference 'pZ'", problem)
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn("barcode03 names the reference", page)
        self.assertIn('class="rowref', page)

    def test_without_designs_nothing_changes(self):
        token, _ = self.session()
        run = self.finalize(token)
        self.assertIsNone(run.ref_set_id)
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn("Upload references", page)
        self.assertNotIn('class="rowref', page)

    def test_the_downloaded_sheet_carries_the_choice(self):
        token, base = self.session(("barcode01", "barcode02"))
        (base / "sample_sheet.csv").write_text(
            "barcode,alias,reference\nbarcode01,a,pB\nbarcode02,b,\n")
        self.design(token, "set.fasta", b">pA\nACGTACGTAC\n>pB\nTTGACCA\n")
        run = self.finalize(token)
        lines = services.samplesheet_csv(run).splitlines()
        self.assertEqual(lines[0], "barcode,alias,approx_size,client,config,reference,type")
        self.assertTrue(lines[1].endswith(",pB,test_sample"))
        self.assertTrue(lines[2].endswith(",,test_sample"))


class ConfigureScreenTest(_Base):
    def run_with_set(self):
        token, _ = self.session()
        self.design(token, "set.fasta", b">pA\nACGTACGTAC\n>pB\nTTGACCA\n")
        return self.finalize(token)

    def test_choose_a_design_per_sample_and_for_all(self):
        run = self.run_with_set()
        s1, s2 = run.samples
        pb = references.find_record(run.ref_set, "pB")
        r = self.client.post(f"/samples/{s1.id}/set-reference", data={"reference": str(pb.id)})
        self.assertEqual(r.json(), {"ok": True})
        r = self.client.post(f"/samples/{s2.id}/set-reference", data={"reference": "none"})
        self.db.expire_all()
        self.assertEqual((s1.reference_mode, s1.reference_id), ("chosen", pb.id))
        self.assertEqual(s2.reference_mode, "none")
        self.client.post(f"/runs/{run.id}/bulk-reference", data={"reference": "closest",
                                                                 "all": "1"})
        self.db.expire_all()
        self.assertEqual({s.reference_mode for s in run.samples}, {"closest"})

    def test_a_design_from_another_set_is_refused(self):
        run = self.run_with_set()
        other = references.create_set(self.db, self.owner.id, "other", None, ">pX\nACGT\n")
        r = self.client.post(f"/samples/{run.samples[0].id}/set-reference",
                             data={"reference": str(other.references[0].id)})
        self.assertEqual(r.status_code, 404)

    def test_upload_designs_or_use_a_saved_set_on_the_configure_screen(self):
        token, _ = self.session()
        run = self.finalize(token)
        r = self.client.post(f"/runs/{run.id}/references/upload",
                             files=[("designs", ("a.fasta", b">pA\nACGT\n", "text/plain")),
                                    ("designs", ("b.gb", _GENBANK.encode(), "text/plain"))])
        self.assertEqual(r.status_code, 303)
        self.db.expire_all()
        self.assertEqual(sorted(x.name for x in run.ref_set.references), ["pA", "pGB_one"])
        saved = references.create_set(self.db, self.owner.id, "library", None, ">pL\nACGT\n")
        self.client.post(f"/runs/{run.id}/references/use", data={"set_id": str(saved.id)})
        self.db.expire_all()
        self.assertEqual(run.ref_set_id, saved.id)
        self.client.post(f"/runs/{run.id}/references/use", data={"set_id": ""})
        self.db.expire_all()
        self.assertIsNone(run.ref_set_id)

    def test_someone_elses_set_cant_be_used(self):
        run = self.run_with_set()
        stranger = models.User(email="stranger@t.test", password_hash="x")
        self.db.add(stranger)
        self.db.commit()
        theirs = references.create_set(self.db, stranger.id, "theirs", None, ">pS\nACGT\n")
        r = self.client.post(f"/runs/{run.id}/references/use", data={"set_id": str(theirs.id)})
        self.assertEqual(r.status_code, 404)
        r = self.client.post(f"/references/{theirs.references[0].id}/insert", data={"on": "1"})
        self.assertEqual(r.status_code, 404)

    def test_mark_a_design_as_an_insert(self):
        run = self.run_with_set()
        pa = references.find_record(run.ref_set, "pA")
        self.assertEqual(self.client.post(f"/references/{pa.id}/insert", data={"on": "1"})
                         .json(), {"ok": True, "insert": True})
        self.db.expire_all()
        self.assertTrue(pa.is_insert)

    def test_submit_keeps_the_validation_report_switch(self):
        run = self.run_with_set()
        with mock.patch.object(services, "submit_run", return_value=2):
            self.client.post(f"/runs/{run.id}/submit", data={"crosscheck": "1"})
        self.db.expire_all()
        self.assertFalse(run.auto_validate)       # unticked: not sent

    def test_a_submitted_run_keeps_its_references(self):
        run = self.run_with_set()
        run.submitted = True
        self.db.commit()
        r = self.client.post(f"/samples/{run.samples[0].id}/set-reference",
                             data={"reference": "none"})
        self.assertEqual(r.status_code, 409)

    def test_deleting_the_set_leaves_the_run_checked_against_nothing(self):
        run = self.run_with_set()
        s1 = run.samples[0]
        s1.reference_mode, s1.reference_id = "chosen", run.ref_set.references[0].id
        self.db.commit()
        references.delete_set(self.db, run.ref_set_id)
        self.db.expire_all()
        self.assertIsNone(run.ref_set_id)
        self.assertIsNone(s1.reference_id)


class LibraryPageTest(_Base):
    def test_the_library_page_marks_inserts_too(self):
        rs = references.create_set(self.db, self.owner.id, "lib", None, ">pA\nACGT\n")
        rs.references[0].is_insert = True
        self.db.commit()
        page = self.client.get("/references").text
        self.assertIn(f'class="refins" data-ref="{rs.references[0].id}" checked', page)
        self.assertIn("GenBank", page)


class LibraryUploadTest(_Base):
    def test_a_genbank_and_a_fasta_file_make_one_set(self):
        r = self.client.post("/references", data={"name": "mixed"}, files=[
            ("full_fasta", ("a.gbk", _GENBANK.encode(), "text/plain")),
            ("full_fasta", ("b.fasta", b">pB\nACGTT\n", "text/plain"))])
        self.assertEqual(r.status_code, 302, r.text)
        rs = self.db.query(models.ReferenceSet).filter_by(name="mixed").one()
        self.assertEqual([x.name for x in rs.references], ["pGB_one", "pB"])


class WorkerTest(_Base):
    """What run_sample_job hands the pipeline, and the report it queues afterwards."""

    def setUp(self):
        super().setUp()
        saved = {k: os.environ.get(k) for k in ("TMPDIR", "TEMP", "TMP")}

        def restore():
            for k, v in saved.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v
        self.addCleanup(restore)

    def _run(self, mode="closest", insert=False, ok=False):
        raw = temp_dir(self)
        (raw / "barcode01").mkdir()
        (raw / "barcode01" / "r.fastq").write_bytes(_FASTQ)
        run, (sample,) = self.make_run(1, job_status=models.JOB_QUEUED)
        run.raw_path = str(raw)
        rs = references.create_set(self.db, run.owner_id, "s", None,
                                   ">pA\nACGTACGTAC\n>pB\nTTGACCAGGA\n")
        run.ref_set_id = rs.id
        rs.references[0].is_insert = insert
        if mode == "chosen":
            sample.reference_mode, sample.reference_id = "chosen", rs.references[1].id
        else:
            sample.reference_mode = mode
        self.db.commit()
        seen = {}

        def fake_run_barcode(barcode, raw_dir, subtree, config, **kw):
            seen["config"], seen["refs"] = config, kw.get("references")
            seen["text"] = kw["references"].read_text() if kw.get("references") else None
            if ok:
                return pipeline.BarcodeResult(barcode=barcode, subtree=subtree, status="ok",
                                              produced=True, length=10, circular=True)
            return pipeline.BarcodeResult(barcode=barcode, subtree=subtree, status="error",
                                          error="stopped by the test")
        with mock.patch.object(pipeline, "run_barcode", fake_run_barcode):
            jobs.run_sample_job(sample.id)
        return seen, sample

    def test_closest_hands_every_design_over(self):
        seen, _ = self._run("closest", insert=True)
        self.assertEqual(seen["config"].reference_match, "closest")
        self.assertEqual(seen["config"].reference_inserts, ("pA",))
        self.assertEqual(seen["text"], ">pA\nACGTACGTAC\n>pB\nTTGACCAGGA\n")

    def test_a_chosen_design_alone(self):
        seen, _ = self._run("chosen")
        self.assertEqual(seen["config"].reference_match, "name")
        self.assertEqual(seen["text"], ">pB\nTTGACCAGGA\n")

    def test_none_hands_over_nothing(self):
        seen, _ = self._run("none")
        self.assertIsNone(seen["refs"])
        self.assertEqual(seen["config"].reference_match, "name")

    def test_a_finished_sample_queues_its_validation_report(self):
        with mock.patch.object(references, "start_set_validation") as by_set, \
                mock.patch("validation_engine.qc.run", return_value=[]), \
                mock.patch.object(jobs, "_flush_deliverables", side_effect=lambda st, s, sh, *a, **k: st):
            _seen, sample = self._run("closest", ok=True)
        self.assertEqual(self.reload(sample.job).status, models.JOB_DONE)
        by_set.assert_called_once()
        self.assertEqual(by_set.call_args.args[1], sample.id)

    def test_with_the_switch_off_no_report_is_queued(self):
        with mock.patch.object(references, "start_set_validation") as by_set:
            run, (sample,) = self.make_run(1, job_status=models.JOB_DONE)
            rs = references.create_set(self.db, run.owner_id, "s", None, ">pA\nACGT\n")
            run.ref_set_id, run.auto_validate = rs.id, False
            self.db.commit()
            jobs._auto_validate(self.db, sample)
        by_set.assert_not_called()


class NoLoginTest(_Base):
    def setUp(self):
        super().setUp()
        webapp.app.dependency_overrides.clear()
        self.slots = {}
        self._patch(jobs, "sample_run_guard",
                    lambda ip: (False, None) if ip in self.slots
                    else (self.slots.__setitem__(ip, "1") or (True, None)))
        self._patch(jobs, "store_sample_run", lambda ip, v: self.slots.__setitem__(ip, v))
        self._patch(jobs, "peek_sample_run", lambda ip: None)
        self._patch(jobs, "release_sample_run", lambda ip: self.slots.pop(ip, None))

    def test_a_no_login_run_with_designs(self):
        token = self.client.post("/demo/upload").json()["token"]
        self.client.post(f"/demo/upload/{token}/file", data={"relpath": "barcode01/r.fastq"},
                         files={"file": ("r.fastq", _FASTQ, "text/plain")})
        r = self.design(token, "set.fasta", b">pA\nACGTACGTAC\n",
                        route="/demo/upload/{t}/references")
        self.assertEqual(r.json()["designs"], 1)
        r = self.client.post(f"/demo/upload/{token}/finalize", data={"auto_validate": "0"})
        self.assertEqual(r.status_code, 200, r.text)
        self.db.expire_all()
        run = self.db.query(models.Run).one()
        self.assertEqual([x.name for x in run.ref_set.references], ["pA"])
        self.assertFalse(run.auto_validate)
        # its designs go with it; another run's set is untouched
        set_id = run.ref_set_id
        services.delete_run(self.db, run.id)
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.ReferenceSet, set_id))

    def test_clearing_one_sample_keeps_the_runs_designs(self):
        run, (s1, s2) = self.make_run(2, job_status=models.JOB_DONE)
        su = webapp._sample_user(self.db)
        run.owner_id = su.id
        rs = references.create_set(self.db, su.id, "designs-x", None, ">pA\nACGT\n")
        run.ref_set_id = rs.id
        self.db.add(models.RefValidation(sample_id=s1.id, set_id=rs.id,
                                         reference_id=rs.references[0].id,
                                         status=models.JOB_DONE))
        self.db.commit()
        services.clear_samples(self.db, run.id, [s1.id])
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.ReferenceSet, rs.id))


class ValidationRankingTest(PortalTest):
    def test_the_validation_names_the_design_the_run_was_checked_against(self):
        """A whole design with one substitution ranks above an insert that matches exactly
        (identity first used to put the insert first)."""
        from validation_engine import reference_match as rm
        import random
        rng = random.Random(3)
        plasmid = "".join(rng.choice("ACGT") for _ in range(4000))
        i = 3000
        other = next(b for b in "ACGT" if b != plasmid[i])
        design = plasmid[:i] + other + plasmid[i + 1:]
        ranked = rm.rank(plasmid, [("insert", plasmid[500:1500]), ("design", design)])
        self.assertEqual(ranked[0].name, "design")


if __name__ == "__main__":
    import unittest
    unittest.main()

"""The API's runs, uploads and samples (1.3.1, P1b): create, upload, submit, poll, fetch.

Uploads are the browser's own multipart format, so the portal's caps and quota apply as
they are; the run exists once the upload is submitted. Uses the harness's fake queue.

Run (web env, repo root):  python -m unittest tests_web.test_api_v1_runs -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import json
from unittest import mock

from plasvalidate import api_tokens, jobs, models
from plasvalidate import app as webapp
from plasvalidate.config import settings

from tests_web.test_api_tokens import ApiCase

FASTQ = b"@r1\nACGTACGT\n+\nIIIIIIII\n"


class _Runs(ApiCase):
    def setUp(self):
        super().setUp()
        self.c = self.api(self.token())

    def new(self, name="LIMS batch 7", **extra):
        r = self.c.post("/api/v1/runs", json={"name": name, **extra})
        self.assertEqual(r.status_code, 201, r.text)
        return r.json()["upload_id"]

    def send(self, upload_id, relpath, body=FASTQ):
        return self.c.post(f"/api/v1/uploads/{upload_id}/files", data={"relpath": relpath},
                           files={"file": (relpath.rsplit("/", 1)[-1], body, "text/plain")})


class UploadAndSubmitTest(_Runs):
    def test_the_whole_way(self):
        uid = self.new()
        for bc in ("barcode01", "barcode02"):
            r = self.send(uid, f"fastq_pass/{bc}/reads_0.fastq")
            self.assertEqual(r.status_code, 200, r.text)
            self.assertEqual((r.json()["ok"], r.json()["barcode"]), (True, bc))
        self.assertTrue(self.send(uid, "fastq_pass/notes.txt", b"hello").json()["skipped"])
        sheet = b"barcode,alias\nbarcode01,pMYB-1\nbarcode02,pMYB-2\n"
        r = self.c.post(f"/api/v1/uploads/{uid}/sample-sheet",
                        files={"file": ("sheet.csv", sheet, "text/csv")})
        self.assertEqual((r.status_code, r.json()["samples"]), (200, 2))
        state = self.c.get(f"/api/v1/uploads/{uid}").json()
        held = json.dumps(state["files"])          # the skipped file is noted as sent too
        self.assertIn("barcode01/reads_0.fastq", held)
        self.assertIn("barcode02/reads_0.fastq", held)
        self.assertTrue(state["sheet"])
        r = self.c.post(f"/api/v1/uploads/{uid}/submit", json={"crosscheck": False})
        self.assertEqual(r.status_code, 202, r.text)
        body = r.json()
        self.assertEqual((body["schema_version"], body["queued"]), (1, 2))
        rid = body["run_id"]
        self.assertEqual(len(self.enqueued), 2)
        run = self.c.get(f"/api/v1/runs/{rid}").json()
        self.assertEqual((run["name"], run["status"], run["counts"]["queued"]),
                         ("LIMS batch 7", "queued", 2))
        self.assertEqual(sorted(s["alias"] for s in run["samples"]), ["pMYB-1", "pMYB-2"])
        self.db.expire_all()
        dbrun = self.db.get(models.Run, rid)
        self.assertEqual((dbrun.owner_id, dbrun.submitted, dbrun.crosscheck),
                         (self.user.id, True, False))
        # submitted once: again is 409, and the upload is a run now
        r = self.c.post(f"/api/v1/uploads/{uid}/submit", json={})
        self.assertEqual((r.status_code, r.json()["detail"]), (409, "already submitted"))
        self.assertEqual(self.send(uid, "fastq_pass/barcode03/r.fastq").status_code, 409)

    def test_retention_and_designs_at_submit(self):
        uid = self.new()
        self.send(uid, "fastq_pass/barcode01/r.fastq")
        design = b">pMYB\n" + b"ACGT" * 300 + b"\n"
        r = self.c.post(f"/api/v1/uploads/{uid}/references",
                        files={"file": ("pMYB.fasta", design, "text/plain")})
        self.assertEqual(r.status_code, 200, r.text)
        r = self.c.post(f"/api/v1/uploads/{uid}/submit", json={"keep_results_days": 5})
        self.assertEqual(r.status_code, 400)
        self.assertIn("Offered: 7, 30, 90", r.json()["detail"])
        r = self.c.post(f"/api/v1/uploads/{uid}/submit", json={"keep_results_days": 90})
        self.assertEqual(r.status_code, 202, r.text)
        self.db.expire_all()
        run = self.db.get(models.Run, r.json()["run_id"])
        self.assertEqual(run.keep_results_days, 90)
        self.assertIsNotNone(run.ref_set_id)

    def test_cancel_an_upload(self):
        uid = self.new()
        self.send(uid, "fastq_pass/barcode01/r.fastq")
        base = settings.user_uploads_dir(self.user.id) / f"session-{uid}"
        self.assertTrue(base.exists())
        self.assertEqual(self.c.delete(f"/api/v1/uploads/{uid}").status_code, 200)
        self.assertFalse(base.exists())
        self.assertEqual(self.c.get(f"/api/v1/uploads/{uid}").status_code, 404)

    def test_another_accounts_upload_is_not_found(self):
        uid = self.new()
        other = self.make_user("o@t.test")
        c = self.api(self.token(other))
        self.assertEqual(c.get(f"/api/v1/uploads/{uid}").status_code, 404)
        self.assertEqual(c.post(f"/api/v1/uploads/{uid}/files", data={"relpath": "a.fastq"},
                                files={"file": ("a.fastq", FASTQ, "text/plain")}).status_code, 404)
        self.assertEqual(c.post(f"/api/v1/uploads/{uid}/submit", json={}).status_code, 404)

    def test_a_browser_upload_is_not_the_apis(self):
        web = self.login(self.user)
        browser_upload = web.post("/runs/upload").json()["token"]
        self.assertEqual(self.c.get(f"/api/v1/uploads/{browser_upload}").status_code, 404)

    def test_at_most_five_open(self):
        for _ in range(api_tokens.max_open_uploads()):
            self.new()
        r = self.c.post("/api/v1/runs", json={"name": "sixth"})
        self.assertEqual(r.status_code, 409)

    def test_the_run_cap_applies_by_declared_length(self):
        uid = self.new()
        r = self.c.post(f"/api/v1/uploads/{uid}/files",
                        headers={"content-length": str(webapp.MAX_RUN_BYTES + 10**7),
                                 "content-type": "multipart/form-data; boundary=x"},
                        content=b"--x--\r\n")
        self.assertEqual(r.status_code, 413)

    def test_a_bad_body_is_400_json(self):
        r = self.c.post("/api/v1/runs", content=b"not json",
                        headers={"content-type": "application/json"})
        self.assertEqual(r.status_code, 400)
        self.assertEqual(r.json()["schema_version"], 1)

    def test_a_lab_must_be_ones_own(self):
        r = self.c.post("/api/v1/runs", json={"name": "x", "lab_id": 12345})
        self.assertEqual(r.status_code, 400)

    def test_the_queue_down_is_503(self):
        uid = self.new()
        self.send(uid, "fastq_pass/barcode01/r.fastq")
        with mock.patch.object(jobs, "queue_available", lambda: False):
            r = self.c.post(f"/api/v1/uploads/{uid}/submit", json={})
        self.assertEqual(r.status_code, 503)


class ResultsTest(_Runs):
    def setUp(self):
        super().setUp()
        self.run, (self.s,) = self.make_run(1, job_status=models.JOB_DONE)
        self.run.owner_id, self.run.submitted = self.user.id, True
        self.s.alias = "pMYB-1"
        job = self.s.job
        job.verdict, job.length, job.verdict_reason = "WARN", 5021, "a reason; another"
        job.finished_at = __import__("datetime").datetime.now(__import__("datetime").timezone.utc)
        d = settings.user_deliverables_dir(self.user.id) / f"run{self.run.id}" / "barcode01"
        d.mkdir(parents=True, exist_ok=True)
        (d / "pMYB-1.final.fasta").write_text(">pMYB-1\nACGT\n")
        (d / "report.html").write_text("<html>report</html>")
        (d / "qc_summary.tsv").write_text(
            "barcode\talias\texpected_size\tverdict\tlength\tcircular\tcoverage\tfeatures\t"
            "ref_identity\tref_variants\treasons\tplasmid_purity\n"
            "barcode01\tpMYB-1\t5000\tWARN\t5021\tyes\t85\t14\t\t\ta reason; another\t0.991\n")
        job.deliverables_path = str(d)
        self.db.commit()
        self.d = d

    def test_a_sample_from_before_1_3_1(self):
        r = self.c.get(f"/api/v1/samples/{self.s.id}").json()
        self.assertEqual((r["verdict"], r["reasons"]), ("WARN", ["a reason", "another"]))
        self.assertEqual((r["measured"]["length"], r["measured"]["circular"],
                          r["measured"]["plasmid_purity"]), (5021, True, 0.991))
        self.assertIn("fasta", r["files"])
        self.assertIn("qc", r["files"])
        self.assertNotIn("provenance", r["files"])
        qc = self.c.get(f"/api/v1/samples/{self.s.id}/files/qc").json()
        self.assertEqual((qc["schema_version"], qc["verdict"]), (1, "WARN"))
        self.assertEqual(self.c.get(f"/api/v1/samples/{self.s.id}/files/fasta").text,
                         ">pMYB-1\nACGT\n")
        self.assertEqual(self.c.get(f"/api/v1/samples/{self.s.id}/files/provenance").status_code,
                         404)
        self.assertEqual(self.c.get(f"/api/v1/samples/{self.s.id}/files/../../x").status_code,
                         404)

    def test_provenance_is_served_when_the_engine_wrote_it(self):
        (self.d / "pMYB-1.provenance.json").write_text(json.dumps({"schema_version": 1}))
        r = self.c.get(f"/api/v1/samples/{self.s.id}").json()
        self.assertIn("provenance", r["files"])
        p = self.c.get(f"/api/v1/samples/{self.s.id}/files/provenance")
        self.assertEqual((p.status_code, p.json()), (200, {"schema_version": 1}))

    def test_the_run_and_the_list(self):
        r = self.c.get(f"/api/v1/runs/{self.run.id}").json()
        self.assertEqual((r["status"], r["counts"]["done"]), ("finished", 1))
        self.assertIsNotNone(r["results_expire_at"])
        runs = self.c.get("/api/v1/runs?limit=1").json()
        self.assertEqual([x["id"] for x in runs["runs"]], [self.run.id])

    def test_no_delete_over_the_api(self):
        for path in (f"/api/v1/runs/{self.run.id}", f"/api/v1/samples/{self.s.id}"):
            self.assertEqual(self.c.delete(path).status_code, 405, path)
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.Run, self.run.id))


class QcJsonTest(ApiCase):
    def test_the_deliverables_get_a_qc_json(self):
        from plasvalidate import qc_json
        sub = settings.scratch_dir / "qcj"
        sub.mkdir(parents=True, exist_ok=True)
        (sub / "qc_summary.tsv").write_text(
            "barcode\talias\texpected_size\tverdict\tlength\tcircular\treasons\n"
            "barcode01\t=cmd\t\tPASS\t4000\tno\t\n")
        out = qc_json.write(sub, sub / "qc_summary.tsv", "barcode01")
        rec = json.loads(out.read_text())
        self.assertEqual((rec["schema_version"], rec["alias"], rec["reasons"],
                          rec["measured"]["circular"], rec["expected_size"]),
                         (1, "=cmd", [], False, None))
        self.assertIsNone(qc_json.write(sub, sub / "qc_summary.tsv", "barcode99"))


if __name__ == "__main__":
    import unittest
    unittest.main()

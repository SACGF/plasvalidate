"""Primers in the portal (primers.py): uploaded on a run's configure screen, else the reference
set's stored file; each sample's insert found by them, its FASTA and the run's insert table
downloadable, the insert linked by its own key (not as the final FASTA).

Run (web env, repo root):  python -m unittest tests_web.test_primers_portal -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
import os
import shutil
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, jobs, models, primers, references, reporting
from plasvalidate.config import settings
from validation_engine import pipeline

from tests_web.harness import PortalTest
from tests._support import temp_dir

F, R = "CAGGAAACAGCTATGAC", "TGTAAAACGACGGCCAGT"
GOOD = f"m13\t{F}\t{R}\t\t\n".encode()


class _Base(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.run_, self.samples = self.make_run(2)
        owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _upload(self, data: bytes):
        return self.client.post(f"/runs/{self.run_.id}/primers",
                                files={"primers": ("p.tsv", data, "text/tab-separated-values")})


class TestUpload(_Base):
    def test_a_good_file_is_kept_as_the_runs(self):
        r = self._upload(GOOD)
        self.assertEqual(r.status_code, 303)
        run = self.reload(self.run_)
        self.assertTrue(run.primers_path.endswith(f"{run.token}.primers.tsv"))
        with open(run.primers_path, "rb") as fh:
            self.assertEqual(fh.read(), GOOD)
        self.assertEqual(primers.info(run), {"own": True, "names": ["m13"]})
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn("Each sample's insert is found by m13", page)
        self.assertIn("Remove these primers", page)

    def test_a_header_line_is_refused_naming_line_1(self):
        r = self._upload(b"name\tforward\treverse\n" + GOOD)
        self.assertEqual(r.status_code, 400)
        self.assertIn("That primers file wasn&#39;t used: line 1:", r.text)
        self.assertIsNone(self.reload(self.run_).primers_path)

    def test_too_big_or_too_short(self):
        self.assertEqual(self._upload(b"#" * (primers.MAX_BYTES + 10)).status_code, 400)
        r = self._upload(b"short\tACGTACGT\tACGTACGTACGTACGTAC\n")
        self.assertEqual(r.status_code, 400)
        self.assertIn("at least 15", r.text)

    def test_clear(self):
        self._upload(GOOD)
        path = self.reload(self.run_).primers_path
        self.assertEqual(self.client.post(f"/runs/{self.run_.id}/primers/clear").status_code, 303)
        self.assertIsNone(self.reload(self.run_).primers_path)
        self.assertFalse(os.path.exists(path))

    def test_a_submitted_run_cant_change_them(self):
        self.run_.submitted = True
        self.db.commit()
        self.assertEqual(self._upload(GOOD).status_code, 409)

    def test_the_sets_primers_are_the_fallback(self):
        rs = references.create_set(self.db, self.run_.owner_id, "Lab set", None,
                                   ">pA\nACGTACGTAC\n", primers_text=GOOD.decode())
        self.run_.ref_set_id = rs.id
        self.db.commit()
        run = self.reload(self.run_)
        self.assertEqual(str(primers.for_run(run)), rs.references[0].primers_path)
        self.assertEqual(primers.info(run), {"own": False, "set": "Lab set", "names": ["m13"]})
        self.assertIn("Using the primers stored with <b>Lab set</b> (m13)",
                      self.client.get(f"/runs/{run.id}").text)
        self._upload(f"T7\t{R}\t{F}\n".encode())                  # the run's own win
        self.assertEqual(primers.info(self.reload(self.run_))["names"], ["T7"])


class TestJob(_Base):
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

    def _job(self):
        raw = temp_dir(self)
        (raw / "barcode01").mkdir()
        (raw / "barcode01" / "r.fastq").write_bytes(b"@r\nACGT\n+\nIIII\n")
        sample = self.samples[0]
        self.run_.raw_path = str(raw)
        sample.job.status = models.JOB_QUEUED
        self.db.commit()
        seen = {}

        def fake_run_barcode(barcode, raw_dir, subtree, config, **kw):
            seen.update(kw)
            seen["text"] = kw["primers"].read_bytes() if kw.get("primers") else None
            ins = kw.get("insert_references")
            seen["inserts"] = ins.read_text() if ins else None
            return pipeline.BarcodeResult(barcode=barcode, subtree=subtree, status="error",
                                          error="stopped by the test")
        with mock.patch.object(pipeline, "run_barcode", fake_run_barcode):
            jobs.run_sample_job(sample.id)
        return seen

    def test_run_barcode_gets_the_primers(self):
        self._upload(GOOD)
        seen = self._job()
        self.assertEqual(seen["primers"].name, "primers.tsv")
        self.assertEqual(seen["primers"].parent.name, "_references")
        self.assertEqual(seen["text"], GOOD)

    def test_without_primers_run_barcode_gets_none(self):
        seen = self._job()
        self.assertIsNone(seen["primers"])

    def test_the_designs_inserts_are_handed_over_by_name(self):
        rs = references.create_set(self.db, self.run_.owner_id, "s", None, ">pA\nACGTACGTAC\n",
                                   insert_text=">pA\nACGTAC\n", primers_text=GOOD.decode())
        self.run_.ref_set_id = rs.id
        self.db.commit()
        seen = self._job()
        self.assertEqual(seen["inserts"], ">pA\nACGTAC\n")
        self.assertEqual(seen["text"], GOOD)


class TestDownloads(_Base):
    def _finish(self, s, rows):
        d = settings.user_deliverables_dir(self.run_.owner_id) / f"run{self.run_.id}" / s.barcode
        d.mkdir(parents=True)
        (d / f"{s.alias}.final.fasta").write_text(f">{s.alias}\nACGT\n")
        (d / f"{s.alias}.insert.fasta").write_text(f">{s.alias} primers=m13\nAC\n")
        (d / "inserts.tsv").write_text("barcode\talias\tprimers\tstatus\n" + rows)
        s.job.status, s.job.deliverables_path = models.JOB_DONE, str(d)
        s.job.finished_at = dt.datetime(2026, 11, 4, tzinfo=dt.timezone.utc)
        self.db.commit()

    def test_the_insert_fasta_and_the_runs_table(self):
        s1, s2 = self.samples
        self._finish(s1, "barcode01\ts1\tm13\tfound\n")
        self._finish(s2, "barcode02\ts2\tm13\tnot_found\n")
        r = self.client.get(f"/samples/{s1.id}/download/insert")
        self.assertEqual(r.status_code, 200)
        self.assertIn("s1.insert.fasta", r.headers["content-disposition"])
        self.assertTrue(r.text.startswith(">s1 primers=m13"))
        t = self.client.get(f"/runs/{self.run_.id}/inserts.tsv")
        self.assertEqual(t.status_code, 200)
        self.assertEqual(t.text, "barcode\talias\tprimers\tstatus\nbarcode01\ts1\tm13\tfound\n"
                                 "barcode02\ts2\tm13\tnot_found\n")
        self.assertIn("test_run_inserts.tsv", t.headers["content-disposition"])
        # the run page links the table once the run has primers and is submitted
        self._upload(GOOD)
        run = self.reload(self.run_)
        run.submitted = True
        self.db.commit()
        page = self.client.get(f"/runs/{run.id}").text
        self.assertIn(f'href="/runs/{run.id}/inserts.tsv"', page)

    def test_no_table_is_a_404(self):
        self.assertEqual(self.client.get(f"/runs/{self.run_.id}/inserts.tsv").status_code, 404)

    def test_the_insert_is_linked_by_its_key(self):
        data = {"deliverables": {"ready": True, "files": [
            {"ext": "FASTA", "name": "s1.final.fasta"},
            {"ext": "FASTA", "key": "insert", "name": "s1.insert.fasta"}]}}
        reporting.add_download_urls(data, 5)
        self.assertEqual([f["url"] for f in data["deliverables"]["files"]],
                         ["/samples/5/download/fasta", "/samples/5/download/insert"])

    def test_the_table_is_kept_with_the_deliverables(self):
        sub = temp_dir(self) / "barcode01"
        (sub / "12b_inserts").mkdir(parents=True)
        (sub / "12b_inserts" / "insert_summary.tsv").write_text(
            "barcode\talias\tprimers\tstatus\nbarcode01\t=cmd\tm13\tfound\n")
        with mock.patch.object(reporting, "extract", side_effect=RuntimeError("no report")):
            deliv = jobs._flush_deliverables(sub, self.samples[0], None)
        self.assertEqual((deliv / "inserts.tsv").read_text(),
                         "barcode\talias\tprimers\tstatus\nbarcode01\t'=cmd\tm13\tfound\n")


class TestSchema(PortalTest):
    def test_the_column_is_added_to_an_old_database(self):
        from sqlalchemy import inspect, text
        from plasvalidate import db
        with db.engine.begin() as c:
            c.execute(text("ALTER TABLE run DROP COLUMN primers_path"))
        self.assertNotIn("primers_path", {c["name"] for c in inspect(db.engine).get_columns("run")})
        db.init_db()
        self.assertIn("primers_path", {c["name"] for c in inspect(db.engine).get_columns("run")})


if __name__ == "__main__":
    import unittest
    unittest.main()

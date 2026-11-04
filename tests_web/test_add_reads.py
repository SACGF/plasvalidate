"""More reads for a finished sample (#19): a second flow cell or a top-up run, added beside
its first reads, then the sample runs again on all of them.

Run (web env, repo root):  python -m unittest tests_web.test_add_reads -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import shutil

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, jobs, models
from plasvalidate.config import settings

from tests_web.harness import PortalTest
from tests_web.test_upload_resume import _DU, _READS


class _Uploaded(PortalTest):
    def setUp(self):
        super().setUp()
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)
        self.run_, self.samples = self.make_run(2, job_status=models.JOB_DONE)
        self.owner = self.db.get(models.User, self.run_.owner_id)
        root = settings.user_uploads_dir(self.owner.id) / "session-addreadstoken0000"
        shutil.rmtree(root, ignore_errors=True)
        self.raw = root / "fastq_pass"
        for s in self.samples:
            (self.raw / s.barcode).mkdir(parents=True)
            (self.raw / s.barcode / "reads.fastq").write_bytes(_READS)
        self.run_.raw_path = str(self.raw)
        self.run_.submitted = True
        self.db.commit()
        self._patch(jobs, "queue_available", lambda: True)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.s = self.samples[0]

    def send(self, name="reads.fastq", batch="ab12cd34", data=_READS):
        return self.client.post(f"/samples/{self.s.id}/add-reads/file?batch={batch}",
                                data={"relpath": f"other_flowcell/barcode07/{name}"},
                                files={"file": (name, data, "text/plain")})


class AddReadsTest(_Uploaded):
    def test_the_page_says_what_it_holds(self):
        page = " ".join(self.client.get(f"/samples/{self.s.id}/add-reads").text.split())
        self.assertIn("Add reads to <span class=\"mono\">s1</span>", page)
        self.assertIn("It has 1 read file now", page)

    def test_they_join_its_own_reads_whatever_their_folder(self):
        r = self.send()
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(r.json()["barcode"], self.s.barcode)        # not barcode07
        here = sorted(p.name for p in (self.raw / self.s.barcode).iterdir())
        self.assertEqual(here, ["added-ab12cd34-reads.fastq", "reads.fastq"])
        self.assertEqual((self.raw / self.s.barcode / "reads.fastq").read_bytes(), _READS)
        self.assertFalse((self.raw / "barcode07").exists())
        self.send()                                                  # a retry replaces its copy
        self.assertEqual(len(list((self.raw / self.s.barcode).iterdir())), 2)

    def test_then_it_runs_again(self):
        self.send()
        r = self.client.post(f"/samples/{self.s.id}/add-reads/done")
        self.assertEqual(r.json(), {"ok": True, "url": f"/runs/{self.run_.id}"})
        self.assertEqual([sid for sid, _ in self.enqueued], [self.s.id])
        self.db.refresh(self.s.job)
        self.assertEqual(self.s.job.status, models.JOB_QUEUED)

    def test_reads_removed_already_are_said_and_it_runs_on_the_new_ones(self):
        shutil.rmtree(self.raw.parent)
        self.assertIn("will run on the reads you add here only", " ".join(
            self.client.get(f"/samples/{self.s.id}/add-reads").text.split()))
        self.assertEqual(self.send().status_code, 200)
        self.assertEqual(self.client.post(f"/samples/{self.s.id}/add-reads/done").json()["ok"], True)

    def test_not_while_it_runs_or_for_a_server_folder(self):
        self.s.job.status = models.JOB_RUNNING
        self.db.commit()
        self.assertEqual(self.send().status_code, 409)
        self.s.job.status = models.JOB_DONE
        self.run_.raw_path = "/srv/minknow/run1/fastq_pass"
        self.db.commit()
        self.assertEqual(self.client.get(f"/samples/{self.s.id}/add-reads").status_code, 409)

    def test_a_bad_batch_or_another_account(self):
        self.assertEqual(self.send(batch="../x").status_code, 400)
        other = models.User(email="nosy4@t.test", password_hash="x")
        self.db.add(other)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: other
        self.assertEqual(self.send().status_code, 404)

    def test_the_run_page_offers_it(self):
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn(f'<a href="/samples/{self.s.id}/add-reads"', page)


if __name__ == "__main__":
    import unittest
    unittest.main()

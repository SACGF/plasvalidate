"""The web workers don't redo work on every request.

The two web workers that stream uploads also did: a walk of the user's whole storage tree for
every uploaded file (on the event loop, so every other request waited), a full parse of every
reference file already sent for each new one, and a console poll every 1.5 s, forever, that
built a row for every sample the user had ever run. Now the quota is worked out once when an
upload starts (and what other uploads add at the same time counts against it, which also
closes a race where two uploads could each fill the quota), only the new reference file is
parsed, and the console asks only for the runs on its page, every 1.5 s while something is
queued or running and every 15 s otherwise, and not at all while its tab is hidden.

Run (web env, repo root):  python -m unittest tests_web.test_web_load -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
import shutil
from collections import namedtuple
from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, config, models
from plasvalidate import references as references_mod
from plasvalidate.config import settings

from tests_web.harness import PortalTest

_DU = namedtuple("usage", "total used free")
MIB = 1024**2
PKG = Path(webapp.__file__).parent


def _reads(n_bytes: int) -> bytes:
    rec = b"@r\n" + b"A" * 60 + b"\n+\n" + b"I" * 60 + b"\n"
    return rec * (n_bytes // len(rec))


class _Signed(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        orig = shutil.disk_usage
        shutil.disk_usage = lambda _p: _DU(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)
        self.owner = models.User(email="load@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def send(self, token, rel, data):
        return self.client.post(f"/runs/upload/{token}/file", data={"relpath": rel},
                                files={"file": (rel.rsplit("/", 1)[-1], data, "text/plain")})


class QuotaOnceTest(_Signed):
    def test_the_tree_is_walked_once_per_upload_not_per_file(self):
        real = settings.user_quota_remaining
        with mock.patch.object(type(settings), "user_quota_remaining",
                               autospec=True, side_effect=lambda _self, uid: real(uid)) as walk:
            token = self.client.post("/runs/upload").json()["token"]
            for i in range(4):
                self.assertEqual(self.send(token, f"fastq_pass/barcode01/r{i}.fastq",
                                           _reads(2000)).status_code, 200)
        # once for the session's start check, once for its recorded quota
        self.assertLessEqual(walk.call_count, 2)

    def test_two_uploads_at_once_cant_each_fill_the_quota(self):
        with mock.patch.object(config, "USER_QUOTA_BYTES", 10 * MIB):
            a = self.client.post("/runs/upload").json()["token"]
            b = self.client.post("/runs/upload").json()["token"]
            self.assertEqual(self.send(a, "fastq_pass/barcode01/a.fastq",
                                       _reads(6 * MIB)).status_code, 200)
            r = self.send(b, "fastq_pass/barcode01/b.fastq", _reads(6 * MIB))
            self.assertEqual(r.status_code, 413, r.text)
            # what fits still goes, in either session
            self.assertEqual(self.send(b, "fastq_pass/barcode01/c.fastq",
                                       _reads(3 * MIB)).status_code, 200)
            r = self.send(a, "fastq_pass/barcode01/d.fastq", _reads(3 * MIB))
            self.assertEqual(r.status_code, 413, r.text)

    def test_an_upload_started_before_this_release_is_walked_as_before(self):
        with mock.patch.object(config, "USER_QUOTA_BYTES", 10 * MIB):
            token = self.client.post("/runs/upload").json()["token"]
            base = settings.user_uploads_dir(self.owner.id) / f"session-{token}"
            (base / webapp._QUOTA_FILE).unlink()
            self.assertEqual(self.send(token, "fastq_pass/barcode01/a.fastq",
                                       _reads(6 * MIB)).status_code, 200)
            self.assertEqual(self.send(token, "fastq_pass/barcode01/b.fastq",
                                       _reads(6 * MIB)).status_code, 413)


class DesignParseTest(_Signed):
    def test_only_the_new_file_is_parsed(self):
        token = self.client.post("/runs/upload").json()["token"]
        real = references_mod.read_texts
        with mock.patch.object(references_mod, "read_texts", side_effect=real) as rt:
            for name, text in (("a.fasta", b">pA\nACGT\n"), ("b.fasta", b">pB\nTTGA\n>pC\nGG\n")):
                r = self.client.post(f"/runs/upload/{token}/references",
                                     files={"file": (name, text, "text/plain")})
                self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual([len(c.args[0]) for c in rt.call_args_list], [1, 1])
        self.assertEqual(r.json()["designs"], 3)


class ConsolePollTest(_Signed):
    def setUp(self):
        super().setUp()
        self.mine, self.mine_s = self.make_run(2, job_status=models.JOB_DONE)
        self.other, _ = self.make_run(3, job_status=models.JOB_RUNNING)
        self.draft, _ = self.make_run(1)
        now = dt.datetime.now(dt.timezone.utc)
        for r in (self.mine, self.other, self.draft):
            r.owner_id = self.owner.id
        self.mine.submitted = self.other.submitted = True
        for s in self.mine_s:
            s.job.started_at, s.job.finished_at = now - dt.timedelta(seconds=100), now
        for s in self.other.samples:
            s.job.started_at = now - dt.timedelta(seconds=30)
        self.db.commit()

    def test_rows_only_for_the_runs_asked_for_and_the_summary_for_all(self):
        d = self.client.get(f"/api/jobs?runs={self.mine.id}").json()
        self.assertEqual({r["run_id"] for r in d["rows"]}, {self.mine.id})
        # the summary counts every submitted run's samples, not the draft's
        self.assertEqual((d["summary"]["total"], d["summary"]["running"], d["summary"]["done"]),
                         (5, 3, 2))
        self.assertEqual(self.client.get("/api/jobs?runs=none").json()["rows"], [])

    def test_a_running_row_still_gets_its_eta(self):
        d = self.client.get(f"/api/jobs?runs={self.other.id}").json()
        self.assertTrue(all(69 <= r["eta"] <= 70.5 for r in d["rows"]), d["rows"])

    def test_another_users_run_gives_nothing(self):
        stranger = models.User(email="stranger2@t.test", password_hash="x")
        self.db.add(stranger)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: stranger
        d = self.client.get(f"/api/jobs?runs={self.mine.id}").json()
        self.assertEqual((d["rows"], d["summary"]["total"]), ([], 0))

    def test_no_runs_parameter_sends_every_run_as_before(self):
        d = self.client.get("/api/jobs").json()
        self.assertEqual(len(d["rows"]), 6)

    def test_the_page_polls_its_runs_slowly_when_idle_and_not_when_hidden(self):
        js = (PKG / "static" / "console.js").read_text(encoding="utf-8")
        self.assertIn("fetch('/api/jobs?runs=' + pollRuns()", js)
        self.assertIn("schedulePoll(busy ? 1500 : 15000);", js)
        self.assertIn("pollTimer = document.hidden ? null : setTimeout(poll, ms);", js)
        self.assertIn("document.addEventListener('visibilitychange'", js)


if __name__ == "__main__":
    import unittest
    unittest.main()

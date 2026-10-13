"""Job error text shown to anyone but an administrator names no server path.

A failed job stores ``"<ExceptionType>: <message>"``, and the message often names a path:
``Malformed FASTQ header in /var/lib/plasvalidate/user/1/uploads/session-<token>/...``, a
tool's stderr, ``No space left on device: '/var/...'``. That text went to anyone holding a
share link: the report's error banner (baked into the partial report too), report-data, the
design-comparison stepper and its report-data, and a full disk while starting a no-login
comparison showed the OSError as is. It revealed the data layout, internal user ids and
upload tokens (review C-7, B-L8).

Every such page and JSON now shows the error with each absolute path as ``<path>``; the
console keeps the whole text for a superuser, and the job row and the log keep it always.

Run (web env, repo root):  python -m unittest tests_web.test_public_errors -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import shutil
import unittest
from collections import namedtuple

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, jobs, models
from plasvalidate import references as references_mod
from plasvalidate.config import ANON_OWNER_EMAIL, settings

SECRET = "/var/lib/plasvalidate/user/7/uploads/session-Zq3tok/fastq_pass/barcode01/x.fastq"
FASTQ_ERROR = f"FastqFormatError: Malformed FASTQ header in {SECRET}: '@bad header'"
SHOWN = "FastqFormatError: Malformed FASTQ header in <path>: '@bad header'"


class PublicErrorTest(unittest.TestCase):
    def test_absolute_paths_become_a_placeholder(self):
        cases = {
            FASTQ_ERROR: SHOWN,
            "OSError: [Errno 28] No space left on device: "
            "'/var/lib/plasvalidate/user/1/references/17/.client_key'":
                "OSError: [Errno 28] No space left on device: '<path>'",
            "RuntimeError: 'flye' failed (exit 1): ERROR: /dev/shm/pv/run3/flye/x.fa not found.":
                "RuntimeError: 'flye' failed (exit 1): ERROR: <path> not found.",
            "CalledProcessError: Command '['flye', '--out-dir', '/dev/shm/x']' returned 1":
                "CalledProcessError: Command '['flye', '--out-dir', '<path>']' returned 1",
            'File "/opt/conda/lib/python3.10/site.py", line 3 (/tmp) --out=/var/x':
                'File "<path>", line 3 (<path>) --out=<path>',
            "file:///etc/passwd": "file:<path>",
        }
        for raw, want in cases.items():
            with self.subTest(raw=raw):
                self.assertEqual(jobs.public_error(raw), want)

    def test_ordinary_text_is_left_alone(self):
        for text in ("1/2 of the reads and/or N/A at 5 reads/s on 2026/10/13",
                     "see https://github.com/SACGF/plasvalidate/issues and redis://127.0.0.1:6379/0",
                     "a / b, ./relative/path, ~/x, -/+",
                     "stalled - no pipeline activity for 41 min (auto-reaped)",
                     "force-killed by operator"):
            with self.subTest(text=text):
                self.assertEqual(jobs.public_error(text), text)

    def test_nothing_stays_nothing(self):
        self.assertIsNone(jobs.public_error(None))
        self.assertEqual(jobs.public_error(""), "")


class _Errored(PortalTest):
    def setUp(self):
        super().setUp()
        self._orig_share_max = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(setattr, auth, "SHARE_MAX_LOOKUPS", self._orig_share_max)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.run_, [self.sample] = self.make_run(1, job_status=models.JOB_ERROR)
        self.run_.submitted = True
        self.sample.job.error = FASTQ_ERROR
        self.db.commit()
        self.owner = self.run_.owner

    def _as(self, user):
        webapp.app.dependency_overrides[auth.current_user] = lambda: user
        self.addCleanup(webapp.app.dependency_overrides.clear)


class ReportErrorTest(_Errored):
    def test_share_report_data_hides_the_path(self):
        d = self.client.get(f"/r/{self.sample.public_id}/report-data").json()
        self.assertEqual(d["error"], SHOWN)

    def test_owner_report_data_hides_it_too(self):
        self._as(self.owner)
        d = self.client.get(f"/api/samples/{self.sample.id}/report-data").json()
        self.assertEqual(d["error"], SHOWN)

    def test_the_partial_report_is_baked_without_it(self):
        deliv = jobs._flush_partial_report(self.sample, self.sample.job.error)
        html = (deliv / "report.html").read_text(encoding="utf-8")
        self.assertNotIn("/var/lib/plasvalidate", html)
        self.assertNotIn("Zq3tok", html)
        self.assertIn("Malformed FASTQ header in \\u003cpath\\u003e", html)
        self.assertEqual(self.reload(self.sample.job).error, FASTQ_ERROR)    # stored whole

    def test_the_shared_partial_report_page_shows_no_path(self):
        self.sample.job.deliverables_path = str(
            jobs._flush_partial_report(self.sample, self.sample.job.error))
        self.db.commit()
        page = self.client.get(f"/r/{self.sample.public_id}")
        self.assertEqual(page.status_code, 200)
        self.assertNotIn("Zq3tok", page.text)


class ConsoleErrorTest(_Errored):
    def test_the_owner_sees_it_without_paths(self):
        self._as(self.owner)
        (row,) = self.client.get("/api/jobs").json()["rows"]
        self.assertEqual(row["error"], SHOWN)
        page = self.client.get("/dashboard").text
        self.assertIn('data-err="FastqFormatError: Malformed FASTQ header in &lt;path&gt;', page)
        self.assertNotIn("Zq3tok", page)
        self.assertNotIn("Zq3tok", self.client.get(f"/runs/{self.run_.id}").text)

    def test_a_superuser_sees_the_whole_text(self):
        admin = models.User(email="admin@t.test", password_hash="x", is_superuser=True)
        self.db.add(admin)
        self.db.commit()
        self._as(admin)
        (row,) = self.client.get("/api/jobs").json()["rows"]
        self.assertEqual(row["error"], FASTQ_ERROR)
        self.assertIn(SECRET, self.client.get("/dashboard").text)


class ComparisonErrorTest(_Errored):
    def setUp(self):
        super().setUp()
        anon = self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).one()
        self.run_.owner_id = anon.id
        self.sample.job.status = models.JOB_DONE
        self.v = models.RefValidation(sample_id=self.sample.id, status=models.JOB_ERROR,
                                      error=FASTQ_ERROR.replace("FastqFormatError", "OSError"))
        self.db.add(self.v)
        self.db.commit()
        self.anon = anon

    def test_the_shared_stepper_and_its_data_hide_the_path(self):
        base = f"/r/{self.sample.public_id}/reference-validation/{self.v.id}"
        page = self.client.get(base)
        self.assertEqual(page.status_code, 200)
        self.assertIn("Validation failed: OSError: Malformed FASTQ header in &lt;path&gt;",
                      page.text)
        self.assertNotIn("Zq3tok", page.text)
        self.assertEqual(self.client.get(base + "/report-data").json()["error"],
                         SHOWN.replace("FastqFormatError", "OSError"))

    def test_the_owners_pages_hide_it_too(self):
        self._as(self.anon)
        base = f"/samples/{self.sample.id}/reference-validation"
        for url in (base, f"{base}/{self.v.id}/report", f"{base}/{self.v.id}/report-data"):
            with self.subTest(url=url):
                r = self.client.get(url)
                self.assertEqual(r.status_code, 200)
                self.assertNotIn("Zq3tok", r.text)
                self.assertIn("&lt;path&gt;" if "data" not in url else "<path>", r.text)


class ComparisonStartFailsTest(_Errored):
    """A full disk (or any OSError) while starting a no-login comparison shows a fixed
    message; the path in the OSError goes to the log only."""

    def setUp(self):
        super().setUp()
        anon = self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).one()
        self.run_.owner_id = anon.id
        self.sample.job.status = models.JOB_DONE
        deliv = settings.user_deliverables_dir(anon.id) / f"run{self.run_.id}" / self.sample.barcode
        deliv.mkdir(parents=True, exist_ok=True)
        (deliv / f"{self.sample.alias}.final.fasta").write_text(">s\n" + "ACGT" * 100 + "\n")
        self.sample.job.deliverables_path = str(deliv)
        self.db.commit()
        du = namedtuple("usage", "total used free")(100 * 1024**3, 10 * 1024**3, 90 * 1024**3)
        self._patch(shutil, "disk_usage", lambda _p: du)

        def full(*_a, **_k):
            raise OSError(28, "No space left on device",
                          "/var/lib/plasvalidate/user/1/references/17/.client_key")
        self._patch(references_mod, "start_set_validation", full)

    def test_a_fixed_message(self):
        with self.assertLogs("plasvalidate", level="ERROR") as logs:
            r = self.client.post(f"/demo/compare/{self.sample.public_id}", files={
                "full_fasta": ("d.fasta", b">d\n" + b"ACGT" * 100 + b"\n", "text/plain")})
        self.assertEqual(r.status_code, 503)
        self.assertIn("because of a problem on the server", r.text)
        self.assertNotIn("/var/lib", r.text)
        self.assertNotIn("No space left", r.text)
        (record,) = logs.records                       # the whole error, in the log only
        self.assertIn("/var/lib/plasvalidate/user/1/references/17/.client_key",
                      str(record.exc_info[1]))
        self.assertEqual(self.db.query(models.RefValidation).count(), 0)


if __name__ == "__main__":
    unittest.main()

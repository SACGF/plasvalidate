"""Limits that hold for an upload session as a whole, and crafted uploads that were 500s.

- The gzip expansion bound was per file, with a 64 MB floor for each: any number of 60 KB
  .gz files could each unpack 64 MB, about 1000-fold in all, into the worker's scratch. The
  session's files may now unpack to 20 times the bytes received plus 64 MB once
  (_tally_session), and the per-file floor is 4 MB.
- Nothing capped the files in a session (the disk ceiling counts bytes, not inodes):
  MAX_UPLOAD_FILES signed in, MAX_ANON_UPLOAD_FILES without an account.
- A NUL in a file name, an over-long barcode folder and a sample sheet cell the csv module
  refuses each gave a 500; they are 400s that say what is wrong.

Run:  python -m unittest tests_web.test_upload_session_limits -v
"""

from __future__ import annotations

import gzip
import os
import random
import shutil
from collections import namedtuple

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, jobs, models
from plasvalidate.config import settings


def _bomb(n: int, name: str = "r") -> tuple[bytes, bytes]:
    """(FASTQ, its gzip) of one read of *n* identical bases: it gzips about 1000-fold."""
    raw = b"@" + name.encode() + b"\n" + b"A" * n + b"\n+\n" + b"I" * n + b"\n"
    return raw, gzip.compress(raw)


def _reads(seed: int, n: int = 300) -> bytes:
    """FASTQ of random reads with varied qualities: it gzips about 3-fold, as real reads do."""
    rnd = random.Random(seed)
    out = []
    for i in range(n):
        k = rnd.randrange(500, 3000)
        seq = "".join(rnd.choice("ACGT") for _ in range(k))
        qual = "".join(chr(33 + rnd.randrange(5, 40)) for _ in range(k))
        out.append(f"@{seed}-{i}\n{seq}\n+\n{qual}\n")
    return "".join(out).encode()


class _Uploads(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self._patch(shutil, "disk_usage", lambda _p: du)
        self._patch(jobs, "peek_sample_run", lambda ip: None)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.addCleanup(webapp.app.dependency_overrides.clear)

    def _no_login(self):
        token = self.client.post("/demo/upload").json()["token"]
        su = webapp._sample_user(self.db)
        return f"/demo/upload/{token}/file", settings.user_uploads_dir(su.id) / f"session-{token}"

    def _signed_in(self):
        user = models.User(email="limits@t.test", password_hash="x")
        self.db.add(user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: user
        token = self.client.post("/runs/upload").json()["token"]
        return (f"/runs/upload/{token}", user,
                settings.user_uploads_dir(user.id) / f"session-{token}")

    def _send(self, url, body, relpath):
        name = relpath.rsplit("/", 1)[-1]
        return self.client.post(url, data={"relpath": relpath},
                                files={"file": (name, body, "application/octet-stream")})

    @staticmethod
    def _tally(base):
        p = base / webapp._TALLY_FILE
        return [int(x) for x in p.read_text().split()] if p.exists() else [0, 0, 0]

    @staticmethod
    def _files(base):
        return sorted(str(p.relative_to(base / "fastq_pass"))
                      for p in (base / "fastq_pass").rglob("*") if p.is_file())


class SessionExpansionTest(_Uploads):
    def _small_floors(self):
        self._patch(webapp, "_GZ_EXPANSION_FLOOR", 1024 * 1024)     # per file
        self._patch(webapp, "_GZ_SESSION_FLOOR", 1024 * 1024)       # per session
        self._patch(webapp, "_DECODED_STEP", 64 * 1024)

    def test_small_bombs_that_each_pass_are_refused_together(self):
        self._small_floors()
        url, base = self._no_login()
        raw1, gz1 = _bomb(350_000, "a")
        raw2, gz2 = _bomb(350_000, "b")
        self.assertEqual(self._send(url, gz1, "barcode01/a.fastq.gz").status_code, 200)
        r = self._send(url, gz2, "barcode02/b.fastq.gz")
        self.assertEqual(r.status_code, 400, r.text)
        self.assertIn("b.fastq.gz: together, this upload's files unpack to more than 20 times",
                      r.json()["detail"])
        # the refused file is gone, and gave back what it had counted
        self.assertEqual(self._files(base), ["barcode01/a.fastq.gz"])
        self.assertEqual(self._tally(base), [len(raw1), len(gz1), 1])
        self.assertEqual(int((base / ".uploaded_bytes").read_text()), len(gz1))
        # each would have passed on its own, as every one did when the bound was per file
        url2, _ = self._no_login()
        self.assertEqual(self._send(url2, gz2, "barcode02/b.fastq.gz").status_code, 200)

    def test_the_signed_in_route_is_bounded_too(self):
        self._small_floors()
        url, _user, base = self._signed_in()
        _raw, gz1 = _bomb(350_000, "a")
        _raw, gz2 = _bomb(350_000, "b")
        self.assertEqual(self._send(url + "/file", gz1, "barcode01/a.fastq.gz").status_code, 200)
        r = self._send(url + "/file", gz2, "barcode01/b.fastq.gz")
        self.assertEqual(r.status_code, 400, r.text)
        self.assertIn("unpack to more than 20 times", r.json()["detail"])
        self.assertEqual(self._files(base), ["barcode01/a.fastq.gz"])

    def test_real_reads_never_reach_the_bound_even_with_no_floor(self):
        self._patch(webapp, "_GZ_EXPANSION_FLOOR", 0)
        self._patch(webapp, "_GZ_SESSION_FLOOR", 0)
        self._patch(webapp, "_DECODED_STEP", 16 * 1024)
        url, base = self._no_login()
        sizes = [0, 0]
        for i in range(6):
            raw = _reads(i)
            gz = gzip.compress(raw)
            sizes[0] += len(raw)
            sizes[1] += len(gz)
            r = self._send(url, gz, f"barcode0{i % 3 + 1}/part{i}.fastq.gz")
            self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(self._send(url, _reads(9), "barcode01/plain.fastq").status_code, 200)
        self.assertEqual(self._tally(base), [sizes[0] + len(_reads(9)),
                                             sizes[1] + len(_reads(9)), 7])

    def test_the_per_file_floor_is_a_few_mb(self):
        url, base = self._no_login()
        _raw, gz = _bomb(3 * 1024 * 1024)          # 6 MiB from a few kB: passed under a 64 MB floor
        r = self._send(url, gz, "barcode01/bomb.fastq.gz")
        self.assertEqual(r.status_code, 400, r.text)
        self.assertIn("expands more than 20-fold", r.json()["detail"])
        self.assertEqual(self._files(base), [])
        self.assertEqual(self._tally(base)[2], 0)

    def test_the_bound_counts_bytes_received_not_bytes_reserved(self):
        """A request without a Content-Length reserves the whole remaining budget; that
        reservation must not lend the session 20 times its size to unpack."""
        self._patch(webapp, "_GZ_SESSION_FLOOR", 1024 * 1024)
        _url, base = self._no_login()
        granted = webapp._reserve_session_bytes(base, 4 * 1024**3, 5 * 1024**3)
        self.assertEqual(granted, 4 * 1024**3)
        with self.assertRaises(webapp._UploadRejected) as ctx:
            webapp._tally_session(base, decoded=2 * 1024 * 1024, received=1000)
        self.assertEqual(ctx.exception.status_code, 400)
        self.assertEqual(self._tally(base), [0, 0, 0])
        webapp._tally_session(base, decoded=1024 * 1024, received=1000)   # within the floor
        self.assertEqual(self._tally(base), [1024 * 1024, 1000, 0])


class FileCountTest(_Uploads):
    def test_a_no_login_upload_holds_at_most_its_file_cap(self):
        self._patch(webapp, "MAX_ANON_UPLOAD_FILES", 3)
        url, base = self._no_login()
        body = gzip.compress(_reads(1, 20))
        # a file refused for its content doesn't count
        self.assertEqual(self._send(url, b"not gzip", "barcode01/bad.fastq.gz").status_code, 400)
        for i in range(3):
            r = self._send(url, body, f"barcode0{i + 1}/r{i}.fastq.gz")
            self.assertEqual(r.status_code, 200, r.text)
        r = self._send(url, body, "barcode04/r3.fastq.gz")
        self.assertEqual(r.status_code, 413, r.text)
        self.assertIn("this upload already holds 3 files", r.json()["detail"])
        self.assertEqual(len(self._files(base)), 3)
        # sending a file it already holds again (a retry) replaces it, so it still fits
        self.assertEqual(self._send(url, body, "barcode01/r0.fastq.gz").status_code, 200)
        self.assertEqual(self._tally(base)[2], 3)

    def test_a_signed_in_upload_holds_at_most_its_file_cap(self):
        self._patch(webapp, "MAX_UPLOAD_FILES", 2)
        url, _user, base = self._signed_in()
        body = _reads(2, 20)
        for i in range(2):
            self.assertEqual(self._send(url + "/file", body, f"barcode01/r{i}.fastq").status_code, 200)
        r = self._send(url + "/file", body, "barcode01/r2.fastq")
        self.assertEqual(r.status_code, 413, r.text)
        self.assertIn("already holds 2 files", r.json()["detail"])
        self.assertEqual(len(self._files(base)), 2)

    def test_the_defaults(self):
        if "PLASVALIDATE_MAX_UPLOAD_FILES" not in os.environ:
            self.assertEqual(webapp.MAX_UPLOAD_FILES, 20_000)
        if not {"PLASVALIDATE_MAX_ANON_UPLOAD_FILES", "PLASVALIDATE_MAX_ANON_BARCODES"} & set(os.environ):
            self.assertEqual(webapp.MAX_ANON_UPLOAD_FILES, 9_600)


class CraftedNamesTest(_Uploads):
    def _raw_multipart(self, url, relpath: bytes, filename: bytes, body: bytes):
        boundary = b"pvboundary1234"
        payload = (b"--" + boundary + b"\r\nContent-Disposition: form-data; name=\"relpath\"\r\n\r\n"
                   + relpath + b"\r\n--" + boundary
                   + b"\r\nContent-Disposition: form-data; name=\"file\"; filename=\"" + filename
                   + b"\"\r\nContent-Type: application/octet-stream\r\n\r\n" + body
                   + b"\r\n--" + boundary + b"--\r\n")
        return self.client.post(url, content=payload, headers={
            "content-type": "multipart/form-data; boundary=" + boundary.decode()})

    def test_a_nul_in_a_file_or_folder_name_is_a_400(self):
        url, base = self._no_login()
        body = _reads(3, 5)
        for relpath, filename in ((b"barcode01/a\x00b.fastq", b"a\x00b.fastq"),
                                  (b"barcode01\x00/a.fastq", b"a.fastq")):
            with self.subTest(relpath=relpath):
                r = self._raw_multipart(url, relpath, filename, body)
                self.assertEqual(r.status_code, 400, r.text)
                self.assertIn("NUL character", r.json()["detail"])
        self.assertEqual(self._files(base), [])
        self.assertEqual(self._send(url, body, "barcode01/a.fastq").status_code, 200)

    def test_an_over_long_barcode_folder_is_a_400(self):
        url, base = self._no_login()
        body = _reads(4, 5)
        r = self._send(url, body, "barcode" + "1" * 300 + "/a.fastq")
        self.assertEqual(r.status_code, 400, r.text)
        self.assertIn("a barcode folder name can be at most 50 characters", r.json()["detail"])
        self.assertEqual(self._files(base), [])
        longest = "barcode" + "0" * 42 + "7"                       # 50 characters
        self.assertEqual(self._send(url, body, f"{longest}/a.fastq").status_code, 200)


class SheetCsvErrorTest(_Uploads):
    def _finalize_with_sheet(self, sheet: bytes):
        url, _user, base = self._signed_in()
        self.assertEqual(self._send(url + "/file", _reads(5, 5), "barcode01/a.fastq").status_code, 200)
        (base / "sample_sheet.csv").write_bytes(sheet)
        return self.client.post(url + "/finalize", data={"name": "x"})

    def test_an_oversized_cell_is_a_400(self):
        r = self._finalize_with_sheet(b"barcode,alias,approx_size\nbarcode01," + b"x" * 200_000 + b",\n")
        self.assertEqual(r.status_code, 400, r.text)
        self.assertIn("couldn't be read as a CSV file", r.json()["error"])
        self.assertEqual(self.db.query(models.Run).count(), 0)

    def test_a_nul_byte_is_a_400(self):
        r = self._finalize_with_sheet(b"barcode,alias,approx_size\nbarcode01,a\x00b,3000\n")
        self.assertEqual(r.status_code, 400, r.text)
        self.assertIn("couldn't be read as a CSV file", r.json()["error"])


if __name__ == "__main__":
    import unittest
    unittest.main()

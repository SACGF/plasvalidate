"""A gzip upload is checked all the way through as it arrives.

_first_decoded_byte swallowed zlib errors, so a corrupt .gz skipped the FASTQ check and was
accepted; a truncated one (a copy cut off part-way) was accepted and only failed when the run
started, taking the whole barcode with it. Nothing bounded how far a .gz could expand, and
the worker unpacks uploads into RAM-backed scratch."""

from __future__ import annotations

import gzip
import shutil
from collections import namedtuple

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, jobs
from plasvalidate.config import settings

_READS = b"".join(b"@r%d\nACGTTGCAACGT\n+\nIIIIIIIIIIII\n" % i for i in range(200))


class UploadGzipTest(PortalTest):
    def setUp(self):
        super().setUp()
        # a fresh data tree per test: earlier tests' open no-login sessions would count
        # against this client's open-session cap (the DB is fresh too, ids restart)
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        du = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)
        self._patch(shutil, "disk_usage", lambda _p: du)
        self._patch(jobs, "peek_sample_run", lambda ip: None)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.token = self.client.post("/demo/upload").json()["token"]
        su = webapp._sample_user(self.db)
        self.base = settings.user_uploads_dir(su.id) / f"session-{self.token}"

    def _send(self, body, name="reads.fastq.gz"):
        return self.client.post(f"/demo/upload/{self.token}/file",
                                data={"relpath": f"barcode01/{name}"},
                                files={"file": (name, body, "application/octet-stream")})

    def _stored(self):
        d = self.base / "fastq_pass" / "barcode01"
        return sorted(p.name for p in d.iterdir()) if d.is_dir() else []

    def assertRefused(self, r, words):
        self.assertEqual(r.status_code, 400, r.text)
        self.assertIn(words, r.json()["detail"])
        self.assertEqual(self._stored(), [])
        counter = self.base / ".uploaded_bytes"
        self.assertIn(counter.read_text().strip() if counter.exists() else "", ("", "0"))

    def test_a_valid_gzip_fastq_is_kept_byte_for_byte(self):
        gz = gzip.compress(_READS)
        r = self._send(gz)
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual((self.base / "fastq_pass" / "barcode01" / "reads.fastq.gz").read_bytes(), gz)

    def test_a_corrupt_gzip_is_refused(self):
        self.assertRefused(self._send(b"\x1f\x8b\x08\x00" + b"\x00garbage-not-deflate" * 50),
                           "not a valid gzip file")

    def test_something_that_is_not_gzip_at_all_is_refused(self):
        self.assertRefused(self._send(_READS), "not a valid gzip file")

    def test_a_truncated_gzip_is_refused(self):
        gz = gzip.compress(_READS * 20)
        self.assertRefused(self._send(gz[: len(gz) - 40]), "truncated")

    def test_a_gzip_that_is_not_a_fastq_is_refused(self):
        self.assertRefused(self._send(gzip.compress(b">not a fastq\nACGT\n")), "not a valid FASTQ")

    def test_a_gzip_bomb_is_refused(self):
        self._patch(webapp, "_GZ_EXPANSION_FLOOR", 1024 * 1024)
        bomb = gzip.compress(b"@r\n" + b"A" * (4 * 1024 * 1024) + b"\n+\n" + b"I" * (4 * 1024 * 1024) + b"\n")
        self.assertRefused(self._send(bomb), "expands more than")

    def test_a_small_repetitive_fastq_is_not_mistaken_for_a_bomb(self):
        body = gzip.compress(b"@r\n" + b"A" * 100_000 + b"\n+\n" + b"I" * 100_000 + b"\n")
        self.assertEqual(self._send(body).status_code, 200)

    def test_multi_member_gzip_is_accepted(self):
        gz = gzip.compress(_READS) + gzip.compress(_READS)       # bgzip and `cat a.gz b.gz`
        r = self._send(gz)
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(self._stored(), ["reads.fastq.gz"])

    # -- many small members (BGZF: bgzip, samtools fastq) ---------------------------------
    # Each chunk decoded only one member and carried the rest over, so most of a BGZF file
    # was never decoded: a truncated tail was accepted, a bomb after small members got past
    # the expansion cap, and the carried backlog made big uploads quadratic.
    @staticmethod
    def _bgzf(data: bytes, block: int = 60_000) -> bytes:
        return b"".join(gzip.compress(data[i:i + block]) for i in range(0, len(data), block))

    def test_every_member_of_a_bgzf_file_is_decoded(self):
        data = _READS * 400
        chk = webapp._GzipCheck()
        gz = self._bgzf(data)
        for i in range(0, len(gz), 1 << 20):
            chk.feed(gz[i:i + (1 << 20)])
        chk.finish()
        self.assertEqual(chk._out, len(data))

    def test_a_truncated_bgzf_tail_is_refused(self):
        gz = self._bgzf(_READS * 400)
        self.assertRefused(self._send(gz[: len(gz) - 40]), "truncated")

    def test_a_bomb_after_small_members_is_refused(self):
        self._patch(webapp, "_GZ_EXPANSION_FLOOR", 1024 * 1024)
        bomb = gzip.compress(b"A" * (8 * 1024 * 1024))
        body = self._bgzf(_READS * 50) + bomb
        self.assertRefused(self._send(body), "expands more than")

    def test_flat_quality_reads_are_told_to_upload_uncompressed(self):
        # FASTQ with one quality character throughout (made from a FASTA or a BAM without
        # qualities) of a 2.7 kb plasmid gzips about 45-fold at -9. The 20-fold limit stays
        # (it keeps a 5 GB upload from unpacking past 100 GB), and the refusal says the way
        # through: the same file uncompressed
        import random
        rnd = random.Random(11)
        plasmid = "".join(rnd.choice("ACGT") for _ in range(2700))
        recs = []
        for i in range(1500):
            k = rnd.randrange(2700)
            s = list(plasmid[k:] + plasmid[:k])
            for _ in range(8):
                s[rnd.randrange(len(s))] = rnd.choice("ACGT")
            s = "".join(s)
            recs.append(f"@{rnd.getrandbits(64):016x}\n{s}\n+\n{'I' * len(s)}\n")
        raw = "".join(recs).encode()
        gz = gzip.compress(raw, 9)
        self.assertGreater(len(raw) / len(gz), 25)
        self._patch(webapp, "_GZ_EXPANSION_FLOOR", 1024 * 1024)
        self.assertRefused(self._send(gz), "upload it uncompressed")

    def test_zero_padding_after_the_last_member_is_accepted(self):
        self.assertEqual(self._send(gzip.compress(_READS) + b"\x00" * 512).status_code, 200)

    def test_an_empty_file_is_skipped_not_stored(self):
        r = self._send(b"", name="empty.fastq")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.json(), {"skipped": True})
        self.assertEqual(self._stored(), [])

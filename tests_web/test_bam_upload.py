"""Uploading unaligned BAM (C5): bam_pass, or Dorado's default output, as it is.

The upload page and the server kept only FASTQ, so a bam_pass folder was "no FASTQ files were
found". A .bam is now stored as sent (it is BGZF, a gzip, unpacked as it arrives to check it is
a BAM and bound what it unpacks to), bam_pass/barcodeNN is placed like fastq_pass, bam_fail is
skipped like fastq_fail, and a BAM aligned with hard clipping is refused when the upload
is finished (an aligned one is read through its primary records from 1.3.1).

Run (web env, repo root):  python -m unittest tests_web.test_bam_upload -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import gzip
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, models
from plasvalidate.config import settings

from tests_web.harness import PortalTest

PKG = Path(webapp.__file__).parent
FASTQ = "".join(f"@r{i}\tRG:Z:x_dna_r10.4.1_e8.2_400bps_sup@v5.0.0\nACGTTGCAACGT\n+\nIIIIIIIIIIII\n"
                for i in range(50))


def _bam(aligned: bool = False, cigar: str = "4S4M") -> bytes:
    tmp = Path(tempfile.mkdtemp())
    try:
        if aligned:
            seq = "ACGT" if "H" in cigar else "ACGTACGT"
            (tmp / "a.sam").write_text("@SQ\tSN:pA\tLN:100\n"
                                       f"r1\t0\tpA\t1\t60\t{cigar}\t*\t0\t0\t{seq}\t"
                                       f"{'I' * len(seq)}\n")
            cmd = ["samtools", "view", "-b", "-o", str(tmp / "a.bam"), str(tmp / "a.sam")]
        else:
            (tmp / "a.fastq").write_text(FASTQ)
            cmd = ["samtools", "import", "-T", "*", "-0", str(tmp / "a.fastq"),
                   "-o", str(tmp / "a.bam")]
        subprocess.run(cmd, check=True, capture_output=True)
        return (tmp / "a.bam").read_bytes()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


@unittest.skipUnless(shutil.which("samtools"), "samtools is not installed")
class BamUploadTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.owner = models.User(email="bam@t.test", password_hash="x")
        self.db.add(self.owner)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.token = self.client.post("/runs/upload").json()["token"]
        self.base = settings.user_uploads_dir(self.owner.id) / f"session-{self.token}"

    def send(self, relpath, data):
        return self.client.post(f"/runs/upload/{self.token}/file", data={"relpath": relpath},
                                files={"file": (relpath.rsplit("/", 1)[-1], data,
                                                "application/octet-stream")})

    def test_a_bam_pass_folder_becomes_a_run(self):
        data = _bam()
        self.assertEqual(self.send("bam_pass/barcode02/PAQ_pass_barcode02_0.bam", data)
                         .status_code, 200)
        self.assertEqual(self.send("bam_fail/barcode02/PAQ_fail_barcode02_0.bam", data)
                         .status_code, 200)                             # skipped
        kept = self.base / "fastq_pass" / "barcode02" / "PAQ_pass_barcode02_0.bam"
        self.assertEqual(kept.read_bytes(), data)                      # as sent
        self.assertEqual(sorted(p.name for p in (self.base / "fastq_pass").rglob("*.bam")),
                         [kept.name])
        r = self.client.post(f"/runs/upload/{self.token}/finalize", data={"name": "bam run"})
        self.assertTrue(r.json()["ok"], r.text)
        run = self.db.get(models.Run, r.json()["run_id"])
        self.assertEqual([s.barcode for s in run.samples], ["barcode02"])

    def test_a_gzip_that_isnt_a_bam_is_refused(self):
        r = self.send("barcode01/x.bam", gzip.compress(FASTQ.encode()))
        self.assertEqual(r.status_code, 400)
        self.assertIn("not a valid BAM file", r.text)

    def test_an_aligned_bam_with_soft_clips_is_accepted(self):
        # 1.3.1 (I3a): read through its primary records
        self.assertEqual(self.send("barcode01/aln.bam", _bam(aligned=True)).status_code, 200)
        r = self.client.post(f"/runs/upload/{self.token}/finalize", data={"name": "x"})
        self.assertTrue(r.json()["ok"], r.text)

    def test_a_hard_clipped_bam_is_refused_at_the_end(self):
        self.assertEqual(self.send("barcode01/aln.bam", _bam(aligned=True, cigar="4H4M")
                                   ).status_code, 200)
        r = self.client.post(f"/runs/upload/{self.token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("aln.bam is aligned with hard clipping: 1 of its reads have lost their "
                      "clipped bases", r.json()["error"])
        self.assertFalse(self.base.exists())

    def test_the_page_sends_bam(self):
        js = (PKG / "static" / "dropfiles.js").read_text()
        self.assertIn("(fastq|fq)(\\.gz)?|bam)$/i", js)
        self.assertIn("(fastq|bam)_fail", js)


if __name__ == "__main__":
    unittest.main()

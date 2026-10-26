"""Unaligned BAM input (validation_engine/bam.py, C5).

Dorado writes BAM unless told --emit-fastq, and re-basecalling to sup (the advice for HAC's
homopolymer lengths) is done with Dorado, but only FASTQ was read: a bam_pass folder was "no
FASTQ reads". Now a BAM chunk is turned into FASTQ as a barcode's chunks are joined, keeping
the read tags Dorado writes in its own FASTQ header (RG names the basecaller model Medaka picks
its model from), and an aligned BAM is refused.

Run:  python -m unittest tests.test_bam_input -v
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from validation_engine import bam
from validation_engine.fastq import is_bam, is_reads, iter_records
from validation_engine.steps import concat
from validation_engine.steps.polish import _basecaller_signature

RG = "RG:Z:2f1c_dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
READS = "".join(
    f"@read{i} qs:f:18.5\tdu:f:1.2\tch:i:{i}\tst:Z:2026-10-01T00:00:00Z\t{RG}\n"
    f"{seq}\n+\n{qual}\n"
    for i, (seq, qual) in enumerate([("ACGTACGTAAGGCT", "I" * 14), ("TTGCAACG", "5555IIII"),
                                     ("GATTACAGATTACA", "?" * 14)]))


@unittest.skipUnless(shutil.which("samtools"), "samtools is not installed")
class BamInputTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.fastq = self.tmp / "twin.fastq"
        self.fastq.write_text(READS)

    def make_bam(self, folder: Path, name="reads.bam") -> Path:
        folder.mkdir(parents=True, exist_ok=True)
        out = folder / name
        subprocess.run(["samtools", "import", "-T", "*", "-0", str(self.fastq), "-o", str(out)],
                       check=True, capture_output=True)
        return out

    def test_a_bam_reads_as_its_fastq_twin(self):
        bc = self.tmp / "bam_pass" / "barcode01"
        self.make_bam(bc)
        for compress in (False, True):
            out = self.tmp / ("barcode01.fastq.gz" if compress else "barcode01.fastq")
            res = concat.concat_barcode(bc, out, compress=compress)
            got = list(iter_records(res.output))
            want = list(iter_records(self.fastq))
            self.assertEqual([(r.seq, r.qual) for r in got], [(r.seq, r.qual) for r in want])
            self.assertEqual(_basecaller_signature(got), _basecaller_signature(want))
            self.assertIn(RG, got[0].header)
        self.assertTrue((bc / "reads.bam").is_file())          # the input is left as it was

    def test_bam_and_fastq_chunks_together(self):
        bc = self.tmp / "barcode02"
        self.make_bam(bc, "a.bam")
        shutil.copy(self.fastq, bc / "b.fastq")
        res = concat.concat_barcode(bc, self.tmp / "out.fastq.gz", compress=True)
        self.assertEqual(res.n_chunks, 2)
        self.assertEqual(len(list(iter_records(res.output))), 6)

    def test_an_aligned_bam_is_refused(self):
        sam = self.tmp / "aln.sam"
        sam.write_text("@SQ\tSN:pA\tLN:100\nr1\t0\tpA\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n")
        bc = self.tmp / "barcode03"
        bc.mkdir()
        subprocess.run(["samtools", "view", "-b", "-o", str(bc / "aln.bam"), str(sam)],
                       check=True, capture_output=True)
        with self.assertRaisesRegex(bam.BamInputError, "aligned to a reference"):
            concat.concat_barcode(bc, self.tmp / "out.fastq", compress=False)
        # in a multi-barcode run that barcode is skipped, not every barcode
        self.assertIsNone(concat._concat_or_skip(bc, self.tmp / "o2.fastq", False, None))

    def test_a_file_that_isnt_a_bam(self):
        bc = self.tmp / "barcode04"
        bc.mkdir()
        (bc / "x.bam").write_bytes(b"not a bam at all")
        with self.assertRaisesRegex(bam.BamInputError, "not a readable BAM"):
            concat.concat_barcode(bc, self.tmp / "out.fastq", compress=False)

    def test_a_bam_pass_folder_is_found(self):
        self.make_bam(self.tmp / "run" / "bam_pass" / "barcode05")
        self.assertEqual(concat.resolve_input_dir(self.tmp / "run"),
                         self.tmp / "run" / "bam_pass")


class NamesTest(unittest.TestCase):
    def test_which_files_are_reads(self):
        for name, reads, is_b in (("a.bam", True, True), ("A.BAM", True, True),
                                  ("._a.bam", False, False), ("a.fastq.gz", True, False),
                                  ("a.bam.bai", False, False), ("a.sam", False, False)):
            self.assertEqual((is_reads(Path(name)), is_bam(Path(name))), (reads, is_b), name)

    def test_without_samtools_it_says_so(self):
        from unittest import mock
        with mock.patch.object(bam.shutil, "which", return_value=None):
            with self.assertRaisesRegex(bam.BamInputError, "needs samtools"):
                bam.check_unaligned(Path("x.bam"))


if __name__ == "__main__":
    unittest.main()

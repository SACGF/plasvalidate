"""Unit tests for validation_engine.fastq (FASTQ helpers).

Entirely tool-free and needs no bio stack (numpy only): mean_error_prob / mean_quality /
is_fastq / barcode_name are pure functions exercised directly, while
iter_records / write_record / open_text / find_barcode_files are driven against
tiny real FASTQ files (plain and gzipped) written into a TemporaryDirectory and
read back. gzip falls back to the stdlib without python-isal, so open_text's ``.gz``
branch works either way.

Run:  python -m unittest tests.test_fastq -v
"""

from __future__ import annotations

import gzip
import math
import random
import tempfile
import unittest
from pathlib import Path

from validation_engine.fastq import (
    FastqRecord,
    barcode_name,
    find_barcode_files,
    is_fastq,
    iter_records,
    mean_error_prob,
    mean_quality,
    open_text,
    write_record,
)


class TestMeanErrorProbAndQuality(unittest.TestCase):
    def test_empty_quality_guards(self):
        # An empty quality string is treated as maximally uncertain: error prob 1,
        # which converts to a Phred score of 0.
        self.assertEqual(mean_error_prob(""), 1.0)
        self.assertEqual(mean_quality(""), 0.0)

    def test_uniform_phred_scores_round_trip(self):
        # 'I' is Phred 40 (ord 73 - 33), '!' is Phred 0 (ord 33 - 33).
        self.assertEqual(mean_quality("I" * 10), 40.0)
        self.assertEqual(mean_quality("!" * 5), 0.0)
        # '5' is ord 53 -> Phred 20 -> error prob 0.01.
        self.assertEqual(mean_error_prob("5"), 0.01)
        self.assertEqual(mean_quality("5"), 20.0)

    def test_mixed_quality_averages_error_probs_not_scores(self):
        # Averaging error probs (1e-4 and 1e-2) gives 0.00505; a naive average of
        # the Phred scores would give 30.0, so this proves the error-prob path.
        self.assertAlmostEqual(mean_error_prob("I5"), 0.00505)
        self.assertAlmostEqual(mean_quality("I5"), 22.9671, places=3)
        self.assertNotAlmostEqual(mean_quality("I5"), 30.0, places=1)


class TestExtensionHelpers(unittest.TestCase):
    def test_is_fastq_recognises_every_suffix(self):
        for name in ("r.fastq.gz", "r.fq.gz", "r.fastq", "r.fq"):
            self.assertTrue(is_fastq(Path(name)), name)

    def test_is_fastq_rejects_non_fastq(self):
        for name in ("r.txt", "r.bam"):
            self.assertFalse(is_fastq(Path(name)), name)

    def test_barcode_name_strips_fastq_suffix(self):
        self.assertEqual(barcode_name(Path("barcode01.fastq.gz")), "barcode01")
        self.assertEqual(barcode_name(Path("bc.fq")), "bc")

    def test_barcode_name_falls_back_to_stem_for_non_fastq(self):
        # Not a FASTQ suffix, so it falls through to Path.stem.
        self.assertEqual(barcode_name(Path("weird.txt")), "weird")


class TestFastqRecord(unittest.TestCase):
    def test_length_and_mean_quality_properties(self):
        rec = FastqRecord(header="@r1", seq="ACGTA", plus="+", qual="IIIII")
        self.assertEqual(rec.length, 5)
        # Uniform Phred-40 quality -> mean quality 40.0.
        self.assertEqual(rec.mean_quality, 40.0)
        # The property must delegate to the module-level function.
        self.assertEqual(rec.mean_quality, mean_quality(rec.qual))


class TestIterRecords(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def test_reads_two_plain_records(self):
        path = self.tmp / "reads.fastq"
        path.write_text(
            "@read1 desc\nACGTACGT\n+\nIIIIIIII\n"
            "@read2\nAACC\n+sep\n5555\n",
            encoding="utf-8",
        )
        records = list(iter_records(path))
        self.assertEqual(len(records), 2)

        first, second = records
        # Headers keep the leading '@' and the separator keeps its '+'.
        self.assertEqual(first.header, "@read1 desc")
        self.assertEqual(first.seq, "ACGTACGT")
        self.assertEqual(first.plus, "+")
        self.assertEqual(first.qual, "IIIIIIII")
        self.assertEqual(first.length, len("ACGTACGT"))
        self.assertEqual(first.length, 8)

        self.assertEqual(second.header, "@read2")
        self.assertEqual(second.plus, "+sep")
        self.assertEqual(second.length, 4)
        # Spot-check the per-record mean quality against the free function.
        self.assertEqual(second.mean_quality, mean_quality("5555"))
        self.assertEqual(second.mean_quality, 20.0)

    def test_truncated_final_record_raises(self):
        path = self.tmp / "truncated.fastq"
        # Only three lines: the missing quality line trips the truncation guard.
        path.write_text("@read1\nACGT\n+\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Truncated"):
            list(iter_records(path))

    def test_trailing_blank_line_is_tolerated(self):
        # Regression: a stray blank line after the last record was read as a truncated
        # record header and raised 'Truncated'. It must be skipped instead.
        path = self.tmp / "trailing_blank.fastq"
        path.write_text("@r1\nACGT\n+\nIIII\n\n", encoding="utf-8")
        records = list(iter_records(path))
        self.assertEqual([r.header for r in records], ["@r1"])

    def test_blank_line_between_records_is_skipped(self):
        path = self.tmp / "mid_blank.fastq"
        path.write_text("@r1\nAC\n+\nII\n\n@r2\nGT\n+\nII\n", encoding="utf-8")
        self.assertEqual([r.header for r in iter_records(path)], ["@r1", "@r2"])

    def test_header_without_at_raises(self):
        path = self.tmp / "bad_header.fastq"
        path.write_text("read1\nACGT\n+\nIIII\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Malformed FASTQ header"):
            list(iter_records(path))

    def test_separator_without_plus_raises(self):
        path = self.tmp / "bad_sep.fastq"
        path.write_text("@read1\nACGT\n-\nIIII\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Malformed FASTQ separator"):
            list(iter_records(path))

    def test_seq_qual_length_mismatch_raises(self):
        # Both directions of the ``len(seq) != len(qual)`` guard must raise, so a
        # mutation to ``>`` or ``<`` (which would silently accept one direction)
        # is killed.
        cases = {
            "seq_longer": ("@read1\nACGT\n+\nII\n"),  # len(seq)=4 > len(qual)=2
            "qual_longer": ("@read1\nAC\n+\nIIII\n"),  # len(seq)=2 < len(qual)=4
        }
        for label, body in cases.items():
            with self.subTest(label):
                path = self.tmp / f"mismatch_{label}.fastq"
                path.write_text(body, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "length mismatch"):
                    list(iter_records(path))


class TestGzipRoundTrip(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def test_write_then_read_gz_round_trips(self):
        rng = random.Random(20240724)
        originals = []
        for i in range(2):
            seq = "".join(rng.choice("ACGT") for _ in range(12))
            qual = "".join(rng.choice("!5I") for _ in range(12))
            originals.append(
                FastqRecord(header=f"@read{i}", seq=seq, plus="+", qual=qual)
            )

        path = self.tmp / "roundtrip.fastq.gz"
        with open_text(path, "wt") as fh:
            for rec in originals:
                write_record(fh, rec)

        # It really is a gzip stream, not a plain file mislabelled ".gz".
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            self.assertEqual(fh.readline(), originals[0].header + "\n")

        read_back = list(iter_records(path))
        self.assertEqual(read_back, originals)
        # Frozen dataclass equality is by value, so confirm each field survives.
        self.assertEqual(read_back[0].seq, originals[0].seq)
        self.assertEqual(read_back[1].qual, originals[1].qual)

    def test_write_then_read_plain_round_trips(self):
        # Exercises open_text's non-.gz write branch (plain open(), not gzip),
        # which the .gz round-trip never touches.
        rng = random.Random(20240724)
        originals = []
        for i in range(2):
            seq = "".join(rng.choice("ACGT") for _ in range(12))
            qual = "".join(rng.choice("!5I") for _ in range(12))
            originals.append(
                FastqRecord(header=f"@read{i}", seq=seq, plus="+", qual=qual)
            )

        path = self.tmp / "roundtrip.fastq"
        with open_text(path, "wt") as fh:
            for rec in originals:
                write_record(fh, rec)

        # It is a genuine uncompressed text file, not a gzip stream.
        self.assertEqual(
            path.read_text(encoding="utf-8").splitlines()[0], originals[0].header
        )
        with self.assertRaises(gzip.BadGzipFile):
            with gzip.open(path, "rt", encoding="utf-8") as fh:
                fh.readline()

        read_back = list(iter_records(path))
        self.assertEqual(read_back, originals)
        self.assertEqual(read_back[0].seq, originals[0].seq)
        self.assertEqual(read_back[1].qual, originals[1].qual)


class TestFindBarcodeFiles(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def test_lists_only_fastq_files_sorted_by_path(self):
        bc02 = self.tmp / "barcode02.fastq"
        bc01 = self.tmp / "barcode01.fq.gz"
        bc02.write_text("@r\nA\n+\nI\n", encoding="utf-8")
        with gzip.open(bc01, "wt", encoding="utf-8") as fh:
            fh.write("@r\nA\n+\nI\n")
        # A non-FASTQ file is ignored...
        (self.tmp / "ignore.txt").write_text("nope\n", encoding="utf-8")
        # ...and so is a directory, even one with a FASTQ-looking name.
        (self.tmp / "barcode00.fastq").mkdir()

        result = find_barcode_files(self.tmp)

        # Sorted by path: 'barcode01.fq.gz' precedes 'barcode02.fastq'.
        self.assertEqual([name for name, _ in result], ["barcode01", "barcode02"])
        self.assertEqual([p for _, p in result], [bc01, bc02])


if __name__ == "__main__":  # pragma: no cover
    unittest.main()

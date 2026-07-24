"""Unit tests for the per-read stats + length/quality filter step (stats.py).

These tests exercise the real filtering logic of ``stats_barcode`` by writing a
hand-built 4-line-per-record plain ``.fastq`` to a tmp dir, running the step to a
plain ``.fastq`` output (no gzip / bio tools involved), and re-reading the filtered
output with ``fastq.iter_records`` to assert exactly which records survived. Read
quality is controlled with uniform quality strings ('!'=Q0, '+'=Q10, 'I'=Q40 at
Phred offset 33) so expected mean-quality values are exact. The derived-property
zero-guards on ``BarcodeStats`` are checked by constructing the dataclass directly.

Run:  python -m unittest tests.test_stats -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine.fastq import iter_records
from validation_engine.steps.stats import (
    BarcodeStats,
    _stats_worker,
    run,
    stats_barcode,
    write_length_hist,
    write_stats_tsv,
)


def _write_fastq(path: Path, specs) -> None:
    """Write a plain 4-line-per-record FASTQ.

    *specs* is an iterable of ``(name, length, qual_char)``; the sequence is
    ``length`` copies of 'A' and the quality string is ``length`` copies of the
    single ``qual_char`` (so mean quality is exact and uniform per read).
    """
    with open(path, "w", encoding="utf-8") as fh:
        for name, length, qual_char in specs:
            fh.write(f"@{name}\n")
            fh.write("A" * length + "\n")
            fh.write("+\n")
            fh.write(qual_char * length + "\n")


class StatsBarcodeTestBase(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.in_path = self.tmp / "in.fastq"
        self.out_path = self.tmp / "out.fastq"

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _kept_headers(self):
        return [rec.header for rec in iter_records(self.out_path)]


class TestLengthFilter(StatsBarcodeTestBase):
    def test_min_length_drops_short_read(self):
        # Reads 500 / 1500 / 2000 bp, Q40 so quality never interferes.
        _write_fastq(self.in_path, [
            ("r500", 500, "I"),
            ("r1500", 1500, "I"),
            ("r2000", 2000, "I"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=1000, max_length=0, min_quality=0,
        )
        self.assertEqual(stats.reads_in, 3)
        self.assertEqual(stats.reads_out, 2)
        self.assertEqual(self._kept_headers(), ["@r1500", "@r2000"])
        self.assertNotIn("@r500", self._kept_headers())

    def test_min_length_boundary_is_inclusive(self):
        # A read whose length exactly == min_length must be KEPT: the filter is
        # `length < min_length`, so `<`->`<=` would wrongly drop the 1000 read.
        _write_fastq(self.in_path, [
            ("below", 999, "I"),
            ("equal", 1000, "I"),
            ("above", 1001, "I"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=1000, max_length=0, min_quality=0,
        )
        self.assertEqual(stats.reads_in, 3)
        self.assertEqual(stats.reads_out, 2)
        self.assertEqual(self._kept_headers(), ["@equal", "@above"])
        self.assertNotIn("@below", self._kept_headers())

    def test_max_length_boundary_is_inclusive(self):
        # A read whose length exactly == max_length must be KEPT: the filter is
        # `length > max_length`, so `>`->`>=` would wrongly drop the 1800 read.
        _write_fastq(self.in_path, [
            ("equal", 1800, "I"),
            ("above", 1801, "I"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=0, max_length=1800, min_quality=0,
        )
        self.assertEqual(stats.reads_in, 2)
        self.assertEqual(stats.reads_out, 1)
        self.assertEqual(self._kept_headers(), ["@equal"])
        self.assertNotIn("@above", self._kept_headers())

    def test_max_length_upper_bound_active(self):
        _write_fastq(self.in_path, [
            ("r500", 500, "I"),
            ("r1500", 1500, "I"),
            ("r2000", 2000, "I"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=1000, max_length=1800, min_quality=0,
        )
        # 500 dropped by min, 2000 dropped by max -> only the 1500 read kept.
        self.assertEqual(stats.reads_in, 3)
        self.assertEqual(stats.reads_out, 1)
        self.assertEqual(self._kept_headers(), ["@r1500"])

    def test_max_length_zero_means_no_upper_bound(self):
        # A very long read must survive when max_length == 0 (0 == 'off').
        _write_fastq(self.in_path, [("huge", 100_000, "I")])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=0, max_length=0, min_quality=0,
        )
        self.assertEqual(stats.reads_out, 1)
        self.assertEqual(self._kept_headers(), ["@huge"])
        self.assertEqual(stats.bases_out, 100_000)


class TestQualityFilter(StatsBarcodeTestBase):
    def test_min_quality_drops_low_quality_read(self):
        # Equal length reads: one Q10 ('+'), one Q0 ('!'); threshold Q9.
        _write_fastq(self.in_path, [
            ("q10", 1000, "+"),
            ("q0", 1000, "!"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=0, max_length=0, min_quality=9,
        )
        self.assertEqual(stats.reads_in, 2)
        self.assertEqual(stats.reads_out, 1)
        self.assertEqual(self._kept_headers(), ["@q10"])
        # The kept read's mean quality is exactly Q10.
        self.assertAlmostEqual(stats.mean_q_out, 10.0, places=6)

    def test_min_quality_boundary_is_inclusive(self):
        # A read whose mean quality exactly == min_quality must be KEPT: the
        # filter is `quality < min_quality`, so `<`->`<=` would wrongly drop the
        # Q10 read. '+'=Q10, '*'=Q9 (uniform strings give exact mean quality).
        _write_fastq(self.in_path, [
            ("q10", 1000, "+"),
            ("q9", 1000, "*"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=0, max_length=0, min_quality=10,
        )
        self.assertEqual(stats.reads_in, 2)
        self.assertEqual(stats.reads_out, 1)
        self.assertEqual(self._kept_headers(), ["@q10"])
        # The kept read sits exactly on the threshold at Q10.
        self.assertAlmostEqual(stats.mean_q_out, 10.0, places=6)


class TestHistogram(StatsBarcodeTestBase):
    def test_length_hist_bins_floor_to_bin_start(self):
        _write_fastq(self.in_path, [
            ("a", 1500, "I"),
            ("b", 1550, "I"),
            ("c", 1600, "I"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=0, max_length=0, min_quality=0, hist_bin=100,
        )
        self.assertEqual(stats.reads_out, 3)
        # 1500 and 1550 floor to bin 1500; 1600 to bin 1600.
        self.assertEqual(stats.length_hist, {1500: 2, 1600: 1})


class TestDerivedStats(StatsBarcodeTestBase):
    def test_aggregate_and_derived_properties(self):
        _write_fastq(self.in_path, [
            ("r500", 500, "I"),
            ("r1500", 1500, "I"),
            ("r2000", 2000, "I"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=1000, max_length=0, min_quality=0,
        )
        self.assertEqual(stats.reads_in, 3)
        self.assertEqual(stats.reads_out, 2)
        self.assertAlmostEqual(stats.frac_kept, 2 / 3, places=9)
        # Kept reads are the 1500 and 2000 bp reads.
        self.assertEqual(stats.bases_out, 1500 + 2000)
        self.assertAlmostEqual(stats.mean_len_out, 3500 / 2, places=9)
        self.assertEqual(stats.bases_in, 500 + 1500 + 2000)
        self.assertAlmostEqual(stats.mean_len_in, 4000 / 3, places=9)


class TestRoundTrip(StatsBarcodeTestBase):
    def test_output_roundtrips_as_valid_fastq(self):
        _write_fastq(self.in_path, [
            ("keep1", 1200, "I"),
            ("drop", 300, "I"),
            ("keep2", 1800, "I"),
        ])
        stats = stats_barcode(
            "bc01", self.in_path, self.out_path,
            min_length=1000, max_length=0, min_quality=0,
        )
        records = list(iter_records(self.out_path))
        # Exactly the kept subset, in input order, parseable as valid FASTQ.
        self.assertEqual(len(records), stats.reads_out)
        self.assertEqual([r.header for r in records], ["@keep1", "@keep2"])
        self.assertEqual([r.length for r in records], [1200, 1800])
        # Sequence/quality lengths agree (iter_records would have raised otherwise).
        for rec in records:
            self.assertEqual(len(rec.seq), len(rec.qual))


class TestStatsWorker(StatsBarcodeTestBase):
    def test_worker_matches_direct_call(self):
        _write_fastq(self.in_path, [
            ("r500", 500, "I"),
            ("r1500", 1500, "I"),
        ])
        task = ("bc01", self.in_path, self.out_path, 1000, 0, 0, 100)
        stats = _stats_worker(task)
        self.assertEqual(stats.barcode, "bc01")
        self.assertEqual(stats.reads_in, 2)
        self.assertEqual(stats.reads_out, 1)
        self.assertEqual([r.header for r in iter_records(self.out_path)], ["@r1500"])


class TestBarcodeStatsZeroGuards(unittest.TestCase):
    def test_zero_reads_return_zero_not_zerodivision(self):
        # Non-zero base/quality sums prove the guard (not just 0/1) is what returns 0.0.
        stats = BarcodeStats(
            barcode="empty",
            output=Path("unused.fastq"),
            reads_in=0,
            reads_out=0,
            bases_in=1234,
            bases_out=5678,
            sum_q_in=99.0,
            sum_q_out=88.0,
        )
        self.assertEqual(stats.mean_len_in, 0.0)
        self.assertEqual(stats.mean_len_out, 0.0)
        self.assertEqual(stats.mean_q_in, 0.0)
        self.assertEqual(stats.mean_q_out, 0.0)
        self.assertEqual(stats.frac_kept, 0.0)


class TestWriteTsvOutputs(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _make_stats(self) -> BarcodeStats:
        # reads_in=3 reads_out=2, bases_in=4000 bases_out=3500 -> exact derived cols.
        return BarcodeStats(
            barcode="bc01",
            output=self.tmp / "bc01.fastq",
            reads_in=3,
            reads_out=2,
            bases_in=4000,
            bases_out=3500,
            sum_q_in=120.0,   # mean_q_in = 40.00
            sum_q_out=80.0,   # mean_q_out = 40.00
            # Inserted OUT of ascending order on purpose: write_length_hist must
            # apply sorted() to emit 1500 before 1600, so removing that sorted()
            # call is a failing mutation rather than a no-op for this input.
            length_hist={1600: 1, 1500: 2},
        )

    def test_write_stats_tsv_formatting(self):
        stats = self._make_stats()
        path = self.tmp / "stats.tsv"
        write_stats_tsv(path, [stats])
        lines = path.read_text(encoding="utf-8").splitlines()
        self.assertEqual(
            lines[0],
            "barcode\treads_in\treads_out\tfrac_kept\tbases_in\tbases_out\t"
            "mean_len_in\tmean_len_out\tmean_q_in\tmean_q_out",
        )
        # frac_kept=0.6667, mean_len_in=1333.3, mean_len_out=1750.0, mean_q=40.00.
        self.assertEqual(
            lines[1],
            "bc01\t3\t2\t0.6667\t4000\t3500\t1333.3\t1750.0\t40.00\t40.00",
        )

    def test_write_length_hist_long_format_sorted(self):
        stats = self._make_stats()
        path = self.tmp / "length_hist.tsv"
        write_length_hist(path, [stats])
        lines = path.read_text(encoding="utf-8").splitlines()
        self.assertEqual(lines[0], "barcode\tbin_start\tcount")
        self.assertEqual(lines[1], "bc01\t1500\t2")
        self.assertEqual(lines[2], "bc01\t1600\t1")


class TestRunOrchestration(unittest.TestCase):
    """The public run() entry point over the sequential (processes==1) path."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.in_dir = self.tmp / "in"
        self.out_dir = self.tmp / "out"
        self.in_dir.mkdir()

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_run_sequential_writes_outputs_and_tsvs(self):
        _write_fastq(self.in_dir / "barcode01.fastq", [
            ("a", 500, "I"),
            ("b", 1500, "I"),
        ])
        _write_fastq(self.in_dir / "barcode02.fastq", [
            ("c", 2000, "I"),
        ])
        results = run(
            self.in_dir, self.out_dir,
            processes=1, min_length=1000, max_length=0, min_quality=0,
            hist_bin=100, compress=False,
        )
        # Two barcodes, discovered in sorted directory order.
        self.assertEqual([r.barcode for r in results], ["barcode01", "barcode02"])
        self.assertEqual(results[0].reads_in, 2)
        self.assertEqual(results[0].reads_out, 1)  # 500 dropped by min_length, 1500 kept
        self.assertEqual(results[1].reads_in, 1)
        self.assertEqual(results[1].reads_out, 1)
        # compress=False -> plain .fastq per-barcode outputs, filtered content only.
        self.assertTrue((self.out_dir / "barcode01.fastq").exists())
        self.assertTrue((self.out_dir / "barcode02.fastq").exists())
        self.assertEqual(
            [rec.header for rec in iter_records(self.out_dir / "barcode01.fastq")],
            ["@b"],
        )
        # Summary TSVs written into output_dir with a header + one row per barcode.
        stats_tsv = self.out_dir / "stats.tsv"
        hist_tsv = self.out_dir / "length_hist.tsv"
        self.assertTrue(stats_tsv.exists())
        self.assertTrue(hist_tsv.exists())
        stats_lines = stats_tsv.read_text(encoding="utf-8").splitlines()
        self.assertEqual(
            stats_lines[0],
            "barcode\treads_in\treads_out\tfrac_kept\tbases_in\tbases_out\t"
            "mean_len_in\tmean_len_out\tmean_q_in\tmean_q_out",
        )
        self.assertEqual(len(stats_lines), 3)  # header + 2 barcodes
        self.assertTrue(stats_lines[1].startswith("barcode01\t2\t1\t"))
        self.assertTrue(stats_lines[2].startswith("barcode02\t1\t1\t"))
        # Histogram: barcode01 kept 1500 -> bin 1500; barcode02 kept 2000 -> bin 2000.
        hist_lines = hist_tsv.read_text(encoding="utf-8").splitlines()
        self.assertEqual(hist_lines[0], "barcode\tbin_start\tcount")
        self.assertIn("barcode01\t1500\t1", hist_lines)
        self.assertIn("barcode02\t2000\t1", hist_lines)

    def test_run_output_extension_follows_compress_flag(self):
        # compress=True must select the .fastq.gz output extension (line 187).
        _write_fastq(self.in_dir / "barcode01.fastq", [("a", 1500, "I")])
        run(
            self.in_dir, self.out_dir,
            processes=1, min_length=0, max_length=0, min_quality=0, compress=True,
        )
        self.assertTrue((self.out_dir / "barcode01.fastq.gz").exists())
        self.assertFalse((self.out_dir / "barcode01.fastq").exists())

    def test_run_raises_file_not_found_on_empty_input_dir(self):
        # find_barcode_files returns [] -> run() must raise before writing anything.
        with self.assertRaises(FileNotFoundError):
            run(self.in_dir, self.out_dir, processes=1)
        self.assertFalse(self.out_dir.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)

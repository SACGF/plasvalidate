"""Unit tests for read-level de-concatenation (readdeconcat step).

Fully alignment-free / tool-free: ``_is_tandem`` and ``deconcatenate_read`` operate
on plain strings, and ``deconcatenate_fastq`` / ``readdeconcat_barcode`` run against
FASTQ files written with ``validation_engine.fastq.write_record`` in a tmpdir and read
back with ``iter_records``. No mappy / minimap2 / subprocess anywhere. A seeded
``random.Random`` builds a deterministic monomer ``M`` and an unrelated segment ``R``.

Run:  python -m unittest tests.test_readdeconcat -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine.fastq import FastqRecord, iter_records, open_text, write_record
from validation_engine.steps.readdeconcat import (
    SUMMARY_FILENAME,
    ReadDeconcatResult,
    _is_tandem,
    count_tandem_reads,
    deconcatenate_fastq,
    deconcatenate_read,
    readdeconcat_barcode,
    run,
    write_summary,
)

# Deterministic sequences (same pattern as test_align's RND).
RND = random.Random(7)


def _rand(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


M = _rand(400)        # a monomer
R = _rand(400)        # an unrelated (chimeric) segment, independent of M
M100 = _rand(100)     # a short monomer


def _mutate(seq: str, *, seed: int, rate: float) -> str:
    """Return a copy of *seq* with ~*rate* of bases deterministically substituted.

    Uses its own seeded ``random.Random`` so the result is stable across runs
    (models per-copy nanopore substitution error on a tandem's second copy).
    """
    rng = random.Random(seed)
    bases = "ACGT"
    out: list[str] = []
    for ch in seq:
        if rng.random() < rate:
            out.append(rng.choice([b for b in bases if b != ch]))
        else:
            out.append(ch)
    return "".join(out)


def _write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    """Write (header, seq) pairs as a plain FASTQ (quality == sequence length)."""
    with open_text(path, "wt") as out:
        for header, seq in records:
            write_record(out, FastqRecord(header, seq, "+", "I" * len(seq)))


class TestIsTandem(unittest.TestCase):
    def test_true_for_clean_tandem(self):
        # rest (second copy) is exactly the first copy -> k-mer self-overlap ~1.0.
        self.assertTrue(_is_tandem(M + M, 400))

    def test_false_for_chimeric(self):
        # unrelated second half shares ~0 anchor k-mers with the first monomer.
        self.assertFalse(_is_tandem(M + R, 400))

    def test_false_when_halves_too_short(self):
        # predicted=150, len=300 -> first/rest each 150 bp (< 200) -> guarded out.
        seq = M[:150] + M[:150]
        self.assertEqual(len(seq), 300)
        self.assertFalse(_is_tandem(seq, 150))

    def test_true_for_noisy_tandem(self):
        # Second copy carries ~10% deterministic substitutions (typical nanopore
        # error). A genuine tandem still shares far more than the 0.05 k-mer cutoff
        # (~0.34 of sampled anchors here), so the documented error/indel-tolerance
        # guarantee holds -> True. Pins the calibrated threshold against a mutant
        # that raises it toward 1.0 (which the exact-copy test alone would survive).
        m_noisy = _mutate(M, seed=1234, rate=0.10)
        self.assertNotEqual(m_noisy, M)                 # substitutions really applied
        self.assertTrue(_is_tandem(M + m_noisy, 400))

    def test_false_near_threshold_few_shared_kmers(self):
        # Second half is unrelated (R) except for a single verbatim 13-mer copied
        # from M, so only ~1.5% of sampled anchors hit -- below the 0.05 cutoff.
        # Sharing "a few percent" is not enough: pins the threshold from below
        # against a mutant that lowers it toward 0.0.
        rest = M[100:113] + R[13:]
        self.assertEqual(len(rest), 400)
        self.assertFalse(_is_tandem(M + rest, 400))


class TestDeconcatenateRead(unittest.TestCase):
    def test_no_size_none(self):
        self.assertEqual(deconcatenate_read(M, None), (M, 1))

    def test_no_size_zero(self):
        self.assertEqual(deconcatenate_read(M, 0), (M, 1))

    def test_clean_2x_tandem_collapses(self):
        # len 800, predicted 400, ratio 2, verified tandem -> trimmed to one monomer.
        self.assertEqual(deconcatenate_read(M + M, 400), (M, 2))

    def test_clean_3x_tandem_collapses(self):
        # len 1200, predicted 400, ratio 3, verified tandem -> one monomer.
        # Covers k=3 (docstring's "2x/3x tandem") and kills a k==2-only branch.
        self.assertEqual(deconcatenate_read(M + M + M, 400), (M, 3))

    def test_non_exact_tandem_trims_to_rounded_monomer(self):
        # len 810, predicted 400 -> ratio 2.025 (within copy_tol 0.15), verified
        # tandem. Trimmed length must be round(810/2) = 405, NOT predicted (400):
        # distinguishes m = round(L/k) from a seq[:predicted] shortcut.
        seq = M + M + M[:10]
        self.assertEqual(len(seq), 810)
        self.assertEqual(deconcatenate_read(seq, 400), (seq[:405], 2))

    def test_non_integer_multiple_unchanged(self):
        # len 960, predicted 400 -> ratio 2.4, |2.4-2| = 0.4 > copy_tol 0.15.
        seq = M + M + M[:160]
        self.assertEqual(len(seq), 960)
        self.assertEqual(deconcatenate_read(seq, 400), (seq, 1))

    def test_monomer_below_min_unchanged(self):
        # len 200, predicted 100 -> implied monomer 100 < min_monomer 200.
        seq = M100 + M100
        self.assertEqual(len(seq), 200)
        self.assertEqual(deconcatenate_read(seq, 100), (seq, 1))

    def test_chimeric_clean_ratio_not_collapsed(self):
        # len 800, predicted 400, clean ratio 2, but _is_tandem is False -> unchanged.
        seq = M + R
        self.assertEqual(deconcatenate_read(seq, 400), (seq, 1))


class TestDeconcatenateFastq(unittest.TestCase):
    def test_round_trip_collapses_tandem_only(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            in_path = d / "in.fastq"
            out_path = d / "out.fastq"
            _write_fastq(in_path, [("@mono", M), ("@tandem", M + M)])

            counts = deconcatenate_fastq(in_path, out_path, 400)
            self.assertEqual(counts, (2, 1, 400))  # reads_in, reads_collapsed, bp_removed

            out = list(iter_records(out_path))  # succeeds => no qual/seq length mismatch
            self.assertEqual(len(out), 2)
            by_header = {r.header: r for r in out}
            self.assertEqual(by_header["@mono"].seq, M)       # monomer untouched
            self.assertEqual(by_header["@tandem"].seq, M)     # tandem trimmed to one copy
            for r in out:
                self.assertEqual(len(r.seq), len(r.qual))     # qual trimmed to match


class TestCountTandemReads(unittest.TestCase):
    def test_counts_match_deconcatenate_fastq_and_writes_nothing(self):
        # count_tandem_reads must return exactly what deconcatenate_fastq reports,
        # while creating no output file -- this pins the "neutral" guarantee the
        # assemble.py skip-the-copy optimisation relies on.
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            in_path = d / "in.fastq"
            out_path = d / "out.fastq"
            _write_fastq(in_path, [("@mono", M), ("@tandem", M + M)])

            counted = count_tandem_reads(in_path, 400)
            self.assertFalse(out_path.exists())        # detection pass writes nothing

            written = deconcatenate_fastq(in_path, out_path, 400)
            self.assertEqual(counted, written)         # identical decisions
            self.assertEqual(counted, (2, 1, 400))     # reads_in, collapsed, bp_removed

    def test_no_collapse_returns_zero(self):
        # predicted 800: the M+M read has ratio 1 -> nothing collapses. The common
        # no-collapse case the optimisation targets returns (reads_in, 0, 0).
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            in_path = d / "in.fastq"
            _write_fastq(in_path, [("@mono", M), ("@tandem", M + M)])
            self.assertEqual(count_tandem_reads(in_path, 800), (2, 0, 0))


class TestReaddeconcatBarcode(unittest.TestCase):
    def _make_input(self, d: Path) -> tuple[Path, Path]:
        in_path = d / "bc01.fastq"
        out_path = d / "bc01.out.fastq"
        _write_fastq(in_path, [("@mono", M), ("@tandem", M + M)])
        return in_path, out_path

    def test_no_size_passthrough(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            in_path, out_path = self._make_input(d)
            res = readdeconcat_barcode("bc01", in_path, out_path, None)

            self.assertEqual(res.status, "no_size")
            self.assertEqual(res.reads_in, 2)
            self.assertEqual(res.reads_collapsed, 0)
            self.assertEqual(res.bp_removed, 0)

            out = {r.header: r.seq for r in iter_records(out_path)}
            self.assertEqual(out["@mono"], M)          # copied unchanged
            self.assertEqual(out["@tandem"], M + M)    # copied unchanged

    def test_ok_collapses_real_tandem(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            in_path, out_path = self._make_input(d)
            res = readdeconcat_barcode("bc01", in_path, out_path, 400)

            self.assertEqual(res.status, "ok")
            self.assertEqual(res.reads_in, 2)
            self.assertGreaterEqual(res.reads_collapsed, 1)
            self.assertEqual(res.reads_collapsed, 1)
            self.assertEqual(res.bp_removed, 400)

            # Confirm real trimming at the barcode level, not just the counters:
            # a bug that reports the right counts but writes wrong bytes fails here.
            out = {r.header: r.seq for r in iter_records(out_path)}
            self.assertEqual(out["@tandem"], M)        # tandem trimmed to one monomer
            self.assertEqual(out["@mono"], M)          # monomer untouched


class TestRun(unittest.TestCase):
    def _write_sizes(self, path: Path, rows: list[tuple[str, int]]) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("barcode\tpredicted_size\n")
            for bc, size in rows:
                fh.write(f"{bc}\t{size}\n")

    def test_single_process_run_routes_sizes_and_writes_summary(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            reads_dir = d / "reads"
            out_dir = d / "out"
            reads_dir.mkdir()
            # Identical input in both barcodes; only the per-barcode predicted
            # size differs, so behaviour must diverge purely on the size lookup.
            _write_fastq(reads_dir / "bc01.fastq", [("@mono", M), ("@tandem", M + M)])
            _write_fastq(reads_dir / "bc02.fastq", [("@mono", M), ("@tandem", M + M)])
            sizes_path = d / "sizes.tsv"
            self._write_sizes(sizes_path, [("bc01", 400), ("bc02", 800)])

            results = run(reads_dir, out_dir, sizes_path, processes=1)

            by_bc = {r.barcode: r for r in results}
            self.assertEqual(set(by_bc), {"bc01", "bc02"})

            # bc01 predicted 400: the M+M tandem (ratio 2) collapses.
            self.assertEqual(by_bc["bc01"].status, "ok")
            self.assertEqual(by_bc["bc01"].reads_in, 2)
            self.assertEqual(by_bc["bc01"].reads_collapsed, 1)
            self.assertEqual(by_bc["bc01"].bp_removed, 400)

            # bc02 predicted 800: same reads, but ratio 1 -> nothing collapses.
            # Proves each barcode used its OWN size, not a single shared lookup.
            self.assertEqual(by_bc["bc02"].status, "ok")
            self.assertEqual(by_bc["bc02"].reads_in, 2)
            self.assertEqual(by_bc["bc02"].reads_collapsed, 0)
            self.assertEqual(by_bc["bc02"].bp_removed, 0)

            # The bc01 output FASTQ is really trimmed (wiring writes to output_dir).
            out01 = {r.header: r.seq for r in iter_records(out_dir / "bc01.fastq")}
            self.assertEqual(out01["@tandem"], M)
            self.assertEqual(out01["@mono"], M)

            # Summary TSV written into output_dir: header + one row per barcode.
            summary = out_dir / SUMMARY_FILENAME
            self.assertTrue(summary.exists())
            self.assertEqual(len(summary.read_text(encoding="utf-8").splitlines()), 3)

    def test_empty_reads_dir_raises(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            reads_dir = d / "reads"
            out_dir = d / "out"
            reads_dir.mkdir()                       # exists but holds no FASTQ files
            sizes_path = d / "sizes.tsv"
            self._write_sizes(sizes_path, [("bc01", 400)])
            with self.assertRaises(FileNotFoundError):
                run(reads_dir, out_dir, sizes_path, processes=1)


class TestWriteSummary(unittest.TestCase):
    def test_summary_header_and_rows(self):
        results = [
            ReadDeconcatResult("bc01", None, reads_in=10, reads_collapsed=2,
                               bp_removed=800, status="ok"),
            ReadDeconcatResult("bc02", None, reads_in=5, reads_collapsed=0,
                               bp_removed=0, status="no_size"),
        ]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "summary.tsv"
            write_summary(path, results)
            lines = path.read_text(encoding="utf-8").splitlines()

        self.assertEqual(lines[0], "barcode\treads_in\treads_collapsed\tbp_removed\tstatus")
        self.assertEqual(lines[1], "bc01\t10\t2\t800\tok")
        self.assertEqual(lines[2], "bc02\t5\t0\t0\tno_size")
        self.assertEqual(len(lines), 3)


if __name__ == "__main__":
    unittest.main(verbosity=2)

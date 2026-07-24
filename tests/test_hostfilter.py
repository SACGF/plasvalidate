"""Unit tests for Step 2 host filtering (tool-free seams of hostfilter.py).

Covers the pure keep/drop logic (``is_host_read``), the per-barcode accounting
and output-writing loop (``hostfilter_barcode``), and the two ``run()`` guard
branches that raise ``FileNotFoundError`` before any mappy import. All alignment
is driven by a fake aligner exposing ``.map(seq) -> [hit]`` with ``q_st``/``q_en``
(the same seam used by tests/test_align.py); no mappy/minimap2 is ever imported.

The write_summary / HostFilterResult.frac_removed surface is intentionally left
to tests/test_concatemer_contamination.py::TestHostfilterSummary.

Run:  python -m unittest tests.test_hostfilter -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine.fastq import FastqRecord, iter_records, open_text, write_record
from validation_engine.steps import hostfilter
from validation_engine.steps.hostfilter import (
    HostFilterResult,
    hostfilter_barcode,
    is_host_read,
)

RND = random.Random(11)


class FakeHit:
    """Minimal hit exposing only the fields is_host_read reads: q_st/q_en."""

    def __init__(self, q_st: int, q_en: int):
        self.q_st = q_st
        self.q_en = q_en


class FakeAligner:
    """Yields a fixed list of hits for every read (seq-independent)."""

    def __init__(self, hits):
        self._hits = list(hits)

    def map(self, seq, buf=None):
        return list(self._hits)


class MotifAligner:
    """Returns a single full-cover host hit only when *motif* is in the read."""

    def __init__(self, motif: str):
        self._motif = motif

    def map(self, seq, buf=None):
        if self._motif and self._motif in seq:
            return [FakeHit(0, len(seq))]
        return []


def _rand_seq(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


def _record(header: str, seq: str) -> FastqRecord:
    # Quality string is a same-length run of 'I' (Phred 40) so len(seq)==len(qual).
    return FastqRecord(header=header, seq=seq, plus="+", qual="I" * len(seq))


def _write_fastq(path: Path, records) -> None:
    with open_text(path, "wt") as fh:
        for rec in records:
            write_record(fh, rec)


class TestIsHostRead(unittest.TestCase):
    def test_drop_when_best_cover_meets_threshold(self):
        # 60/100 = 0.6 coverage, threshold 0.5 -> dropped as host.
        seq = _rand_seq(100)
        aligner = FakeAligner([FakeHit(0, 60)])
        self.assertIs(is_host_read(aligner, seq, 0.5), True)

    def test_drop_when_cover_exactly_equals_threshold(self):
        # Boundary: 50/100 == min_coverage 0.5. Docstring pins "at least
        # min_coverage" (line 98: best_cov >= min_coverage) -> dropped. Locks
        # against a >= -> > off-by-one that would flip this to keep.
        seq = _rand_seq(100)
        on_boundary = FakeAligner([FakeHit(0, 50)])
        self.assertIs(is_host_read(on_boundary, seq, 0.5), True)
        # Just-below sibling (49/100 = 0.49) locks the other side -> kept.
        below_boundary = FakeAligner([FakeHit(0, 49)])
        self.assertIs(is_host_read(below_boundary, seq, 0.5), False)

    def test_keep_when_cover_below_threshold(self):
        # 30/100 = 0.3 coverage, threshold 0.5 -> kept (plasmid read clipping host).
        seq = _rand_seq(100)
        aligner = FakeAligner([FakeHit(0, 30)])
        self.assertIs(is_host_read(aligner, seq, 0.5), False)

    def test_keep_when_no_alignment(self):
        # No hits -> best_cov stays 0.0 -> kept.
        seq = _rand_seq(100)
        aligner = FakeAligner([])
        self.assertIs(is_host_read(aligner, seq, 0.5), False)

    def test_empty_sequence_is_kept_without_consulting_aligner(self):
        # read_len == 0 short-circuits to False even if the aligner would map.
        class BoomAligner:
            def map(self, seq, buf=None):  # pragma: no cover - must never run
                raise AssertionError("aligner.map must not be called for empty seq")

        self.assertIs(is_host_read(BoomAligner(), "", 0.5), False)

    def test_epi2me_mode_drops_on_any_alignment(self):
        # min_coverage == 0 (EPI2ME): any non-zero coverage drops the read...
        seq = _rand_seq(100)
        any_hit = FakeAligner([FakeHit(0, 10)])  # coverage 0.1
        self.assertIs(is_host_read(any_hit, seq, 0.0), True)
        # ...but an unmapped read is still kept.
        no_hit = FakeAligner([])
        self.assertIs(is_host_read(no_hit, seq, 0.0), False)

    def test_best_coverage_across_multiple_hits_wins(self):
        # Two hits (0.2 and 0.7); the max coverage (0.7) decides -> dropped.
        seq = _rand_seq(100)
        aligner = FakeAligner([FakeHit(0, 20), FakeHit(0, 70)])
        self.assertIs(is_host_read(aligner, seq, 0.5), True)
        # Order-independence: same two hits reversed still resolves to drop.
        reversed_aligner = FakeAligner([FakeHit(0, 70), FakeHit(0, 20)])
        self.assertIs(is_host_read(reversed_aligner, seq, 0.5), True)


class TestHostfilterBarcode(unittest.TestCase):
    def test_accounting_and_output_content(self):
        motif = "GGGGGGGG"  # 8-mer host signature
        keep1 = _record("@r1 keep", "ACGTACGTACGTACGT")
        drop1 = _record("@r2 host", "ACGT" + motif + "ACGT")
        keep2 = _record("@r3 keep", "TTTTAAAACCCCTTTT")
        drop2 = _record("@r4 host", motif + "CCCCAAAA")
        keep3 = _record("@r5 keep", "AACCGGTTAACCGGTT")
        records = [keep1, drop1, keep2, drop2, keep3]

        with tempfile.TemporaryDirectory() as tmp:
            in_path = Path(tmp) / "bc01.fastq"
            out_path = Path(tmp) / "bc01.filtered.fastq"
            _write_fastq(in_path, records)

            result = hostfilter_barcode(
                "bc01", in_path, out_path, MotifAligner(motif)
            )
            written = list(iter_records(out_path))

        self.assertIsInstance(result, HostFilterResult)
        self.assertEqual(result.barcode, "bc01")
        self.assertEqual(result.output, out_path)
        self.assertEqual(result.reads_in, 5)
        self.assertEqual(result.reads_kept, 3)
        self.assertEqual(result.reads_removed, 2)
        self.assertAlmostEqual(result.frac_removed, 0.4)
        # Exactly the non-host records, in their original order.
        self.assertEqual(written, [keep1, keep2, keep3])

    def test_all_reads_kept_when_nothing_maps(self):
        records = [_record(f"@r{i}", _rand_seq(40)) for i in range(4)]

        with tempfile.TemporaryDirectory() as tmp:
            in_path = Path(tmp) / "bc02.fastq"
            out_path = Path(tmp) / "bc02.filtered.fastq"
            _write_fastq(in_path, records)

            result = hostfilter_barcode(
                "bc02", in_path, out_path, FakeAligner([])
            )
            written = list(iter_records(out_path))

        self.assertEqual(result.reads_in, 4)
        self.assertEqual(result.reads_kept, 4)
        self.assertEqual(result.reads_removed, 0)
        self.assertEqual(result.frac_removed, 0.0)
        self.assertEqual(written, records)


class TestRunGuards(unittest.TestCase):
    def test_missing_host_reference_raises(self):
        with tempfile.TemporaryDirectory() as tmp:
            input_dir = Path(tmp) / "in"
            input_dir.mkdir()
            missing_ref = Path(tmp) / "no_such_reference.fasta"
            self.assertFalse(missing_ref.exists())
            with self.assertRaisesRegex(FileNotFoundError, "Host reference not found"):
                hostfilter.run(input_dir, Path(tmp) / "out", missing_ref)

    def test_empty_input_dir_raises(self):
        with tempfile.TemporaryDirectory() as tmp:
            input_dir = Path(tmp) / "in"
            input_dir.mkdir()  # exists but contains no FASTQ files
            ref = Path(tmp) / "host.fasta"
            ref.write_text(">host\nACGT\n", encoding="utf-8")
            self.assertTrue(ref.exists())
            with self.assertRaisesRegex(FileNotFoundError, "No FASTQ files found"):
                hostfilter.run(input_dir, Path(tmp) / "out", ref)


if __name__ == "__main__":
    unittest.main(verbosity=2)

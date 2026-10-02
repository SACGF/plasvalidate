"""Correctness test for the threaded base-support pileup (steps/support.py).

The pileup is a map-reduce: reads are striped across a thread pool, each thread accumulates
local per-base counts, and they're summed. Addition is order-independent, so the threaded
result MUST equal the serial one - this test proves that with a mocked ``mappy`` (so it runs
under plain Windows Python, no real aligner). It also guards the batching/merge plumbing.

Run:  python -m unittest tests.test_support_threading -v
"""

from __future__ import annotations

import sys
import tempfile
import types
import unittest
from pathlib import Path


# ---- fake mappy: each read aligns forward to r_st=0 with an all-match CIGAR --------------
class _Hit:
    def __init__(self, q, L):
        n = min(len(q), L)
        self.strand = 1
        self.mapq = 60
        self.mlen = n
        self.blen = n
        self.q_st = 0
        self.q_en = n
        self.r_st = 0
        self.cigar = [(n, 0)]          # n bases of M


class _Aligner:
    def __init__(self, seq=None, preset=None):
        self._L = (len(seq) // 2) if seq else 0   # support doubles the reference (seq+seq)

    def __bool__(self):
        return self._L > 0

    def map(self, cand, buf=None):
        if self._L and not cand.startswith("N"):     # a read of Ns stands for host DNA
            yield _Hit(cand, self._L)


_fake = types.ModuleType("mappy")
_fake.Aligner = _Aligner
_fake.ThreadBuffer = type("ThreadBuffer", (), {})

# support imports mappy lazily, so the fake only needs to be in place while this module's
# tests run. Restore whatever was there afterwards: leaving it installed broke every later
# test that uses the real aligner.
_saved_mappy = None


def setUpModule():
    global _saved_mappy
    _saved_mappy = sys.modules.get("mappy")
    sys.modules["mappy"] = _fake


def tearDownModule():
    if _saved_mappy is None:
        sys.modules.pop("mappy", None)
    else:
        sys.modules["mappy"] = _saved_mappy


from validation_engine.steps import support  # noqa: E402


def _write_fastq(path: Path, seq: str, n: int) -> None:
    qual = "I" * len(seq)
    with open(path, "w", encoding="utf-8") as fh:
        for i in range(n):
            fh.write(f"@r{i}\n{seq}\n+\n{qual}\n")


def _write_fasta(path: Path, seq: str) -> None:
    path.write_text(">final\n" + seq + "\n", encoding="utf-8")


class TestSupportThreading(unittest.TestCase):
    def _run(self, threads: int, seq: str, nreads: int):
        d = Path(tempfile.mkdtemp())
        fasta = d / "barcode01.fasta"
        reads = d / "barcode01.fastq"
        _write_fasta(fasta, seq)
        _write_fastq(reads, seq, nreads)
        res = support.pileup_barcode("barcode01", fasta, reads, d / "out",
                                     min_mapq=0, min_identity=0.5, min_read_frac=0.5,
                                     threads=threads)
        track = (d / "out" / f"barcode01.{support.TRACK_SUFFIX}").read_text()
        return res, track

    def test_threaded_equals_serial(self):
        seq = "ACGTACGTACGTACGTACGT"   # L = 20
        nreads = 500                    # enough to span several batches/stripes
        r1, t1 = self._run(1, seq, nreads)
        r4, t4 = self._run(4, seq, nreads)
        # byte-identical per-base track regardless of thread count
        self.assertEqual(t1, t4)
        self.assertEqual(r1.reads_used, r4.reads_used)
        self.assertEqual(r1.reads_total, r4.reads_total)
        self.assertEqual(r1.reads_total, nreads)
        self.assertEqual(r1.reads_used, nreads)         # all reads align in the mock
        # each of the 20 positions has depth == nreads, all votes on the matching base
        lines = [ln for ln in t1.splitlines()[1:] if ln]
        self.assertEqual(len(lines), len(seq))
        for i, ln in enumerate(lines):
            pos, base, depth, a, c, g, t, md, ins = ln.split("\t")   # md: Medaka-changed flag
            self.assertEqual(int(depth), nreads)
            col = {"A": a, "C": c, "G": g, "T": t}[seq[i]]
            self.assertEqual(int(col), nreads)          # every read voted this base here

    def test_small_input_serial_path(self):
        # nthreads=1 uses the streaming serial path; still correct
        r, t = self._run(1, "ACGTACGT", 3)
        self.assertEqual(r.reads_used, 3)
        self.assertEqual(len(t.splitlines()), 1 + 8)    # header + 8 positions

class TestSupportDepthCap(unittest.TestCase):
    """max_depth stops the pileup at that depth, reads met in hash order; 0 keeps every read."""

    def _run(self, nreads: int, max_depth: float, seq: str = "ACGTTGCAAGCT" * 5):
        d = Path(tempfile.mkdtemp())
        fasta = d / "barcode01.fasta"
        reads = d / "barcode01.fastq"
        _write_fasta(fasta, seq)
        _write_fastq(reads, seq, nreads)
        res = support.pileup_barcode("barcode01", fasta, reads, d / "out",
                                     min_mapq=0, min_identity=0.5, min_read_frac=0.5,
                                     threads=1, max_depth=max_depth)
        support.write_summary(d / "out" / support.SUMMARY_FILENAME, [res])
        return res, d / "out"

    def test_uncapped_uses_every_read(self):
        res, _ = self._run(300, 0)
        self.assertEqual((res.reads_total, res.reads_sampled, res.reads_used), (300, 300, 300))
        self.assertEqual(res.mean_depth, 300.0)

    def test_cap_takes_a_sample_by_read_id_and_records_it(self):
        # 1000x available, cap 100x: reads met in hash order until the pileup holds 100x
        res, out = self._run(1000, 100)
        self.assertEqual(res.reads_total, 1000)
        self.assertAlmostEqual(res.reads_sampled, 100, delta=30)
        self.assertEqual(res.reads_used, res.reads_sampled)
        self.assertAlmostEqual(res.mean_depth, res.reads_sampled, delta=1)
        head, row = (out / support.SUMMARY_FILENAME).read_text().splitlines()
        cols = dict(zip(head.split("\t"), row.split("\t")))
        self.assertEqual((cols["reads_total"], cols["reads_sampled"], cols["max_depth"]),
                         ("1000", str(res.reads_sampled), "100"))

    def test_cap_above_available_depth_changes_nothing(self):
        capped, a = self._run(50, 2000)
        full, b = self._run(50, 0)
        self.assertEqual(capped.reads_sampled, 50)
        self.assertEqual((a / f"barcode01.{support.TRACK_SUFFIX}").read_text(),
                         (b / f"barcode01.{support.TRACK_SUFFIX}").read_text())

    def test_it_stops_at_the_first_step_of_the_hash_that_holds_the_cap(self):
        # each read aligns with 55 matches and a 5-base deletion: 60 bases of depth. The stop
        # is checked where the hash crosses a sixteenth of the share the cap needs, and counts
        # deleted bases as depth, as the mean depth does
        from validation_engine.fastq import FastqRecord, read_hash

        class _Gapped(_Hit):
            def __init__(self, q, L):
                super().__init__(q, L)
                self.mlen, self.q_en, self.cigar = 55, 55, [(20, 0), (5, 2), (35, 0)]

        class _Aligner2(_Aligner):
            def map(self, cand, buf=None):
                yield _Gapped(cand, self._L)
        from unittest import mock
        for nreads, cap in ((1000, 100), (1000, 90), (100, 10), (300, 7)):
            with mock.patch.object(_fake, "Aligner", _Aligner2):
                res, _ = self._run(nreads, cap)
            hashes = [read_hash(FastqRecord(f"@r{i}", "", "+", "")) for i in range(nreads)]
            step = max(cap / nreads / 16, 1 / 4096)
            k = 1
            while sum(h < k * step for h in hashes) < cap:      # cap reads hold cap x
                k += 1
            self.assertEqual(res.reads_sampled, sum(h < k * step for h in hashes), (nreads, cap))

    def test_a_chunk_is_never_more_than_one_batch(self):
        sizes = []
        real = support._pileup_chunk

        def counting(aligner, records, *a, **k):
            sizes.append(len(records))
            return real(aligner, records, *a, **k)
        from unittest import mock
        with mock.patch.object(support, "_pileup_chunk", counting):
            res, _ = self._run(10000, 0)
        self.assertEqual(res.reads_used, 10000)
        self.assertLessEqual(max(sizes), 4096)

    def test_mostly_host_reads_are_piled_up_in_few_steps(self):
        # 100 plasmid reads among 30,000 of host DNA, cap 20x (a fifth of the file): the stop
        # is checked at steps of the hash no finer than 1/4096 (~820 here), so the reads are
        # not piled up one call at a time (~3,500)
        d = Path(tempfile.mkdtemp())
        seq = "ACGTTGCAAGCT" * 5
        _write_fasta(d / "barcode01.fasta", seq)
        with open(d / "barcode01.fastq", "w", encoding="utf-8") as fh:
            for i in range(30100):
                s = seq if i % 301 == 0 else "N" * len(seq)
                fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
        calls = []
        real = support._pileup_chunk

        def counting(*a, **k):
            calls.append(1)
            return real(*a, **k)
        from unittest import mock
        with mock.patch.object(support, "_pileup_chunk", counting):
            res = support.pileup_barcode("barcode01", d / "barcode01.fasta",
                                         d / "barcode01.fastq", d / "out", min_mapq=0,
                                         min_identity=0.5, min_read_frac=0.5, threads=1,
                                         max_depth=20)
        self.assertGreaterEqual(res.reads_used, 20)
        self.assertLess(len(calls), 1000)

    def test_totals_come_from_the_trim_stats_when_present(self):
        d = Path(tempfile.mkdtemp())
        reads = d / "barcode01.fastq"
        _write_fastq(reads, "A" * 100, 1000)
        (d / "stats.tsv").write_text(
            "barcode\treads_in\treads_out\tbases_in\tbases_out\n"
            "barcode01\t1000\t1000\t100000\t100000\n")
        self.assertEqual(support._read_totals(reads), (1000, 100000))
        keep, total = support._even_sample(reads, 10, 1000)      # 100 kb / (1000 x 10 bp)
        self.assertEqual(total, 1000)
        self.assertEqual(len([i for i in range(total) if keep(i)]), 100)

    def test_falls_back_to_counting_without_stats(self):
        d = Path(tempfile.mkdtemp())
        reads = d / "barcode01.fastq"
        _write_fastq(reads, "A" * 100, 1000)
        self.assertIsNone(support._read_totals(reads))
        keep, total = support._even_sample(reads, 10, 1000)
        self.assertEqual(total, 1000)
        self.assertEqual(len([i for i in range(total) if keep(i)]), 100)

    def test_stats_for_another_barcode_is_ignored(self):
        d = Path(tempfile.mkdtemp())
        reads = d / "barcode01.fastq"
        _write_fastq(reads, "A" * 100, 10)
        (d / "stats.tsv").write_text(
            "barcode\treads_out\tbases_out\nbarcode99\t5\t500\n")
        self.assertIsNone(support._read_totals(reads))

    def test_even_sample_spans_the_whole_file(self):
        d = Path(tempfile.mkdtemp())
        reads = d / "r.fastq"
        _write_fastq(reads, "A" * 100, 1000)          # 100 kb total over a 10 bp sequence
        keep, total = support._even_sample(reads, 10, 1000)   # target 10 kb -> every 10th
        picked = [i for i in range(total) if keep(i)]
        self.assertEqual(total, 1000)
        self.assertEqual(len(picked), 100)
        self.assertEqual(picked[0], 0)
        self.assertGreaterEqual(picked[-1], 990)      # reaches the end of the file, not the first 100


if __name__ == "__main__":
    unittest.main(verbosity=2)

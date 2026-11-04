"""A sample's trimmed reads are parsed once and served from memory to every later stage.

Inside ``fastq.shared_reads(folder)`` the first ``iter_records`` of a read file in that folder
parses it whole; every later one, and every ``hash_ordered_reads``, gives the same records in
the same order as reading the file would, with the same over-long reads passed over. A file
that changes is read again, one over the size limit or that can't be read whole is read from
disk each time (raising as it always did), and the records go when the block ends.

Run:  python -m unittest tests.test_shared_reads -v
"""

from __future__ import annotations

import os
import random
import unittest
from pathlib import Path
from unittest import mock

from tests._support import temp_dir
from validation_engine import fastq


def _reads(n: int, seed: int) -> list[tuple[str, str, str]]:
    rng = random.Random(seed)
    out = []
    for i in range(n):
        s = "".join(rng.choice("ACGT") for _ in range(rng.randint(50, 400)))
        q = "".join(chr(33 + rng.randint(2, 40)) for _ in s)
        out.append((f"@read{i} ch={i % 7}", s, q))
    return out


def _write(path: Path, reads, gz: bool = False) -> Path:
    text = "".join(f"{h}\n{s}\n+\n{q}\n" for h, s, q in reads)
    if gz:
        with fastq.gzip_open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


class TestSharedReads(unittest.TestCase):
    def setUp(self):
        self.tmp = temp_dir(self)
        self.reads = _reads(300, seed=1)

    def _count_parses(self):
        calls = []
        real = fastq._read_records

        def counting(path, too_long):
            calls.append(Path(path))
            return real(path, too_long)
        return calls, mock.patch.object(fastq, "_read_records", counting)

    def test_same_records_in_the_same_order_parsed_once(self):
        for gz in (False, True):
            with self.subTest(gz=gz):
                path = _write(self.tmp / ("bc.fastq.gz" if gz else "bc.fastq"), self.reads, gz)
                want = list(fastq.iter_records(path))
                calls, patch = self._count_parses()
                with patch, fastq.shared_reads(self.tmp):
                    first = list(fastq.iter_records(path))
                    second = list(fastq.iter_records(path))
                    partial = []
                    for rec in fastq.iter_records(path):       # a stage that stops early
                        partial.append(rec)
                        if len(partial) == 10:
                            break
                    third = list(fastq.iter_records(path))
                self.assertEqual(first, want)
                self.assertEqual(second, want)
                self.assertEqual(third, want)
                self.assertEqual(partial, want[:10])
                self.assertEqual(len(calls), 1)
                path.unlink()

    def test_hash_order_is_the_order_the_batches_give(self):
        path = _write(self.tmp / "bc.fastq", self.reads)
        for limit in (fastq.WALK_BATCH_BASES, 5_000):           # one batch; many batches
            with mock.patch.object(fastq, "WALK_BATCH_BASES", limit):
                want = [(r.header, r.seq, r.plus, r.qual)
                        for r in fastq.hash_ordered_reads(path, 300, 20)]
                with fastq.shared_reads(self.tmp):
                    got = [(r.header, r.seq, r.plus, r.qual)
                           for r in fastq.hash_ordered_reads(path, 300, 20)]
                    again = [(r.header, r.seq, r.plus, r.qual)
                             for r in fastq.hash_ordered_reads(path, 300, 0)]
            self.assertEqual(got, want)
            self.assertEqual(again, want)
            self.assertEqual(len(got), len(self.reads))

    def test_duplicate_read_ids_keep_their_order(self):
        reads = self.reads[:50] + [(self.reads[3][0], "ACGT" * 30, "I" * 120)]
        path = _write(self.tmp / "bc.fastq", reads)
        want = [(r.header, r.seq) for r in fastq.hash_ordered_reads(path, 300, 0)]
        with fastq.shared_reads(self.tmp):
            got = [(r.header, r.seq) for r in fastq.hash_ordered_reads(path, 300, 0)]
        self.assertEqual(got, want)

    def test_over_long_reads_are_passed_over_the_same_way(self):
        path = _write(self.tmp / "bc.fastq", self.reads)
        with mock.patch.object(fastq, "MAX_READ_BASES", 300):
            want_long: list[int] = []
            want = list(fastq.iter_records(path, too_long=want_long))
            self.assertTrue(want_long)
            with fastq.shared_reads(self.tmp):
                list(fastq.iter_records(path))
                got_long: list[int] = []
                got = list(fastq.iter_records(path, too_long=got_long))
        self.assertEqual(got, want)
        self.assertEqual(got_long, want_long)

    def test_a_changed_file_is_read_again(self):
        path = _write(self.tmp / "bc.fastq", self.reads)
        with fastq.shared_reads(self.tmp):
            self.assertEqual(len(list(fastq.iter_records(path))), 300)
            _write(path, self.reads[:20])
            st = path.stat()
            os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns + 10_000_000))
            self.assertEqual(list(fastq.iter_records(path)), list(fastq._read_records(path, None)))
            self.assertEqual(len(list(fastq.iter_records(path))), 20)

    def test_over_the_limit_reads_from_disk_each_time(self):
        path = _write(self.tmp / "bc.fastq", self.reads)
        calls, patch = self._count_parses()
        with patch, mock.patch.object(fastq, "SHARED_READS_MAX_BASES", 1000), \
                fastq.shared_reads(self.tmp):
            a = list(fastq.iter_records(path))
            b = list(fastq.iter_records(path))
        self.assertEqual(a, b)
        self.assertEqual(len(a), 300)
        self.assertEqual(len(calls), 3)          # the load that gave up, then one per read
        (self.tmp / "stats.tsv").write_text(
            "barcode\treads_out\tbases_out\nbc\t300\t999999999\n")
        calls, patch = self._count_parses()
        with patch, fastq.shared_reads(self.tmp):
            list(fastq.iter_records(path))
            list(fastq.iter_records(path))
        self.assertEqual(len(calls), 2)          # known to be too big: never loaded whole

    def test_a_damaged_file_raises_as_before(self):
        path = self.tmp / "bc.fastq"
        path.write_text("@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\n")      # truncated last record
        with self.assertRaises(fastq.FastqFormatError):
            list(fastq.iter_records(path))
        with fastq.shared_reads(self.tmp):
            seen = []
            with self.assertRaises(fastq.FastqFormatError):
                for rec in fastq.iter_records(path):
                    seen.append(rec.header)
            self.assertEqual(seen, ["@r1"])                    # what came before the damage

    def test_only_the_folder_is_shared_and_only_inside_the_block(self):
        inside = _write(self.tmp / "bc.fastq", self.reads)
        other = self.tmp / "other"
        other.mkdir()
        outside = _write(other / "bc.fastq", self.reads)
        calls, patch = self._count_parses()
        with patch:
            with fastq.shared_reads(self.tmp):
                for _ in range(2):
                    list(fastq.iter_records(inside))
                    list(fastq.iter_records(outside))
                self.assertIsNotNone(fastq.shared_records(inside))
                self.assertIsNone(fastq.shared_records(outside))
                with fastq.shared_reads(other):                 # a second plasmid's own run
                    list(fastq.iter_records(outside))
                    list(fastq.iter_records(outside))
                list(fastq.iter_records(inside))                 # still held
            self.assertIsNone(fastq.shared_records(inside))
            list(fastq.iter_records(inside))
        self.assertEqual([c.parent for c in calls].count(self.tmp), 2)
        self.assertEqual([c.parent for c in calls].count(other), 3)
        self.assertEqual(fastq._SHARED_DIRS, {})


class TestPipelineSharesTheTrimmedReads(unittest.TestCase):
    def test_run_barcode_reads_the_trimmed_reads_inside_shared_reads(self):
        import inspect

        from validation_engine import pipeline
        src = inspect.getsource(pipeline.run_barcode)
        self.assertIn('held.enter_context(shared_reads(d("trim")))', src)
        # after trim has written them, before the first stage that reads them
        self.assertLess(src.index("trim(trim_input)"), src.index("shared_reads(d(\"trim\"))"))
        self.assertLess(src.index("shared_reads(d(\"trim\"))"), src.index("control_step.run"))


if __name__ == "__main__":
    unittest.main()

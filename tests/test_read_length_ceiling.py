"""A read longer than fastq.MAX_READ_BASES is skipped and counted, never loaded whole.

iter_records read each line with an unbounded readline(), and the stats step then built a
float64 array of the quality string: about 17 bytes of worker RAM per base, so a single
gigabase "read" in an upload ran the worker out of memory. Lines are now read at most the
ceiling long, an over-long record is passed over in pieces (still checked like any other),
and the stats step reports how many it skipped.

Nothing may change for real reads: a frozen copy of the old reader below is the reference,
and every read under the ceiling must come out of the new one exactly as it did.

Run:  python -m unittest tests.test_read_length_ceiling -v
"""

from __future__ import annotations

import gzip
import os
import random
import tracemalloc
import unittest
from pathlib import Path
from unittest import mock

from tests._support import temp_dir
from validation_engine import fastq
from validation_engine.fastq import FastqFormatError, FastqRecord, iter_records, open_text
from validation_engine.steps import stats as stats_step

_EXAMPLES = Path(__file__).resolve().parents[1] / "plasvalidate" / "example_data"


def _old_iter_records(path):
    """iter_records as it was before the ceiling (1.0.2), the reference for normal reads."""
    with open_text(path, "rt") as fh:
        while True:
            header = fh.readline()
            if not header:
                return
            if not header.strip():
                continue
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            if not qual:
                raise FastqFormatError(f"Truncated FASTQ record at end of {path}")
            header = header.rstrip("\n")
            seq = seq.rstrip("\n")
            plus = plus.rstrip("\n")
            qual = qual.rstrip("\n")
            if not header.startswith("@"):
                raise FastqFormatError(f"Malformed FASTQ header in {path}: {header[:40]!r}")
            if not plus.startswith("+"):
                raise FastqFormatError(f"Malformed FASTQ separator in {path}: {plus[:40]!r}")
            if len(seq) != len(qual):
                raise FastqFormatError(
                    f"Sequence/quality length mismatch in {path} for {header[:40]!r}")
            yield FastqRecord(header, seq, plus, qual)


def _outcome(reader, path):
    """(records, error) from reading *path* to the end with *reader*."""
    got = []
    try:
        for rec in reader(path):
            got.append(rec)
    except FastqFormatError as exc:
        return got, (type(exc).__name__, str(exc))
    return got, None


def _record(name: str, n: int, rnd: random.Random) -> str:
    seq = "".join(rnd.choice("ACGT") for _ in range(n))
    qual = "".join(chr(33 + rnd.randrange(42)) for _ in range(n))
    return f"@{name} runid=x\n{seq}\n+\n{qual}\n"


class _Ceiling(unittest.TestCase):
    LIMIT = 1000

    def setUp(self):
        self.dir = temp_dir(self)
        patcher = mock.patch.object(fastq, "MAX_READ_BASES", self.LIMIT)
        patcher.start()
        self.addCleanup(patcher.stop)

    def write(self, text: str, name: str = "r.fastq") -> Path:
        p = self.dir / name
        if name.endswith(".gz"):
            p.write_bytes(gzip.compress(text.encode()))
        else:
            p.write_bytes(text.encode())
        return p


class SameAsBeforeUnderTheCeilingTest(_Ceiling):
    """Every file whose lines are all within the ceiling reads exactly as before: the same
    records, and the same error at the same place for a damaged one."""

    def test_random_files_read_as_before(self):
        rnd = random.Random(20261013)
        pieces = [
            lambda i: _record(f"r{i}", rnd.randrange(0, self.LIMIT + 1), rnd),
            lambda i: _record(f"r{i}", self.LIMIT, rnd),              # exactly at the ceiling
            lambda i: "\n",                                            # a stray blank line
            lambda i: "   \n",
            lambda i: _record(f"r{i}", 5, rnd).replace("\n", "\r\n"),  # Windows line ends
            lambda i: _record(f"r{i}", 7, rnd).replace("+\n", "+r\n"),
            lambda i: _record(f"r{i}", 9, rnd).replace("@", "X", 1),   # bad header
            lambda i: _record(f"r{i}", 9, rnd).replace("\n+\n", "\n-\n"),  # bad separator
            lambda i: _record(f"r{i}", 9, rnd)[:-3] + "\n",            # seq/qual mismatch
        ]
        for case in range(300):
            text = "".join(rnd.choice(pieces)(i) for i in range(rnd.randrange(1, 8)))
            cut = rnd.random()
            if cut < 0.15:
                text = text.rstrip("\n")                               # no final newline
            elif cut < 0.3:
                text = text[: rnd.randrange(len(text) + 1)]            # cut off anywhere
            if any(len(line) > self.LIMIT for line in text.splitlines()):
                continue
            for name in ("r.fastq", "r.fastq.gz"):
                path = self.write(text, name)
                with self.subTest(case=case, name=name):
                    self.assertEqual(_outcome(iter_records, path), _outcome(_old_iter_records, path))

    def test_the_bundled_example_reads_are_read_as_before(self):
        with mock.patch.object(fastq, "MAX_READ_BASES", 1_000_000):
            for path in sorted(_EXAMPLES.rglob("*.fastq.gz")):
                with self.subTest(path=path.name):
                    old, new = _outcome(_old_iter_records, path), _outcome(iter_records, path)
                    self.assertIsNone(new[1])
                    self.assertEqual(new, old)
                    self.assertLess(max(r.length for r in new[0]), fastq.MAX_READ_BASES)


class OverLongReadTest(_Ceiling):
    def test_a_read_at_the_ceiling_is_kept_and_one_past_it_is_skipped_and_counted(self):
        rnd = random.Random(1)
        text = (_record("a", 50, rnd) + _record("at", self.LIMIT, rnd)
                + _record("past", self.LIMIT + 1, rnd) + _record("huge", 25 * self.LIMIT, rnd)
                + _record("b", 60, rnd))
        too_long: list[int] = []
        got = [r.header.split()[0] for r in iter_records(self.write(text), too_long=too_long)]
        self.assertEqual(got, ["@a", "@at", "@b"])
        self.assertEqual(too_long, [self.LIMIT + 1, 25 * self.LIMIT])

    def test_the_rest_of_a_long_line_is_skipped_in_pieces(self):
        rnd = random.Random(2)
        text = _record("a", 10, rnd) + _record("long", 10 * self.LIMIT + 7, rnd) + _record("b", 10, rnd)
        for name in ("r.fastq", "r.fastq.gz"):
            with self.subTest(name=name), mock.patch.object(fastq, "_SKIP_PIECE", 333):
                too_long: list[int] = []
                got = [r.header.split()[0] for r in iter_records(self.write(text, name), too_long=too_long)]
                self.assertEqual(got, ["@a", "@b"])
                self.assertEqual(too_long, [10 * self.LIMIT + 7])

    def test_a_long_last_read_without_a_final_newline(self):
        rnd = random.Random(3)
        text = _record("a", 10, rnd) + _record("long", 3 * self.LIMIT, rnd).rstrip("\n")
        too_long: list[int] = []
        self.assertEqual(len(list(iter_records(self.write(text), too_long=too_long))), 1)
        self.assertEqual(too_long, [3 * self.LIMIT])

    def test_a_long_header_or_separator_skips_the_record(self):
        rnd = random.Random(4)
        long_header = _record("h" * (2 * self.LIMIT), 20, rnd)
        long_plus = _record("p", 20, rnd).replace("\n+\n", "\n+" + "x" * (2 * self.LIMIT) + "\n")
        text = _record("a", 10, rnd) + long_header + long_plus + _record("b", 10, rnd)
        too_long: list[int] = []
        got = [r.header.split()[0] for r in iter_records(self.write(text), too_long=too_long)]
        self.assertEqual(got, ["@a", "@b"])
        self.assertEqual(too_long, [20, 20])

    def test_a_long_record_is_still_checked(self):
        rnd = random.Random(5)
        n = 3 * self.LIMIT
        good = _record("long", n, rnd)
        seq_line = good.split("\n")[1]
        cases = {
            "mismatch": (good.replace(seq_line, seq_line + "A"), "length mismatch"),
            "header": (good.replace("@", "X", 1), "Malformed FASTQ header"),
            "separator": (good.replace("\n+\n", "\n-\n"), "Malformed FASTQ separator"),
            "truncated": ("\n".join(good.split("\n")[:2]) + "\n", "Truncated"),
        }
        for label, (text, words) in cases.items():
            with self.subTest(label):
                with self.assertRaises(FastqFormatError) as ctx:
                    list(iter_records(self.write(text), too_long=[]))
                self.assertIn(words, str(ctx.exception))

    def test_a_long_read_is_never_held_whole(self):
        rnd = random.Random(6)
        n = 4 * 1024 * 1024
        path = self.dir / "big.fastq"
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(_record("a", 10, rnd))
            fh.write("@big\n" + "A" * n + "\n+\n" + "I" * n + "\n")
            fh.write(_record("b", 10, rnd))
        # memory follows the piece size, whatever the read's length (the old reader held the
        # line, then a stripped copy of it: about twice the read)
        tracemalloc.start()
        try:
            with mock.patch.object(fastq, "_SKIP_PIECE", 64 * 1024):
                too_long: list[int] = []
                kept = list(iter_records(path, too_long=too_long))
            _cur, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        self.assertEqual((len(kept), too_long), (2, [n]))
        self.assertLess(peak, n // 8, f"peak {peak:,} bytes while skipping a {n:,}-base read")

    def test_without_a_list_the_skips_are_logged(self):
        rnd = random.Random(7)
        path = self.write(_record("a", 10, rnd) + _record("long", 2 * self.LIMIT, rnd))
        with self.assertLogs("validation_engine.fastq", "WARNING") as logs:
            self.assertEqual(len(list(iter_records(path))), 1)
        self.assertIn("skipped 1 read(s) longer than 1,000 bases", logs.output[0])
        with self.assertNoLogs("validation_engine.fastq", "WARNING"):
            list(iter_records(path, too_long=[]))


class StatsStepTest(_Ceiling):
    """The stats step (trim, the first pass over the reads) leaves over-long reads out of its
    output and its counts, and says how many there were."""

    def _run(self, text: str, sub: str):
        d = self.dir / sub
        (d / "in").mkdir(parents=True)
        (d / "in" / "barcode01.fastq").write_text(text, encoding="utf-8")
        with self.assertNoLogs("validation_engine.fastq", "WARNING"):
            (res,) = stats_step.run(d / "in", d / "out", compress=False, min_quality=0)
        return res, {p.name: p.read_bytes() for p in sorted((d / "out").iterdir())}

    def test_outputs_are_those_of_the_file_without_the_long_read(self):
        rnd = random.Random(8)
        normal = [_record(f"r{i}", rnd.randrange(100, 900), rnd) for i in range(40)]
        long = _record("long", 5 * self.LIMIT, rnd)
        res_without, out_without = self._run("".join(normal), "without")
        with self.assertLogs("validation_engine.steps.stats", "WARNING") as logs:
            res_with, out_with = self._run("".join(normal[:20] + [long] + normal[20:]), "with")
        self.assertEqual(out_with, out_without)            # reads, stats.tsv, length_hist.tsv
        self.assertEqual((res_with.reads_too_long, res_without.reads_too_long), (1, 0))
        self.assertEqual(res_with.reads_in, 40)
        self.assertIn("skipped 1 read(s) longer than 1,000 bases (the longest 5,000", logs.output[0])


class SettingTest(unittest.TestCase):
    def test_the_environment_variable(self):
        for raw, want in (("", 1_000_000), ("abc", 1_000_000), ("0", 1_000_000),
                          ("-5", 1_000_000), ("2500000", 2_500_000)):
            with self.subTest(raw=raw), mock.patch.dict(os.environ,
                                                        {"PLASVALIDATE_MAX_READ_BASES": raw}):
                self.assertEqual(fastq._max_read_bases(), want)

    def test_the_default_is_far_above_a_plasmid_read(self):
        if "PLASVALIDATE_MAX_READ_BASES" not in os.environ:
            self.assertEqual(fastq.MAX_READ_BASES, 1_000_000)


if __name__ == "__main__":
    unittest.main()

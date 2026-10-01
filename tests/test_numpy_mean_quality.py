"""A read's mean quality is computed with numpy, by one function every step shares.

The trim step averaged each read's per-base error probabilities in pure Python. numpy does
the same table lookup in one pass, about twice as fast, and adds the probabilities up with a
cumulative sum: that runs left to right like the old loop, so the result is the same float to
the last bit (a pairwise sum, as ``.mean()`` does, differs by about 1e-14). Every mean
quality and mean error probability goes through this one function, so no two steps can
disagree about a read sitting on a threshold.

Run:  python -m unittest tests.test_numpy_mean_quality -v
"""

from __future__ import annotations

import ast
import gzip
import math
import random
import unittest
from pathlib import Path

import numpy as np

from tests._support import temp_dir
from validation_engine.fastq import FastqRecord, iter_records, mean_error_prob, mean_quality
from validation_engine.steps import stats

ROOT = Path(__file__).resolve().parents[1]
SAMPLE = ROOT / "plasvalidate" / "example_data" / "sample" / "barcode01.sample.fastq.gz"

# The pure-Python version this replaced, kept here as the reference. Its sum() is written
# out as the left-to-right loop Python 3.10 and 3.11 run (3.12's sum() compensates).
_PY_TABLE = [10.0 ** (-(o - 33) / 10.0) if o >= 33 else 1.0 for o in range(256)]


def py_mean_error_prob(qual: str) -> float:
    if not qual:
        return 1.0
    data = qual.encode("ascii", "replace")
    total = 0.0
    for b in data:
        total += _PY_TABLE[b]
    return total / len(data)


def py_mean_quality(qual: str) -> float:
    p = py_mean_error_prob(qual)
    return -10.0 * math.log10(p) if p > 0 else 0.0


def _random_quals(n: int = 300, seed: int = 7) -> list[str]:
    rng = random.Random(seed)
    return ["".join(chr(rng.randint(33, 126)) for _ in range(rng.randint(1, 20000)))
            for _ in range(n)]


def _real_quals() -> list[str]:
    with gzip.open(SAMPLE, "rt", encoding="utf-8") as fh:
        return [line.rstrip("\n") for k, line in enumerate(fh) if k % 4 == 3]


def _pairwise_differs(quals) -> str | None:
    """A quality string on which numpy's pairwise mean and the left-to-right sum give
    different floats: the case a pairwise implementation would get wrong."""
    table = np.array(_PY_TABLE)
    for q in quals:
        if float(table[np.frombuffer(q.encode(), np.uint8)].mean()) != py_mean_error_prob(q):
            return q
    return None


class TestSameAsThePythonSum(unittest.TestCase):
    def test_real_reads_bit_for_bit(self):
        quals = _real_quals()
        self.assertGreater(len(quals), 100)
        for q in quals:
            self.assertEqual(mean_error_prob(q), py_mean_error_prob(q))
            self.assertEqual(mean_quality(q), py_mean_quality(q))

    def test_random_quality_strings_bit_for_bit(self):
        for q in _random_quals():
            self.assertEqual(mean_error_prob(q), py_mean_error_prob(q))
            self.assertEqual(mean_quality(q), py_mean_quality(q))

    def test_within_1e_12_of_the_builtin_sum(self):
        # sum() itself, whatever this Python's summation order
        for q in _real_quals()[:300] + _random_quals(50):
            data = q.encode("ascii", "replace")
            ref = sum(_PY_TABLE[b] for b in data) / len(data)
            self.assertAlmostEqual(mean_error_prob(q), ref, delta=1e-12)
            self.assertAlmostEqual(mean_quality(q), -10.0 * math.log10(ref), delta=1e-12)

    def test_where_a_pairwise_sum_would_differ(self):
        q = _pairwise_differs(_real_quals() + _random_quals())
        self.assertIsNotNone(q, "expected a string where pairwise and left-to-right differ")
        self.assertEqual(mean_error_prob(q), py_mean_error_prob(q))

    def test_empty_quality(self):
        self.assertEqual(mean_error_prob(""), 1.0)
        self.assertEqual(mean_quality(""), 0.0)

    def test_every_byte_value(self):
        # below '!' counts as error 1.0, and a non-ASCII character becomes '?' (Phred 30)
        for o in range(0, 128):
            self.assertEqual(mean_error_prob(chr(o)), py_mean_error_prob(chr(o)))
        self.assertEqual(mean_error_prob("IéI"), py_mean_error_prob("IéI"))

    def test_returns_a_python_float(self):
        self.assertIs(type(mean_error_prob("II5")), float)
        self.assertIs(type(mean_quality("II5")), float)


class TestOneFunction(unittest.TestCase):
    def test_the_lookup_table_is_numpy(self):
        from validation_engine import fastq
        self.assertIsInstance(fastq._ERROR_PROB, np.ndarray)
        self.assertEqual(fastq._ERROR_PROB.dtype, np.float64)
        self.assertEqual(fastq._ERROR_PROB.tolist(), _PY_TABLE)

    def test_no_other_module_computes_a_mean_quality(self):
        # error probabilities from Phred (10 ** (-q / 10)) are computed in fastq.py only
        found = []
        for package in ("validation_engine", "plasvalidate"):
            for f in sorted((ROOT / package).rglob("*.py")):
                if f == ROOT / "validation_engine" / "fastq.py":
                    continue
                for node in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
                    if (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow)
                            and isinstance(node.left, ast.Constant)
                            and node.left.value in (10, 10.0)
                            and isinstance(node.right, (ast.BinOp, ast.UnaryOp))):
                        found.append(f"{f.relative_to(ROOT)}:{node.lineno}")
                    if isinstance(node, ast.Name) and node.id == "_ERROR_PROB":
                        found.append(f"{f.relative_to(ROOT)}:{node.lineno} _ERROR_PROB")
        self.assertEqual(found, [])


class TestOnTheThreshold(unittest.TestCase):
    """A read whose mean quality is exactly the trim threshold is kept, by every route."""

    def setUp(self):
        self.tmp = temp_dir(self)
        # a real read on which a pairwise sum would give a different value, so a route
        # computing it another way could land on the other side of the threshold
        self.qual = _pairwise_differs(_real_quals())
        self.assertIsNotNone(self.qual)
        self.q = mean_quality(self.qual)
        self.rec = FastqRecord("@edge", "A" * len(self.qual), "+", self.qual)
        self.inp = self.tmp / "in" / "bc01.fastq"
        self.inp.parent.mkdir()
        self.inp.write_text(f"{self.rec.header}\n{self.rec.seq}\n+\n{self.qual}\n"
                            "@low\nACGT\n+\n!!!!\n", encoding="utf-8")

    def test_the_record_property_is_the_same_value(self):
        self.assertEqual(self.rec.mean_quality, self.q)
        read, _low = list(iter_records(self.inp))
        self.assertEqual(read.mean_quality, self.q)
        self.assertEqual(self.q, py_mean_quality(self.qual))

    def test_trim_keeps_a_read_on_the_threshold(self):
        res = stats.stats_barcode("bc01", self.inp, self.tmp / "out.fastq", min_quality=self.q)
        self.assertEqual(res.reads_out, 1)
        self.assertEqual(res.sum_q_out, self.q)
        self.assertEqual([r.header for r in iter_records(self.tmp / "out.fastq")], ["@edge"])

    def test_trim_drops_it_just_above_the_threshold(self):
        res = stats.stats_barcode("bc01", self.inp, self.tmp / "out.fastq",
                                  min_quality=math.nextafter(self.q, math.inf))
        self.assertEqual(res.reads_out, 0)

    def test_the_parallel_trim_agrees(self):
        # the multi-barcode route runs the same function in worker processes
        (self.inp.parent / "bc02.fastq").write_bytes(self.inp.read_bytes())
        results = stats.run(self.inp.parent, self.tmp / "trim", processes=2,
                            min_quality=self.q, compress=False)
        self.assertEqual([(r.barcode, r.reads_out, r.sum_q_out) for r in results],
                         [("bc01", 1, self.q), ("bc02", 1, self.q)])


if __name__ == "__main__":
    unittest.main()

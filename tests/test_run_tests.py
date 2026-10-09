"""The parallel test runner reads each module's result correctly and schedules the slowest first.

Run:  python -m unittest tests.test_run_tests -v
"""

from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path

_SPEC = importlib.util.spec_from_file_location(
    "run_tests", Path(__file__).resolve().parents[1] / "scripts" / "run_tests.py")
R = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(R)


class TestParse(unittest.TestCase):
    def test_ok(self):
        self.assertEqual(R.parse("....\n-----\nRan 4 tests in 0.1s\n\nOK\n"), (4, True, 0))

    def test_ok_with_skips(self):
        self.assertEqual(R.parse("Ran 9 tests in 1.0s\n\nOK (skipped=2)\n"), (9, True, 2))

    def test_failed(self):
        self.assertEqual(R.parse("Ran 5 tests in 1s\n\nFAILED (failures=1, errors=2)\n"),
                         (5, False, 0))

    def test_a_crash_before_any_test_is_a_failure(self):
        self.assertEqual(R.parse("Traceback (most recent call last):\nImportError: x\n"),
                         (0, False, 0))


class TestSchedule(unittest.TestCase):
    def test_slowest_first_with_unknown_modules_estimated_from_size(self):
        sizes = {"a": 100, "b": 5000, "c": 300}
        order = R.order(list(sizes), {"a": 30.0, "c": 2.0}, size=lambda m: sizes[m])
        self.assertEqual(order, ["a", "b", "c"])     # b: no timing yet, 5 kB ~ 2.5 s


class TestSplit(unittest.TestCase):
    def test_a_module_that_was_slow_runs_as_separate_tests(self):
        got = R.units(["m.fast", "m.slow"], {"m.fast": 2.0, "m.slow": 45.0},
                      tests_in=lambda m: [f"{m}.C.test_a", f"{m}.C.test_b"])
        self.assertEqual(got, ["m.fast", "m.slow.C.test_a", "m.slow.C.test_b"])

    def test_the_tests_of_a_module_are_found_from_its_source(self):
        ids = R.tests_in("tests.test_run_tests")
        self.assertIn("tests.test_run_tests.TestSplit."
                      "test_a_module_that_was_slow_runs_as_separate_tests", ids)
        self.assertNotIn("tests.test_run_tests.TestParse.parse", ids)

    def test_inherited_tests_are_found_too(self):
        # A class that only inherits its tests has no test methods in its own source; a source
        # scan missed them (2,235 tests run instead of 2,243 when test_portal_hardening split).
        ids = R.tests_in("tests.test_run_tests")
        self.assertIn("tests.test_run_tests.TestSplitAgain."
                      "test_a_module_that_was_slow_runs_as_separate_tests", ids)

    def test_finds_exactly_what_unittest_runs(self):
        ids = R.tests_in("tests.test_run_tests")
        suite = unittest.defaultTestLoader.loadTestsFromName("tests.test_run_tests")
        self.assertEqual(sorted(ids), sorted(t.id() for t in _flatten(suite)))


class TestSplitAgain(TestSplit):
    """Inherits every TestSplit test, as BadIdTest does HugeIdTest's."""


def _flatten(suite):
    for t in suite:
        if isinstance(t, unittest.TestSuite):
            yield from _flatten(t)
        else:
            yield t


if __name__ == "__main__":
    unittest.main()

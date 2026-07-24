"""Unit tests for the fine-grained step-timing recorder (validation_engine/timing.py).

``Recorder`` collects nested wall-clock spans in start order; each ``with rec.span(name)``
block appends a dict (name/start/end/depth) up front and closes ``end`` in a ``finally``.
The module-level ``span``/``use`` pair drives a process-local ``ContextVar`` (``_current``)
so instrumented code is a no-op unless a recorder is active. ``write`` is a best-effort
JSON dump that never raises. These tests exercise all of that with zero external tools:
the module is pure standard-library, so we drive real ``Recorder`` instances directly and
round-trip ``write`` through ``tempfile``. Where ordering matters we pin
``validation_engine.timing.time.time`` to a deterministic monotonic sequence
(``itertools.count``) so we can assert exact start/end values instead of relying on the
wall clock; the remaining span tests assert monotonic invariants (``end is not None`` and
``end >= start``).

Run:  python -m unittest tests.test_timing -v
"""

from __future__ import annotations

import itertools
import json
import os
import tempfile
import unittest
from unittest import mock

from validation_engine import timing
from validation_engine.timing import Recorder


class TestRecorderSpan(unittest.TestCase):
    def test_single_span_records_fields_and_clears_stack(self):
        rec = Recorder()
        with rec.span("stage"):
            pass
        self.assertEqual(len(rec.spans), 1)
        entry = rec.spans[0]
        self.assertEqual(entry["name"], "stage")
        self.assertEqual(entry["depth"], 0)
        self.assertIsNotNone(entry["end"])
        self.assertGreaterEqual(entry["end"], entry["start"])
        self.assertEqual(rec._stack, [])

    def test_nested_spans_increasing_depth_in_start_order(self):
        rec = Recorder()
        # Deterministic clock: successive time.time() calls yield 1.0, 2.0, 3.0, 4.0.
        # Entry order is outer.start, inner.start, then (finally, unwinding) inner.end,
        # outer.end — so the exact timestamps below are fully determined.
        with mock.patch(
            "validation_engine.timing.time.time",
            side_effect=itertools.count(1.0, 1.0),
        ):
            with rec.span("outer"):
                with rec.span("inner"):
                    pass
        self.assertEqual([s["name"] for s in rec.spans], ["outer", "inner"])
        outer, inner = rec.spans
        self.assertEqual(outer["depth"], 0)
        self.assertEqual(inner["depth"], 1)
        # Exact timestamps (tightened from isNotNone): pins start-on-entry/end-in-finally
        # ordering and directly catches an 'end = start' bug (end would equal start).
        self.assertEqual(outer["start"], 1.0)
        self.assertEqual(inner["start"], 2.0)
        self.assertEqual(inner["end"], 3.0)
        self.assertEqual(outer["end"], 4.0)
        self.assertGreater(outer["end"], outer["start"])
        self.assertGreater(inner["end"], inner["start"])
        # outer closes last, so its end timestamp is >= inner's end timestamp.
        self.assertGreaterEqual(outer["end"], inner["end"])
        self.assertEqual(rec._stack, [])

    def test_sibling_after_inner_closes_restores_intermediate_depth(self):
        # Open outer, run a child to completion, then open a second child while outer
        # is still open: pop() must restore depth to the intermediate level (1), so the
        # second sibling lands at depth 1 — not 0 (over-popped) or 2 (never popped).
        rec = Recorder()
        with rec.span("outer"):
            with rec.span("a"):
                pass
            with rec.span("b"):
                pass
        self.assertEqual([s["name"] for s in rec.spans], ["outer", "a", "b"])
        self.assertEqual([s["depth"] for s in rec.spans], [0, 1, 1])
        for s in rec.spans:
            self.assertIsNotNone(s["end"])
            self.assertGreaterEqual(s["end"], s["start"])
        self.assertEqual(rec._stack, [])

    def test_sequential_sibling_spans_are_flat(self):
        rec = Recorder()
        with rec.span("first"):
            pass
        with rec.span("second"):
            pass
        self.assertEqual([s["name"] for s in rec.spans], ["first", "second"])
        self.assertEqual([s["depth"] for s in rec.spans], [0, 0])
        for s in rec.spans:
            self.assertIsNotNone(s["end"])
            self.assertGreaterEqual(s["end"], s["start"])
        self.assertEqual(rec._stack, [])

    def test_end_set_and_stack_popped_on_exception(self):
        rec = Recorder()
        with self.assertRaises(ValueError):
            with rec.span("boom"):
                raise ValueError("kaboom")
        self.assertEqual(len(rec.spans), 1)
        self.assertEqual(rec.spans[0]["name"], "boom")
        # finally ran: end recorded despite the exception.
        self.assertIsNotNone(rec.spans[0]["end"])
        self.assertGreaterEqual(rec.spans[0]["end"], rec.spans[0]["start"])
        # index was popped: no leaked stack frame.
        self.assertEqual(rec._stack, [])


class TestModuleContext(unittest.TestCase):
    def setUp(self):
        # Guard: every test in this class must start with no active recorder.
        self.assertIsNone(timing._current.get())

    def tearDown(self):
        # And leave none behind for the next test.
        self.assertIsNone(timing._current.get())

    def test_module_span_is_noop_without_active_recorder(self):
        self.assertIsNone(timing._current.get())
        # A recorder that exists but was never activated via use() must be left wholly
        # untouched: the no-op branch (rec is None) must not reach into any recorder.
        rec = Recorder()
        with timing.span("x"):
            pass
        self.assertIsNone(timing._current.get())
        self.assertEqual(rec.spans, [])
        self.assertEqual(rec._stack, [])

    def test_use_activates_then_resets(self):
        rec = Recorder()
        with timing.use(rec) as active:
            self.assertIs(active, rec)
            self.assertIs(timing._current.get(), rec)
            with timing.span("y"):
                pass
        # token was reset on exit.
        self.assertIsNone(timing._current.get())
        self.assertEqual([s["name"] for s in rec.spans], ["y"])
        self.assertEqual(rec.spans[0]["depth"], 0)
        self.assertIsNotNone(rec.spans[0]["end"])

    def test_nested_use_restores_previous_recorder(self):
        outer_rec = Recorder()
        inner_rec = Recorder()
        with timing.use(outer_rec):
            self.assertIs(timing._current.get(), outer_rec)
            with timing.use(inner_rec):
                self.assertIs(timing._current.get(), inner_rec)
                with timing.span("deep"):
                    pass
            # inner use() exited: previous (outer) recorder restored.
            self.assertIs(timing._current.get(), outer_rec)
            with timing.span("shallow"):
                pass
        self.assertIsNone(timing._current.get())
        # Each span landed on the recorder active at the time.
        self.assertEqual([s["name"] for s in inner_rec.spans], ["deep"])
        self.assertEqual([s["name"] for s in outer_rec.spans], ["shallow"])


class TestWrite(unittest.TestCase):
    def test_write_none_creates_no_file_and_returns_none(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, timing.TIMINGS_FILENAME)
            result = timing.write(None, path)
            self.assertIsNone(result)
            self.assertFalse(os.path.exists(path))

    def test_write_roundtrips_recorded_spans(self):
        rec = Recorder()
        with rec.span("outer"):
            with rec.span("inner"):
                pass
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, timing.TIMINGS_FILENAME)
            result = timing.write(rec, path)
            self.assertIsNone(result)
            self.assertTrue(os.path.exists(path))
            with open(path, encoding="utf-8") as fh:
                data = json.load(fh)
        self.assertEqual(set(data), {"spans", "captured"})
        self.assertIsInstance(data["captured"], float)
        self.assertEqual([s["name"] for s in data["spans"]], ["outer", "inner"])
        self.assertEqual([s["depth"] for s in data["spans"]], [0, 1])
        for s in data["spans"]:
            self.assertIsNotNone(s["end"])
            self.assertGreaterEqual(s["end"], s["start"])

    def test_write_uses_expected_filename_constant(self):
        self.assertEqual(timing.TIMINGS_FILENAME, "_timings.json")
        # Verify the constant through real behavior, not just as a literal: build the
        # output path from it, write, and confirm the file that appears in the directory
        # is exactly that one basename and nothing else.
        rec = Recorder()
        with rec.span("stage"):
            pass
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, timing.TIMINGS_FILENAME)
            timing.write(rec, path)
            self.assertTrue(os.path.exists(path))
            self.assertEqual(os.listdir(d), [timing.TIMINGS_FILENAME])
            self.assertEqual(os.path.basename(path), timing.TIMINGS_FILENAME)

    def test_write_swallows_errors_on_unwritable_path(self):
        rec = Recorder()
        with rec.span("stage"):
            pass
        with tempfile.TemporaryDirectory() as d:
            # Parent directory does not exist -> open() raises, write() must swallow it.
            bad_path = os.path.join(d, "nope", "does", "not", "exist.json")
            result = timing.write(rec, bad_path)
            self.assertIsNone(result)
            self.assertFalse(os.path.exists(bad_path))

            # Path is a directory -> open(..., "w") raises IsADirectoryError, also swallowed.
            dir_path = os.path.join(d, "iam_a_dir")
            os.mkdir(dir_path)
            self.assertIsNone(timing.write(rec, dir_path))


if __name__ == "__main__":
    unittest.main(verbosity=2)

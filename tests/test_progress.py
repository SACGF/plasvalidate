"""Unit tests for the inline CLI progress renderer (validation_engine/progress.py).

BarcodeProgress writes an updating single line per barcode to an injected stream.
The stream is the only I/O seam: constructing BarcodeProgress(stream=io.StringIO(),
enabled=...) and reading stream.getvalue() lets us assert the exact rendered bytes
without a TTY, subprocess, or any external tool. `enabled` is explicitly overridable
so the isatty() dependency is bypassed; `_count` is a pure staticmethod; and
complete() takes an elapsed-seconds argument, so parallel-mode output is fully
deterministic. finish() reads the wall clock, so its timing digits are
nondeterministic and only the surrounding structure is asserted.

Run:  python -m unittest tests.test_progress -v
"""

from __future__ import annotations

import io
import re
import unittest

from validation_engine.progress import BarcodeProgress


class TestCount(unittest.TestCase):
    """_count is a pure staticmethod: ' n/n' for n>0, '' otherwise."""

    def test_count_positive(self):
        self.assertEqual(BarcodeProgress._count(5), " 5/5")
        self.assertEqual(BarcodeProgress._count(1), " 1/1")

    def test_count_zero_is_empty(self):
        # Steps without sub-units render no count segment at all.
        self.assertEqual(BarcodeProgress._count(0), "")

    def test_count_negative_is_empty(self):
        # Guard branch: only strictly-positive counts produce a segment.
        self.assertEqual(BarcodeProgress._count(-3), "")


class TestEnabledInference(unittest.TestCase):
    """enabled defaults to stream.isatty(); a StringIO is never a TTY."""

    def test_non_tty_stream_disables_by_default(self):
        p = BarcodeProgress(io.StringIO())
        self.assertFalse(p.enabled)

    def test_explicit_enabled_overrides_isatty(self):
        p = BarcodeProgress(io.StringIO(), enabled=True)
        self.assertTrue(p.enabled)

    def test_explicit_disabled_overrides(self):
        p = BarcodeProgress(io.StringIO(), enabled=False)
        self.assertFalse(p.enabled)


class TestInplaceRender(unittest.TestCase):
    """enabled=True animates in place; enabled=False suppresses it entirely."""

    def test_enabled_renders_carriage_returns(self):
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=True)
        p.start("bc01", 5)
        p.update(2)
        out = stream.getvalue()
        # start(...) renders the 0/5 frame, update(2) renders the 2/5 frame,
        # each prefixed with '\r' to overwrite the previous frame in place.
        self.assertEqual(out, "\rConcatenating bc01 0/5...\rConcatenating bc01 2/5...")
        self.assertIn("\rConcatenating bc01 0/5...", out)
        self.assertIn("\rConcatenating bc01 2/5...", out)

    def test_disabled_suppresses_animation(self):
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=False)
        p.start("bc01", 5)
        p.update(2)
        # _render_inplace returns early when not enabled -> nothing written.
        self.assertEqual(stream.getvalue(), "")

    def test_enabled_zero_total_omits_count_in_frame(self):
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=True)
        # total==0 -> the live frame's `self._total > 0` branch is false, so no
        # count segment is rendered: the label flows straight into '...'.
        p.start("setup", 0)
        self.assertEqual(stream.getvalue(), "\rConcatenating setup...")
        # Guard against a regression that emitted ' 0/0' in the live frame.
        self.assertNotIn("/", stream.getvalue())


class TestFinish(unittest.TestCase):
    """finish() commits a timed line; timing digits vary so assert structure."""

    def test_finish_enabled_overwrites_then_commits(self):
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=True)
        p.start("bc01", 5)
        p.finish()
        out = stream.getvalue()
        # Enabled: the animation frame came first, then the '\r'-prefixed final
        # line, so the whole stream begins with '\r' and ends with the timed tail.
        self.assertTrue(out.startswith("\r"))
        self.assertIn("Concatenating bc01 5/5", out)
        self.assertIn("[", out)
        self.assertTrue(out.endswith("s]\n"))
        # The committed final line carries its own leading '\r'.
        self.assertIn("\rConcatenating bc01 5/5... [", out)

    def test_finish_disabled_custom_verb_no_carriage_return(self):
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=False, verb_ing="Assembling")
        p.start("bc01", 3)
        p.finish()
        out = stream.getvalue()
        # Disabled: no in-place frames and no leading '\r' -- just the final line.
        self.assertFalse(out.startswith("\r"))
        self.assertTrue(out.startswith("Assembling bc01 3/3... ["))
        self.assertTrue(out.endswith("s]\n"))
        # Exactly one line is emitted.
        self.assertEqual(out.count("\n"), 1)
        # Full structure, with the varying seconds masked out.
        self.assertRegex(out, r"^Assembling bc01 3/3\.\.\. \[\d+\.\d{2}s\]\n$")

    def test_finish_zero_total_has_no_count_segment(self):
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=False)
        p.start("setup", 0)
        p.finish()
        out = stream.getvalue()
        # _count(0) == '' so no ' n/n' appears; label flows straight into '...'.
        self.assertTrue(out.startswith("Concatenating setup... ["))
        self.assertTrue(out.endswith("s]\n"))
        self.assertNotIn("/", out)
        self.assertRegex(out, r"^Concatenating setup\.\.\. \[\d+\.\d{2}s\]\n$")


class TestCompleteParallel(unittest.TestCase):
    """Parallel mode: complete() takes seconds explicitly -> exact output."""

    def test_complete_with_units(self):
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=True)
        p.begin_parallel(3)
        p.complete("bc02", 4, 1.5, 2, 3)
        # Deterministic: seconds are supplied, not measured.
        self.assertEqual(stream.getvalue(), "Concatenated bc02 4/4... [1.50s]\n")

    def test_complete_zero_units_omits_count(self):
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=True)
        p.begin_parallel(3)
        p.complete("bc02", 0, 1.5, 2, 3)
        self.assertEqual(stream.getvalue(), "Concatenated bc02... [1.50s]\n")

    def test_complete_ignores_enabled_flag(self):
        # complete() writes unconditionally, so disabled streams still emit it.
        stream = io.StringIO()
        p = BarcodeProgress(stream, enabled=False, verb_ed="Polished")
        p.begin_parallel(2)
        p.complete("bc03", 7, 12.0, 1, 2)
        self.assertEqual(stream.getvalue(), "Polished bc03 7/7... [12.00s]\n")

    def test_complete_ignores_done_and_total(self):
        # done/total are accepted but do not surface in the rendered line: only
        # n_units feeds _count. Varying done/total while holding label/n_units/
        # seconds fixed must produce byte-identical output, and no '(done/total)'
        # style overall-progress segment must leak in.
        first = io.StringIO()
        p1 = BarcodeProgress(first, enabled=True)
        p1.begin_parallel(3)
        p1.complete("bc04", 4, 1.5, 2, 3)

        second = io.StringIO()
        p2 = BarcodeProgress(second, enabled=True)
        p2.begin_parallel(99)
        p2.complete("bc04", 4, 1.5, 88, 99)

        self.assertEqual(first.getvalue(), "Concatenated bc04 4/4... [1.50s]\n")
        self.assertEqual(second.getvalue(), first.getvalue())
        # The distinct done/total values (2/3 vs 88/99) never appear.
        self.assertNotIn("2/3", second.getvalue())
        self.assertNotIn("88", second.getvalue())
        self.assertNotIn("99", second.getvalue())


if __name__ == "__main__":
    unittest.main(verbosity=2)

"""Every timing span also records the CPU it used and the worker's peak memory.

The step timings in ``_timings.json`` were wall-clock only, so the profiling behind the 1.0
speed work had to be done by patching the recorder from outside. Each span now carries
``cpu_self`` (CPU seconds of the barcode's own process), ``cpu_children`` (CPU seconds of the
tools it ran and waited for) and, where Linux lets the peak be reset per span,
``rss_peak_kb`` (the process's peak resident memory during the span). None of this may ever
make a run fail.

Run:  python -m unittest tests.test_wsc_timing -v
"""

from __future__ import annotations

import os
import subprocess
import sys
import time
import unittest

from validation_engine import timing

_LINUX_PEAK = os.path.exists("/proc/self/clear_refs") and os.path.exists("/proc/self/status")


def _burn(seconds: float) -> None:
    end = time.process_time() + seconds
    x = 0
    while time.process_time() < end:
        x += 1


class TestSpanTelemetry(unittest.TestCase):
    def test_existing_fields_are_unchanged(self):
        rec = timing.Recorder()
        with timing.use(rec), timing.span("a"):
            with timing.span("b"):
                pass
        self.assertEqual([(s["name"], s["depth"]) for s in rec.spans], [("a", 0), ("b", 1)])
        for s in rec.spans:
            self.assertLessEqual(s["start"], s["end"])

    def test_own_cpu_is_recorded(self):
        rec = timing.Recorder()
        with timing.use(rec), timing.span("burn"):
            _burn(0.15)
        s = rec.spans[0]
        self.assertGreaterEqual(s["cpu_self"], 0.1)
        self.assertLess(s["cpu_children"], 0.1)

    def test_a_tools_cpu_is_recorded_as_children(self):
        rec = timing.Recorder()
        code = "import time\nend=time.process_time()+0.3\nwhile time.process_time()<end: pass"
        with timing.use(rec), timing.span("tool"):
            subprocess.run([sys.executable, "-c", code], check=True)
        self.assertGreaterEqual(rec.spans[0]["cpu_children"], 0.2)

    def test_a_parent_span_includes_its_childrens_cpu(self):
        rec = timing.Recorder()
        with timing.use(rec), timing.span("parent"):
            with timing.span("child"):
                _burn(0.1)
        parent, child = rec.spans
        self.assertGreaterEqual(parent["cpu_self"], child["cpu_self"])

    @unittest.skipUnless(_LINUX_PEAK, "per-span peak memory needs Linux /proc/self/clear_refs")
    def test_peak_memory_is_per_span(self):
        rec = timing.Recorder()
        with timing.use(rec):
            with timing.span("big"):
                blob = bytearray(80 * 1024 * 1024)
                blob[::4096] = b"x" * len(blob[::4096])       # touch every page
                del blob
            with timing.span("small"):
                pass
        big, small = rec.spans
        self.assertGreaterEqual(big["rss_peak_kb"] - big["rss_start_kb"], 60 * 1024)
        self.assertLess(small["rss_peak_kb"], big["rss_peak_kb"] - 40 * 1024)

    @unittest.skipUnless(_LINUX_PEAK, "per-span peak memory needs Linux /proc/self/clear_refs")
    def test_a_parent_keeps_the_peak_of_its_children(self):
        rec = timing.Recorder()
        with timing.use(rec), timing.span("parent"):
            with timing.span("child"):
                blob = bytearray(60 * 1024 * 1024)
                blob[::4096] = b"x" * len(blob[::4096])
                del blob
            with timing.span("later"):
                pass
        parent, child, _ = rec.spans
        self.assertGreaterEqual(parent["rss_peak_kb"], child["rss_peak_kb"])

    def test_telemetry_failures_never_break_a_span(self):
        real = timing._cpu, timing._status_kb, timing._reset_peak
        def boom(*a, **k):
            raise RuntimeError("no telemetry here")
        timing._cpu = timing._status_kb = timing._reset_peak = boom
        self.addCleanup(lambda: setattr(timing, "_cpu", real[0]) or setattr(
            timing, "_status_kb", real[1]) or setattr(timing, "_reset_peak", real[2]))
        rec = timing.Recorder()
        with timing.use(rec), timing.span("a"):
            with timing.span("b"):
                pass
        self.assertEqual([s["name"] for s in rec.spans], ["a", "b"])
        self.assertTrue(all(s["end"] is not None for s in rec.spans))
        self.assertTrue(all("cpu_self" not in s for s in rec.spans))

    def test_an_exception_inside_a_span_still_closes_it(self):
        rec = timing.Recorder()
        with self.assertRaises(ValueError):
            with timing.use(rec), timing.span("a"):
                raise ValueError("stage failed")
        self.assertIsNotNone(rec.spans[0]["end"])
        self.assertIn("cpu_self", rec.spans[0])


# A helper that burns the CPU asked of it on each line it reads, then answers.
_HELPER = ("import sys, time\n"
           "for line in sys.stdin:\n"
           "    end = time.process_time() + float(line)\n"
           "    while time.process_time() < end: pass\n"
           "    print('done', flush=True)\n")


@unittest.skipUnless(os.path.exists("/proc/self/stat"), "helper CPU is read from /proc")
class TestHelperCpu(unittest.TestCase):
    """A long-lived helper (Medaka's, pLannotate's) is not reaped inside the spans it works
    in, so RUSAGE_CHILDREN never saw its CPU: annotate and reorient read about 0 CPU-s."""

    def setUp(self):
        self.proc = subprocess.Popen([sys.executable, "-c", _HELPER], stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE, text=True)
        self.addCleanup(self._stop)
        timing.helper_started(self.proc.pid)
        self.ask(0.0)                      # its start-up, outside the spans below

    def ask(self, seconds):
        self.proc.stdin.write(f"{seconds}\n")
        self.proc.stdin.flush()
        self.assertEqual(self.proc.stdout.readline().strip(), "done")

    def _stop(self):
        if self.proc.poll() is None:
            timing.helper_ended(self.proc.pid)
            self.proc.kill()
            self.proc.wait()
        self.proc.stdin.close()
        self.proc.stdout.close()

    def test_a_helpers_cpu_is_recorded_in_the_span_it_worked_in(self):
        rec = timing.Recorder()
        with timing.use(rec):
            with timing.span("annotate"):
                self.ask(0.3)
            with timing.span("idle"):
                pass
        annotate, idle = rec.spans
        self.assertGreaterEqual(annotate["cpu_helpers"], 0.25)
        self.assertLess(annotate["cpu_helpers"], 0.6)
        self.assertLess(annotate["cpu_children"], 0.1)
        self.assertLess(idle["cpu_helpers"], 0.05)

    def test_a_helper_stopped_and_reaped_in_a_span_is_counted_once(self):
        self.ask(0.3)                      # before the span: not this span's
        rec = timing.Recorder()
        with timing.use(rec), timing.span("polish"):
            self.ask(0.2)
            timing.helper_ended(self.proc.pid)
            self.proc.kill()
            self.proc.wait()               # reaped: its whole life lands in RUSAGE_CHILDREN
        s = rec.spans[0]
        self.assertGreaterEqual(s["cpu_helpers"], 0.15)
        self.assertLess(s["cpu_helpers"], 0.45)
        self.assertLess(s["cpu_children"], 0.15)       # its 0.3 s before the span taken out
        self.assertLess(s["cpu_helpers"] + s["cpu_children"], 0.5)

    def test_a_forked_child_does_not_count_its_parents_helper(self):
        if not hasattr(os, "fork"):
            self.skipTest("needs fork")
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:                       # the child: the parent's helper works meanwhile
            try:
                rec = timing.Recorder()
                with timing.use(rec), timing.span("child"):
                    time.sleep(0.4)
                os.write(w, str(rec.spans[0].get("cpu_helpers", -1)).encode())
            finally:
                os._exit(0)
        os.close(w)
        self.ask(0.3)
        os.waitpid(pid, 0)
        got = float(os.read(r, 64).decode())
        os.close(r)
        self.assertLess(got, 0.05)


if __name__ == "__main__":
    unittest.main()

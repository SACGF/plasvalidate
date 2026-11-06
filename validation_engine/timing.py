"""Fine-grained step timing for one barcode's run — a profiling waterfall.

A ``Recorder`` collects wall-clock spans for every instrumented step (including the
per-subsample Flye/de-concat runs inside assembly, not just the major stages). Code
opts in with ``with timing.span("name"): ...`` — a no-op unless a recorder is active
for the current context, so nothing changes for un-instrumented callers or standalone
stage CLIs. ``run_barcode`` activates one recorder per barcode via ``timing.use`` and
writes the spans to ``<subtree>/_timings.json`` for the report to render.

Each span also records what the step cost, for profiling and for sizing a server:
``cpu_self`` and ``cpu_children`` (CPU seconds of this process, and of the tools it ran and
waited for), and ``rss_start_kb`` / ``rss_peak_kb`` (this process's resident memory at the
start and at its peak during the span). The peak comes from Linux's VmHWM, reset at the
start of every span, so it is only recorded where that reset works. None of this can fail a
run: any error just leaves the fields out.

``cpu_helpers`` is the CPU of the long-lived helper processes (the Medaka and pLannotate
helpers, with the tools they ran) during the span. ``cpu_children`` counts only children
reaped during the span, and a helper lives across many spans, so its work used to go
unrecorded: annotate and reorient showed about 0 CPU-s and polish missed the Medaka model's
share. A helper registers itself (:func:`helper_started`) and is read from /proc at each
span's start and end; when it is stopped (:func:`helper_ended`, between its kill and its
reaping) its last reading is banked, and the total it adds to ``cpu_children`` on being
reaped is taken back out of that field, so each helper CPU-second is counted once, under
``cpu_helpers``.

Uses a ``ContextVar`` so it's process/task-local (each barcode in the pool has its own
recorder) with zero signature churn through the stage functions.
"""

from __future__ import annotations

import contextvars
import json
import os
import threading
import time
from contextlib import contextmanager

try:                                  # Unix only; without it spans just carry no CPU fields
    import resource
except ImportError:                   # pragma: no cover - Windows
    resource = None

_current: "contextvars.ContextVar[Recorder | None]" = contextvars.ContextVar(
    "timing_recorder", default=None
)

TIMINGS_FILENAME = "_timings.json"


def _cpu() -> tuple[float, float]:
    """(CPU seconds of this process, CPU seconds of its waited-for children)."""
    own = resource.getrusage(resource.RUSAGE_SELF)
    kids = resource.getrusage(resource.RUSAGE_CHILDREN)
    return own.ru_utime + own.ru_stime, kids.ru_utime + kids.ru_stime


# Live helpers: pid -> the pid of the process that started it (a forked child must not count
# its parent's). _banked: CPU of the helpers stopped so far, all of it, and the part of it
# that was reaped (so is also in RUSAGE_CHILDREN).
_helpers: dict[int, int] = {}
_banked = [0.0, 0.0]
_lock = threading.Lock()
try:
    _TICK = float(os.sysconf("SC_CLK_TCK"))
except (AttributeError, ValueError, OSError):   # pragma: no cover - non-Linux
    _TICK = 100.0


def _proc_cpu(pid: int) -> float | None:
    """CPU seconds of process *pid* and of the children it reaped (utime, stime, cutime,
    cstime from /proc/<pid>/stat; a zombie still has them), or None when unreadable."""
    try:
        with open(f"/proc/{pid}/stat", encoding="ascii", errors="replace") as fh:
            data = fh.read()
        fields = data[data.rfind(")") + 2:].split()
        return sum(int(v) for v in fields[11:15]) / _TICK
    except (OSError, ValueError, IndexError):
        return None


def helper_started(pid: int) -> None:
    """Count long-lived helper *pid*'s CPU in the spans (``cpu_helpers``). Never raises."""
    with _lock:
        _helpers[pid] = os.getpid()


def helper_ended(pid: int, reaped: bool = True) -> None:
    """Helper *pid* has stopped (call it after the kill and before the reaping wait, while
    /proc still has its totals): bank its CPU. *reaped* False when it will not be reaped
    here, so that RUSAGE_CHILDREN will not count it. Never raises."""
    with _lock:
        if _helpers.pop(pid, None) is None:
            return
        cpu = _proc_cpu(pid)
        if cpu is not None:
            _banked[0] += cpu
            if reaped:
                _banked[1] += cpu


def _helper_cpu() -> tuple[float, float]:
    """(CPU of this process's helpers so far, live and stopped, the stopped part that was
    reaped)."""
    me = os.getpid()
    with _lock:
        live = [pid for pid, owner in _helpers.items() if owner == me]
        total, reaped = _banked
    for pid in live:
        total += _proc_cpu(pid) or 0.0
    return total, reaped


def _status_kb(key: str) -> int:
    """A kB field of /proc/self/status, e.g. "VmRSS:" or "VmHWM:"."""
    with open("/proc/self/status", encoding="ascii") as fh:
        for line in fh:
            if line.startswith(key):
                return int(line.split()[1])
    raise KeyError(key)


def _reset_peak() -> None:
    """Reset this process's peak resident memory (VmHWM) to its current size."""
    with open("/proc/self/clear_refs", "w", encoding="ascii") as fh:
        fh.write("5")


class Recorder:
    """Collects nested spans in start order."""

    def __init__(self) -> None:
        self.spans: list[dict] = []
        self._stack: list[int] = []
        self._peaks: dict[int, int] = {}     # span index -> highest peak seen while it was open

    def _open_telemetry(self, entry: dict, parents: list[int]) -> tuple | None:
        try:
            cpu = _cpu() + _helper_cpu()
        except Exception:
            cpu = None
        peak_ok = False
        try:
            # Credit the open parents with the peak so far, before the reset below clears it.
            hwm = _status_kb("VmHWM:")
            for p in parents:
                self._peaks[p] = max(self._peaks.get(p, 0), hwm)
            _reset_peak()
            entry["rss_start_kb"] = _status_kb("VmRSS:")
            peak_ok = True
        except Exception:
            entry.pop("rss_start_kb", None)
        return cpu, peak_ok

    def _close_telemetry(self, entry: dict, idx: int, opened: tuple | None) -> None:
        cpu0, peak_ok = opened if opened else (None, False)
        try:
            if cpu0 is not None:
                own, kids = _cpu()
                helpers, reaped = _helper_cpu()
                entry["cpu_self"] = round(own - cpu0[0], 3)
                entry["cpu_children"] = round(max(0.0, kids - cpu0[1] - (reaped - cpu0[3])), 3)
                entry["cpu_helpers"] = round(max(0.0, helpers - cpu0[2]), 3)
        except Exception:
            pass
        if not peak_ok:
            return
        try:
            peak = max(self._peaks.pop(idx, 0), _status_kb("VmHWM:"))
            entry["rss_peak_kb"] = peak
            for p in self._stack[:-1]:              # the parents still open
                self._peaks[p] = max(self._peaks.get(p, 0), peak)
        except Exception:
            entry.pop("rss_start_kb", None)

    @contextmanager
    def span(self, name: str):
        entry = {"name": name, "start": time.time(), "end": None, "depth": len(self._stack)}
        idx = len(self.spans)
        opened = self._open_telemetry(entry, list(self._stack))
        self.spans.append(entry)
        self._stack.append(idx)
        try:
            yield
        finally:
            entry["end"] = time.time()
            self._close_telemetry(entry, idx, opened)
            self._stack.pop()


@contextmanager
def use(recorder: "Recorder"):
    """Make *recorder* the active one for this context (and any code it calls)."""
    token = _current.set(recorder)
    try:
        yield recorder
    finally:
        _current.reset(token)


@contextmanager
def span(name: str):
    """Record a step, or a no-op if no recorder is active. Never raises."""
    rec = _current.get()
    if rec is None:
        yield
        return
    with rec.span(name):
        yield


def write(recorder: "Recorder | None", path) -> None:
    """Best-effort dump of the captured spans; a failure here never fails the run."""
    if recorder is None:
        return
    try:
        with open(str(path), "w", encoding="utf-8") as fh:
            json.dump({"spans": recorder.spans, "captured": time.time()}, fh)
    except Exception:
        pass

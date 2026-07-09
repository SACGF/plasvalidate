"""Fine-grained step timing for one barcode's run — a profiling waterfall.

A ``Recorder`` collects wall-clock spans for every instrumented step (including the
per-subsample Flye/de-concat runs inside assembly, not just the major stages). Code
opts in with ``with timing.span("name"): ...`` — a no-op unless a recorder is active
for the current context, so nothing changes for un-instrumented callers or standalone
stage CLIs. ``run_barcode`` activates one recorder per barcode via ``timing.use`` and
writes the spans to ``<subtree>/_timings.json`` for the report to render.

Uses a ``ContextVar`` so it's process/task-local (each barcode in the pool has its own
recorder) with zero signature churn through the stage functions.
"""

from __future__ import annotations

import contextvars
import json
import time
from contextlib import contextmanager

_current: "contextvars.ContextVar[Recorder | None]" = contextvars.ContextVar(
    "timing_recorder", default=None
)

TIMINGS_FILENAME = "_timings.json"


class Recorder:
    """Collects nested wall-clock spans in start order."""

    def __init__(self) -> None:
        self.spans: list[dict] = []
        self._stack: list[int] = []

    @contextmanager
    def span(self, name: str):
        entry = {"name": name, "start": time.time(), "end": None, "depth": len(self._stack)}
        idx = len(self.spans)
        self.spans.append(entry)
        self._stack.append(idx)
        try:
            yield
        finally:
            entry["end"] = time.time()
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

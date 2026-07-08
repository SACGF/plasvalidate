"""Inline, Diamond-style progress rendering for the CLI.

Renders a single line per barcode that updates in place as chunks complete::

    Concatenating barcode01 2/5...

and, on completion, is overwritten with the final timed line::

    Concatenating barcode01 5/5 [32.28s]

When the output stream is not a TTY (e.g. redirected to a file or a pipe), the
in-place animation is suppressed and only the final timed line is emitted, so
logs stay clean.
"""

from __future__ import annotations

import sys
import time
from typing import IO


class BarcodeProgress:
    """Reusable inline progress renderer, driven per barcode."""

    def __init__(
        self,
        stream: IO[str] | None = None,
        *,
        enabled: bool | None = None,
        verb_ing: str = "Concatenating",
        verb_ed: str = "Concatenated",
    ):
        self.stream = stream if stream is not None else sys.stderr
        # Animate only on a real terminal unless explicitly overridden.
        self.enabled = self.stream.isatty() if enabled is None else enabled
        self.verb_ing = verb_ing
        self.verb_ed = verb_ed
        self._label: str = ""
        self._total: int = 0
        self._start: float = 0.0

    @staticmethod
    def _count(n: int) -> str:
        """' n/n' when a unit count applies, else '' (steps without sub-units)."""
        return f" {n}/{n}" if n > 0 else ""

    def start(self, label: str, total: int) -> None:
        self._label = label
        self._total = total
        self._start = time.perf_counter()
        self._render_inplace(0)

    def update(self, done: int) -> None:
        self._render_inplace(done)

    def finish(self) -> None:
        elapsed = time.perf_counter() - self._start
        line = f"{self.verb_ing} {self._label}{self._count(self._total)}... [{elapsed:.2f}s]"
        if self.enabled:
            # Overwrite the in-place line, then commit it with a newline.
            self.stream.write("\r" + line + "\n")
        else:
            self.stream.write(line + "\n")
        self.stream.flush()

    def _render_inplace(self, done: int) -> None:
        if not self.enabled:
            return
        count = f" {done}/{self._total}" if self._total > 0 else ""
        self.stream.write(f"\r{self.verb_ing} {self._label}{count}...")
        self.stream.flush()

    # -- parallel mode -----------------------------------------------------
    # In parallel mode barcodes finish out of order, so an in-place single line
    # doesn't apply; instead one completion line is printed per barcode.

    def begin_parallel(self, total: int) -> None:
        self._total = total

    def complete(self, label: str, n_units: int, seconds: float, done: int, total: int) -> None:
        self.stream.write(
            f"{self.verb_ed} {label}{self._count(n_units)}... [{seconds:.2f}s]\n"
        )
        self.stream.flush()

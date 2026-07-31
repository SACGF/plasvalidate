"""Tiny shared TSV reader for the pipeline's stage-summary files.

Every stage-summary reader opened a tab-separated file the same way — read the first
line as the header, then split each remaining line — so the one-liner
``header = fh.readline().rstrip("\n").split("\t")`` (and the matching per-row split)
was duplicated across the engine (pipeline, qc) and the portal report generator.

``read_tsv`` is that exact parse in one place. Callers keep their own row handling
(match-by-key, key-by-first-column, column-count guard, ...) layered on top; only the
open/split boilerplate is shared, so behaviour is unchanged at every call site.
"""

from __future__ import annotations

from pathlib import Path


def read_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    """Read *path* as a TSV and return ``(header, rows)``.

    ``header`` is the first line split on tabs; ``rows`` is every subsequent line split
    the same way (trailing newline stripped, nothing else processed). Matches the
    hand-rolled parse it replaces byte-for-byte.

    The file must exist — callers guard existence themselves, because they disagree on
    what an absent file means (an empty dict, ``None``, or an empty list).
    """
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh]
    return header, rows

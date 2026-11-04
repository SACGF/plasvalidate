"""A run's primers (validation_engine.inserts): each sample's insert is found by them.

Primers belong to a run: they are uploaded on its configure screen and kept beside its sample
sheet as ``<run token>.primers.tsv`` (``Run.primers_path``). A run without its own uses the
primers stored with its reference set, when the set has any. Every pair is looked for in every
sample, as EPI2ME does (there is no sample-sheet column for them).
"""

from __future__ import annotations

import logging
import os
from pathlib import Path

from validation_engine import inserts as ins

from . import models
from .config import settings

log = logging.getLogger(__name__)

MAX_BYTES = ins.MAX_FILE_BYTES
RUN_TABLE = "inserts.tsv"            # each sample's insert rows, in its deliverables


def _set_primers(run: models.Run) -> Path | None:
    rs = run.ref_set
    for ref in (rs.references if rs is not None else []):
        if ref.primers_path and Path(ref.primers_path).is_file():
            return Path(ref.primers_path)
    return None


def for_run(run: models.Run) -> Path | None:
    """The primers file *run*'s samples are searched with, or None for none."""
    if run.primers_path and Path(run.primers_path).is_file():
        return Path(run.primers_path)
    return _set_primers(run)


def info(run: models.Run) -> dict:
    """What the configure screen says: the run's own primers (their names), or the set's."""
    own = Path(run.primers_path) if run.primers_path else None
    if own is not None and own.is_file():
        try:
            return {"own": True, "names": [p.name for p in ins.read_primers(own)]}
        except ins.PrimerFileError:
            return {"own": True, "names": []}
    stored = _set_primers(run)
    if stored is not None:
        try:
            names = [p.name for p in ins.read_primers(stored)]
        except ins.PrimerFileError:
            names = []
        return {"own": False, "set": run.ref_set.name, "names": names}
    return {"own": False, "names": []}


def save(run: models.Run, data: bytes) -> list[ins.PrimerPair]:
    """Check *data* as a primers file and keep it as *run*'s. Raises PrimerFileError (with
    the line it is about) and keeps nothing when it can't be used."""
    if len(data) > MAX_BYTES:
        raise ins.PrimerFileError(f"the primers file is over {MAX_BYTES // 1024} KB")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ins.PrimerFileError("the primers file is not text") from exc
    pairs = ins.parse_primers(text)
    settings.ensure_user_dirs(run.owner_id)
    dest = settings.user_samplesheets_dir(run.owner_id) / f"{run.token}.primers.tsv"
    part = dest.with_name(dest.name + ".new")
    part.write_bytes(data)
    os.replace(part, dest)
    run.primers_path = str(dest)
    return pairs


def clear(run: models.Run) -> None:
    if run.primers_path:
        Path(run.primers_path).unlink(missing_ok=True)
    run.primers_path = None


def run_table(run: models.Run, deliverables) -> str | None:
    """Every finished sample's insert rows (its deliverables' inserts.tsv), one header; None
    when no sample has any. *deliverables* gives a sample's checked deliverables folder."""
    header, lines = None, []
    for s in sorted(run.samples, key=lambda s: s.barcode):
        job = s.job
        if job is None or job.status != models.JOB_DONE:
            continue
        folder = deliverables(s)
        p = Path(folder) / RUN_TABLE if folder else None
        if p is None or not p.is_file():
            continue
        rows = p.read_text(encoding="utf-8").splitlines()
        if not rows:
            continue
        header = header or rows[0]
        lines += [r for r in rows[1:] if r.strip()]
    if header is None:
        return None
    return "\n".join([header] + lines) + "\n"

"""Reference library (#4) - a reusable, global store of expected sequences.

An operator uploads a **reference set** (a multi-FASTA of full constructs, optionally a
matching insert FASTA + a primers TSV). Sequences are written to disk under
``settings.references_dir/<set id>/``; the DB holds names, paths and cached lengths.
A finished sample can then be validated against any reference (operator picks it).

This module is import-safe in the web process - no aligner deps; the pairwise
comparison itself runs in the worker (``jobs.run_reference_validation``) which lazily
imports the engine's mappy-based ``benchmark``.
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path

from sqlalchemy.orm import Session

from . import models
from .config import settings


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]", "_", name).strip("_")[:100] or "ref"


def parse_fasta(text: str) -> list[tuple[str, str]]:
    """(name, sequence) per record; name = first whitespace-delimited token of the header."""
    recs: list[tuple[str, str]] = []
    name: str | None = None
    seq: list[str] = []
    for line in (text or "").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(seq)))
            head = line[1:].strip()
            name = head.split()[0] if head else f"seq{len(recs) + 1}"
            seq = []
        elif name is not None:
            seq.append(line)
    if name is not None:
        recs.append((name, "".join(seq)))
    return recs


def load_seq(path: Path | str | None) -> str:
    if not path:
        return ""
    p = Path(path)
    if not p.exists():
        return ""
    return "".join(l.strip() for l in p.read_text(encoding="utf-8").splitlines()
                   if not l.startswith(">"))


# --------------------------------------------------------------------------- #
# reference-set CRUD
# --------------------------------------------------------------------------- #
def create_set(db: Session, owner_id: int, name: str, notes: str | None, full_text: str,
               insert_text: str | None = None, primers_text: str | None = None) -> "models.ReferenceSet":
    """Create a reference set OWNED by *owner_id* from an uploaded full-construct FASTA
    (required) plus an optional insert FASTA (matched to full references by header name) and
    primers TSV. Stored under the owner's per-user references dir."""
    name = (name or "").strip()
    if not name:
        raise ValueError("Reference set needs a name.")
    full_records = parse_fasta(full_text)
    if not full_records:
        raise ValueError("The full-reference FASTA had no sequences.")
    inserts = dict(parse_fasta(insert_text)) if insert_text else {}

    # Names are unique PER USER now (not globally), so two users can each have "MyRefs".
    dup = (db.query(models.ReferenceSet)
           .filter(models.ReferenceSet.owner_id == owner_id, models.ReferenceSet.name == name)
           .first())
    if dup is not None:
        raise ValueError(f"You already have a reference set named '{name}'.")

    rs = models.ReferenceSet(owner_id=owner_id, name=name, notes=(notes or None))
    db.add(rs)
    db.flush()                           # need rs.id for the on-disk layout

    set_dir = settings.user_references_dir(owner_id) / str(rs.id)
    set_dir.mkdir(parents=True, exist_ok=True)

    primers_path = None
    if primers_text and primers_text.strip():
        primers_path = set_dir / "primers.tsv"
        primers_path.write_text(primers_text, encoding="utf-8")

    for rname, seq in full_records:
        safe = _safe(rname)
        fp = set_dir / f"{safe}.full.fasta"
        fp.write_text(f">{rname}\n{seq}\n", encoding="utf-8")
        ins_path = ins_len = None
        if rname in inserts:
            ip = set_dir / f"{safe}.insert.fasta"
            ip.write_text(f">{rname}\n{inserts[rname]}\n", encoding="utf-8")
            ins_path, ins_len = str(ip), len(inserts[rname])
        db.add(models.Reference(
            set_id=rs.id, name=rname, full_path=str(fp), full_length=len(seq),
            insert_path=ins_path, insert_length=ins_len,
            primers_path=str(primers_path) if primers_path else None,
        ))
    db.commit()
    return rs


def list_sets(db: Session, owner_id: "int | None" = None,
              all_users: bool = False) -> list["models.ReferenceSet"]:
    """Reference sets visible to a user: their own (``owner_id``), or every set when
    ``all_users`` (a superuser)."""
    q = db.query(models.ReferenceSet)
    if not all_users:
        q = q.filter(models.ReferenceSet.owner_id == owner_id)
    return q.order_by(models.ReferenceSet.created_at.desc()).all()


def list_references(db: Session) -> list["models.Reference"]:
    return (db.query(models.Reference)
            .order_by(models.Reference.set_id, models.Reference.name).all())


def delete_set(db: Session, set_id: int) -> None:
    rs = db.get(models.ReferenceSet, set_id)
    if rs is None:
        return
    shutil.rmtree(settings.user_references_dir(rs.owner_id) / str(rs.id), ignore_errors=True)
    db.delete(rs)                        # cascades to references + their validations
    db.commit()


# --------------------------------------------------------------------------- #
# locate a finished sample's assembly (for the worker)
# --------------------------------------------------------------------------- #
def start_validation(db: Session, sample_id: int, reference_id: int) -> "models.RefValidation":
    """Create a queued RefValidation and enqueue the worker task."""
    from . import jobs                     # lazy: avoid import cycle at module load
    if db.get(models.Reference, reference_id) is None:
        raise ValueError("reference not found")
    if not jobs.queue_available():
        raise ValueError("job queue (Redis) not reachable")
    v = models.RefValidation(sample_id=sample_id, reference_id=reference_id,
                             status=models.JOB_QUEUED)
    db.add(v)
    db.commit()                            # persist 'queued' before enqueue (run→worker race)
    v.rq_id = jobs.enqueue_reference_validation(v.id)
    db.commit()
    return v


def start_set_validation(db: Session, sample_id: int, set_id: int) -> "models.RefValidation":
    """Queue a validation of a sample against a whole reference SET - the worker scores
    the assembly against every reference in the set and reports the best match."""
    from . import jobs
    rs = db.get(models.ReferenceSet, set_id)
    if rs is None:
        raise ValueError("reference set not found")
    if not rs.references:
        raise ValueError("this reference set has no sequences")
    if not jobs.queue_available():
        raise ValueError("job queue (Redis) not reachable")
    # Seed reference_id with a placeholder (the set's first reference): on databases created
    # before set-validation, this column is NOT NULL, so a NULL insert would fail. The
    # worker overwrites it with the actual best match once scoring completes.
    v = models.RefValidation(sample_id=sample_id, set_id=set_id,
                             reference_id=rs.references[0].id, status=models.JOB_QUEUED)
    db.add(v)
    db.commit()
    v.rq_id = jobs.enqueue_reference_validation(v.id)
    db.commit()
    return v


def assembly_path(sample: "models.Sample") -> Path | None:
    """The sample's final assembly FASTA - persistent deliverable first, scratch fallback."""
    job = sample.job
    if job is None:
        return None
    alias = sample.alias or sample.barcode
    if job.deliverables_path:
        d = Path(job.deliverables_path)
        for nm in (f"{alias}.final.fasta", f"{_safe(alias)}.final.fasta",
                   f"{sample.barcode}.final.fasta"):
            if (d / nm).exists():
                return d / nm
        hits = sorted(d.glob("*.final.fasta"))
        if hits:
            return hits[0]
    if job.subtree_path:
        for sub in ("10_reorient", "09_polish"):
            p = Path(job.subtree_path) / sub / f"{sample.barcode}.fasta"
            if p.exists():
                return p
    return None

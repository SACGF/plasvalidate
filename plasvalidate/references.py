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

import os
import re
import shutil
from pathlib import Path

from sqlalchemy.orm import Session

from . import models
from .config import settings

# Reference sets are small text (a multi-FASTA of expected constructs plus an optional insert
# FASTA and primers TSV), never sequencing data. Cap the total uploaded text per set so an
# oversized "FASTA" can't fill the persistent references dir - the FASTQ upload path has a
# per-run cap + disk ceiling (app.py), but this path had no storage guard at all.
MAX_REF_SET_BYTES = int(os.environ.get("PLASVALIDATE_MAX_REF_SET_MB", "32")) * 1024**2
# Sets are kept until their owner deletes them, so cap how many one account can hold.
MAX_REF_SETS_PER_USER = int(os.environ.get("PLASVALIDATE_MAX_REF_SETS", "100"))
# Sequences in one set (and in a no-login design, app._ANON_DESIGN_MAX_RECORDS). Every record
# is a file and a database row, written while the request waits, and is scored against the
# sample in every validation: a plasmid design is one record, a library of constructs a
# plate's worth. 32 MB of ">\n" used to become 16 million of each.
MAX_REF_RECORDS = 100


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]", "_", name).strip("_")[:100] or "ref"


def _within(base: Path, candidate: Path) -> bool:
    """True only when *candidate* resolves to a location inside *base*.

    Guards the assembly lookup against a crafted alias/barcode escaping the sample's
    own deliverables dir via ``..`` or an absolute segment - which would otherwise
    disclose another tenant's assembly through the report the caller owns."""
    try:
        return candidate.resolve().is_relative_to(base.resolve())
    except (OSError, ValueError):
        return False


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


# The line breaks str.splitlines() splits on, so count_records counts the records
# parse_fasta would make (any of them starts a new line there, not only "\n").
_LINE_BREAKS = "\n\r\x0b\x0c\x1c\x1d\x1e\x85\u2028\u2029"
_FASTA_HEADER = re.compile(rf"(?:\A|[{_LINE_BREAKS}])[^\S{_LINE_BREAKS}]*>")
_GENBANK_LOCUS = re.compile(rf"(?:\A|[{_LINE_BREAKS}])LOCUS")


def count_records(text: str, stop_after: int | None = None) -> int:
    """How many records an uploaded FASTA or GenBank text holds, counted without parsing it
    (so a refusal costs no memory): its '>' header lines, as parse_fasta finds them, or its
    LOCUS lines. Stops counting past *stop_after*, returning stop_after + 1."""
    text = text or ""
    pattern = _GENBANK_LOCUS if text.lstrip().startswith("LOCUS") else _FASTA_HEADER
    n = 0
    for _ in pattern.finditer(text):
        n += 1
        if stop_after is not None and n > stop_after:
            break
    return n


def check_record_count(text: str | None, label: str) -> None:
    """A ValueError naming *label* when *text* holds more than MAX_REF_RECORDS records."""
    if text and count_records(text, MAX_REF_RECORDS) > MAX_REF_RECORDS:
        raise ValueError(f"The {label} holds more than {MAX_REF_RECORDS} sequences, the most one "
                         "reference set can. Split it into several sets.")


def read_sequences(text: str, label: str) -> list[tuple[str, str]]:
    """(name, sequence) per record of an uploaded FASTA or GenBank text, each sequence read
    the way the engine reads a reference (``--references``): whitespace and digits dropped,
    so a sequence pasted from a GenBank or SnapGene view is the bare sequence, and anything
    that isn't an IUPAC letter refused with a ValueError naming *label*. The raw lines used to
    be stored as they came: an exact clone of a numbered sequence scored identity 0 and
    FAILed, while the CLI read the same file as 100%."""
    import tempfile
    from validation_engine.steps.reorient import _clean_sequence, _reference_records
    if (text or "").lstrip().startswith("LOCUS"):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / f"{_safe(label)}.gb"
            p.write_text(text, encoding="utf-8")
            recs = [((h.split() or [f"seq{i + 1}"])[0], s)
                    for i, (h, s) in enumerate(_reference_records(p))]
    else:
        recs = parse_fasta(text)
    return [(name, _clean_sequence(seq, f"{label} record {name}")) for name, seq in recs]


def read_texts(texts, label: str) -> list[tuple[str, str]]:
    """:func:`read_sequences` over several uploaded files, each read on its own: a set made
    of a GenBank file and a FASTA file used to be joined into one text, read as whichever
    format came first, and refused. Records keep their order across the files."""
    out: list[tuple[str, str]] = []
    for text in texts or ():
        if text and text.strip():
            out += read_sequences(text, label)
    return out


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
def _distinct_names(records: list[tuple[str, str]]) -> list[tuple[str, str]]:
    """Records with a name no other record has: a second "pX" becomes "pX_2". A name picks
    one sequence everywhere (the closest-match ranking, a sample's chosen reference, the
    report), and two records called alike used to resolve to whichever came last."""
    seen: dict[str, int] = {}
    taken = {name for name, _ in records}
    out = []
    for name, seq in records:
        if name in seen:
            k = seen[name] + 1
            while f"{name}_{k}" in taken:
                k += 1
            seen[name] = k
            new = f"{name}_{k}"
            taken.add(new)
            out.append((new, seq))
        else:
            seen[name] = 1
            out.append((name, seq))
    return out


def _texts(value) -> list[str]:
    """One uploaded text or a list of them (one per file), as a list."""
    if value is None:
        return []
    return [value] if isinstance(value, str) else [t for t in value if t is not None]


def create_set(db: Session, owner_id: int, name: str, notes: str | None, full_text,
               insert_text=None, primers_text: str | None = None) -> "models.ReferenceSet":
    """Create a reference set OWNED by *owner_id* from uploaded full-construct FASTA or
    GenBank text (required; one text, or a list with one per file) plus optional insert
    text (matched to full references by header name) and a primers TSV. Stored under the
    owner's per-user references dir."""
    name = (name or "").strip()
    if not name:
        raise ValueError("Reference set needs a name.")
    full_texts, insert_texts = _texts(full_text), _texts(insert_text)
    # Cap the total uploaded text BEFORE writing anything to persistent disk, so an oversized
    # upload can't exhaust the volume (this path has no per-run/disk-percent guard). Measure
    # the raw input we would write (full + insert + primers).
    total = (sum(len(t) for t in full_texts) + sum(len(t) for t in insert_texts)
             + len(primers_text or ""))
    if total > MAX_REF_SET_BYTES:
        raise ValueError(
            f"Reference upload is too large ({total / 1024**2:.1f} MB); the limit is "
            f"{MAX_REF_SET_BYTES // 1024**2} MB per set."
        )
    # Count the records before parsing any, and refuse a set of too many before a file or a
    # row is made; the count after parsing catches a GenBank file the line count misjudged.
    for label, texts in (("full-reference file", full_texts), ("insert file", insert_texts)):
        if sum(count_records(t, MAX_REF_RECORDS) for t in texts) > MAX_REF_RECORDS:
            raise ValueError(f"The {label} holds more than {MAX_REF_RECORDS} sequences, the "
                             "most one reference set can. Split it into several sets.")
    full_records, genbanks = _records_with_genbank(full_texts, "full-reference file")
    if not full_records:
        raise ValueError("The full-reference FASTA had no sequences.")
    inserts = dict(read_texts(insert_texts, "insert file"))
    if len(full_records) > MAX_REF_RECORDS or len(inserts) > MAX_REF_RECORDS:
        raise ValueError(f"A reference set can hold up to {MAX_REF_RECORDS} sequences; this one "
                         f"has {max(len(full_records), len(inserts)):,}. Split it into several sets.")

    # Names are unique PER USER now (not globally), so two users can each have "MyRefs".
    dup = (db.query(models.ReferenceSet)
           .filter(models.ReferenceSet.owner_id == owner_id, models.ReferenceSet.name == name)
           .first())
    if dup is not None:
        raise ValueError(f"You already have a reference set named '{name}'.")

    rs = models.ReferenceSet(owner_id=owner_id, name=name, notes=(notes or None),
                             content_hash=None if inserts else content_hash(full_records))
    db.add(rs)
    db.flush()                           # need rs.id for the on-disk layout

    set_dir = settings.user_references_dir(owner_id) / str(rs.id)
    set_dir.mkdir(parents=True, exist_ok=True)
    try:
        _write_set_files(db, rs, set_dir, full_records, inserts, primers_text,
                         genbanks=genbanks)
    except Exception:
        # Don't leave a half-written set dir behind if a write (or the commit) fails.
        db.rollback()
        shutil.rmtree(set_dir, ignore_errors=True)
        raise
    return rs


def _genbank_records(text: str) -> list[str]:
    """Each record of a GenBank text, as written (up to and with its closing "//")."""
    out, cur = [], []
    for line in (text or "").splitlines():
        cur.append(line)
        if line.strip() == "//":
            if any(x.startswith("LOCUS") for x in cur):
                out.append("\n".join(cur).strip("\n") + "\n")
            cur = []
    return out


def _records_with_genbank(texts, label: str):
    """(records with distinct names, each record's own GenBank text or None), in the order
    read_texts gives them: a GenBank design keeps its record, and with it its features."""
    raw, gbks = [], []
    for text in texts or ():
        if not (text and text.strip()):
            continue
        recs = read_sequences(text, label)
        raw += recs
        g = _genbank_records(text) if text.lstrip().startswith("LOCUS") else []
        gbks += g if len(g) == len(recs) else [None] * len(recs)
    return _distinct_names(raw), gbks


def _write_set_files(db, rs, set_dir, full_records, inserts, primers_text, start: int = 0,
                     genbanks=None):
    primers_path = None
    if primers_text and primers_text.strip():
        primers_path = set_dir / "primers.tsv"
        primers_path.write_text(primers_text, encoding="utf-8")

    for idx, (rname, seq) in enumerate(full_records, start):
        # Prefix with the record index so two names that sanitize to the same stem
        # (e.g. 'clone/1' and 'clone_1', or headers sharing a long prefix) get distinct
        # files instead of the second silently overwriting the first -- which made both
        # Reference rows resolve to one surviving sequence and mis-scored the other.
        safe = _safe(rname)
        fp = set_dir / f"{idx:04d}_{safe}.full.fasta"
        fp.write_text(f">{rname}\n{seq}\n", encoding="utf-8")
        ins_path = ins_len = None
        if rname in inserts:
            ip = set_dir / f"{idx:04d}_{safe}.insert.fasta"
            ip.write_text(f">{rname}\n{inserts[rname]}\n", encoding="utf-8")
            ins_path, ins_len = str(ip), len(inserts[rname])
        gb_path = None
        gb = (genbanks or [None] * len(full_records))[idx - start]
        if gb:
            gp = set_dir / f"{idx:04d}_{safe}.design.gbk"
            gp.write_text(gb, encoding="utf-8")
            gb_path = str(gp)
        db.add(models.Reference(
            set_id=rs.id, name=rname, full_path=str(fp), full_length=len(seq),
            insert_path=ins_path, insert_length=ins_len,
            primers_path=str(primers_path) if primers_path else None,
            genbank_path=gb_path,
        ))
    db.commit()


def add_records(db: Session, rs: "models.ReferenceSet", texts) -> int:
    """Add the designs in *texts* to *rs* (Add to this set). A name the set already has is
    renamed as a second record of one upload is ("pA_2"). Raises ValueError, adding nothing,
    when they can't be read or the set would pass its record or size limit. Returns how many
    were added."""
    texts = _texts(texts)
    if sum(count_records(t, MAX_REF_RECORDS) for t in texts) > MAX_REF_RECORDS:
        raise ValueError(f"those files hold more than {MAX_REF_RECORDS} sequences")
    new, new_gbks = _records_with_genbank(texts, "designs")
    if not new:
        raise ValueError("they hold no sequence")
    have = list(rs.references)
    if len(have) + len(new) > MAX_REF_RECORDS:
        raise ValueError(f"a reference set can hold up to {MAX_REF_RECORDS} sequences; it would "
                         f"have {len(have) + len(new)}")
    size = sum(r.full_length or 0 for r in have) + sum(len(seq) for _n, seq in new)
    if size > MAX_REF_SET_BYTES:
        raise ValueError(f"the set would be over {MAX_REF_SET_BYTES // 1024**2} MB")
    named = _distinct_names([(r.name, "") for r in have] + new)[len(have):]
    set_dir = settings.user_references_dir(rs.owner_id) / str(rs.id)
    set_dir.mkdir(parents=True, exist_ok=True)
    start = max([len(have)] + [int(p.name[:4]) + 1 for p in set_dir.glob("[0-9][0-9][0-9][0-9]_*")])
    rs.content_hash = None               # worked out again when next compared
    _write_set_files(db, rs, set_dir, named, {}, None, start=start, genbanks=new_gbks)
    db.refresh(rs)
    return len(named)


def list_sets(db: Session, owner_id: "int | None" = None,
              all_users: bool = False, lab_ids=()) -> list["models.ReferenceSet"]:
    """Reference sets visible to a user: their own (``owner_id``) and those saved to their
    labs (``lab_ids``), or every set when ``all_users`` (a superuser)."""
    from sqlalchemy import or_
    q = db.query(models.ReferenceSet)
    if not all_users:
        mine = models.ReferenceSet.owner_id == owner_id
        q = q.filter(or_(mine, models.ReferenceSet.lab_id.in_(list(lab_ids))) if lab_ids
                     else mine)
    return q.order_by(models.ReferenceSet.created_at.desc()).all()


def unique_set_name(db: Session, owner_id: int, base: str) -> str:
    """*base*, or *base* with a number after it, so it names none of the owner's sets."""
    base = (base or "References").strip()[:180] or "References"
    taken = {n for (n,) in db.query(models.ReferenceSet.name)
             .filter(models.ReferenceSet.owner_id == owner_id).all()}
    if base not in taken:
        return base
    k = 2
    while f"{base} ({k})" in taken:
        k += 1
    return f"{base} ({k})"


def find_record(rs: "models.ReferenceSet | None", name: str) -> "models.Reference | None":
    """The design in *rs* called *name* (as written, else ignoring case), or None."""
    if rs is None or not name:
        return None
    name = name.strip()
    for ref in rs.references:
        if ref.name == name:
            return ref
    low = name.lower()
    return next((ref for ref in rs.references if ref.name.lower() == low), None)


def use_set(db: Session, run: "models.Run", rs: "models.ReferenceSet | None") -> None:
    """Check *run*'s samples against *rs* (None: against nothing). A sample keeps its choice
    of design only if the design is in the new set; otherwise it goes back to the closest."""
    run.ref_set_id = rs.id if rs is not None else None
    ids = {r.id for r in rs.references} if rs is not None else set()
    for s in run.samples:
        if s.reference_id is not None and s.reference_id not in ids:
            s.reference_id = None
            if s.reference_mode == models.REF_CHOSEN:
                s.reference_mode = models.REF_CLOSEST
    # the sample sheet's reference column, which had nothing to name until now, for each
    # sample still on its default (the closest)
    if rs is not None and run.sample_sheet_path and not run.submitted:
        from . import services
        try:
            rows = services._read_sheet(Path(run.sample_sheet_path),
                                        {x.barcode for x in run.samples})
        except (OSError, ValueError):
            rows = {}
        for s in run.samples:
            cell = (rows.get(s.barcode) or {}).get("reference", "")
            if cell and s.reference_mode == models.REF_CLOSEST and s.reference_id is None:
                services.apply_reference_cell(s, cell, rs)
    db.commit()


def delete_set(db: Session, set_id: int) -> None:
    rs = db.get(models.ReferenceSet, set_id)
    if rs is None:
        return
    # a run or sample still pointing at the set checks against nothing from now on (its
    # finished results keep their own copy of the design they were checked against)
    ref_ids = [r.id for r in rs.references]
    db.query(models.Run).filter(models.Run.ref_set_id == set_id).update(
        {models.Run.ref_set_id: None}, synchronize_session=False)
    if ref_ids:
        db.query(models.Sample).filter(models.Sample.reference_id.in_(ref_ids)).update(
            {models.Sample.reference_id: None}, synchronize_session=False)
    # Its validations are reports on samples, not part of the set: they stay, detached, with
    # the design's name and length and the set's name (copied when each finished; copied here
    # for one that finished before that was kept). Their per-design scores go: the baked
    # report holds them. One not yet finished has nothing left to check against.
    vals = db.query(models.RefValidation).filter(
        (models.RefValidation.set_id == set_id)
        | (models.RefValidation.reference_id.in_(ref_ids or [-1]))).all()
    for v in vals:
        if v.status != models.JOB_DONE:
            _drop_validation(db, v)
            continue
        if v.reference_name is None and v.reference is not None:
            v.reference_name, v.reference_length = v.reference.name, v.reference.full_length
        if v.set_name is None and v.ref_set is not None:
            v.set_name = v.ref_set.name
        v.candidates.clear()
        v.reference_id = v.set_id = None
    db.flush()
    shutil.rmtree(settings.user_references_dir(rs.owner_id) / str(rs.id), ignore_errors=True)
    db.delete(rs)                        # cascades to its references
    db.commit()


def _drop_validation(db: Session, v: "models.RefValidation") -> None:
    """Delete a validation and its report and downloads (they hold the plasmid's sequence)."""
    from .refreport import VALIDATION_SUFFIXES
    owner = v.sample.run.owner_id if v.sample is not None and v.sample.run is not None else None
    paths = [v.report_path] + ([settings.user_refval_dir(owner) / f"{v.id}{x}"
                                for x in VALIDATION_SUFFIXES] if owner is not None else [])
    for path in paths:
        if path:
            try:
                Path(path).unlink(missing_ok=True)
            except OSError:
                pass
    db.delete(v)


def content_hash(records) -> str:
    """SHA-256 of a set's (name, sequence) records, in any order: two uploads of the same
    designs hash alike."""
    import hashlib
    h = hashlib.sha256()
    for name, seq in sorted((n, s.upper()) for n, s in records):
        h.update(f"{name}\t{seq}\n".encode("utf-8"))
    return h.hexdigest()


def _stored_hash(db: Session, rs: "models.ReferenceSet") -> str:
    """The set's content hash, worked out from its files (and kept) the first time."""
    if not rs.content_hash:
        records = []
        for r in rs.references:
            records.append((r.name, load_seq(r.full_path)))
            if r.insert_path:
                records.append((r.name + "#insert", load_seq(r.insert_path)))
        rs.content_hash = content_hash(records)
        db.flush()
    return rs.content_hash


def identical_set(db: Session, owner_id: int, texts) -> "models.ReferenceSet | None":
    """The owner's set holding exactly these designs (by name and sequence), or None.
    Designs uploaded again with another run reuse it instead of adding a copy to the
    account's 100 sets. Raises ValueError, as create_set would, when they can't be read."""
    records = _distinct_names(read_texts(_texts(texts), "designs"))
    if not records:
        return None
    want = content_hash(records)
    for rs in (db.query(models.ReferenceSet).filter(models.ReferenceSet.owner_id == owner_id)
               .order_by(models.ReferenceSet.id)):
        if _stored_hash(db, rs) == want:
            return rs
    return None


# --------------------------------------------------------------------------- #
# locate a finished sample's assembly (for the worker)
# --------------------------------------------------------------------------- #
def start_set_validation(db: Session, sample_id: int, set_id: int, *,
                         low_priority: bool = False) -> "models.RefValidation":
    """Queue a validation of a sample against a whole reference SET - the worker scores
    the assembly against every reference in the set and reports the best match.
    ``low_priority`` queues it on the no-login lane."""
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
    db.commit()                          # the row must be visible before a worker can pop the job
    try:
        v.rq_id = (jobs.enqueue_reference_validation(v.id, low_priority=True) if low_priority
                   else jobs.enqueue_reference_validation(v.id))
    except Exception as exc:
        # Broker blip between queue_available() above and enqueue raises (a redis
        # ConnectionError, not a ValueError). Drop the row rather than leaving it stuck
        # QUEUED with rq_id=NULL -- no worker would ever pick it up -- and re-raise as a
        # ValueError so the route renders a clean 400 (mirrors submit_run's rollback).
        db.delete(v)
        db.commit()
        raise ValueError("job queue (Redis) not reachable") from exc
    db.commit()
    return v


def start_reference_validation(db: Session, sample_id: int, reference_id: int, *,
                               low_priority: bool = False) -> "models.RefValidation":
    """Queue a validation of a sample against ONE design (the one chosen for it), as
    :func:`start_set_validation` does against a whole set."""
    from . import jobs
    ref = db.get(models.Reference, reference_id)
    if ref is None:
        raise ValueError("reference not found")
    if not jobs.queue_available():
        raise ValueError("job queue (Redis) not reachable")
    v = models.RefValidation(sample_id=sample_id, reference_id=ref.id, status=models.JOB_QUEUED)
    db.add(v)
    db.commit()                          # the row must be visible before a worker can pop the job
    try:
        v.rq_id = jobs.enqueue_reference_validation(v.id, low_priority=low_priority)
    except Exception as exc:
        db.delete(v)
        db.commit()
        raise ValueError("job queue (Redis) not reachable") from exc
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
        # Build the candidate filename ONLY from sanitised components - never the raw,
        # user-controlled alias, which can smuggle '/' or '..' segments. Each candidate
        # is also confirmed to resolve inside the sample's own deliverables dir before it
        # is trusted, so a crafted alias/barcode cannot escape to another tenant's file.
        for nm in (f"{_safe(alias)}.final.fasta", f"{sample.barcode}.final.fasta"):
            cand = d / nm
            if _within(d, cand) and cand.exists():
                return cand
        hits = sorted(d.glob("*.final.fasta"))
        if hits:
            return hits[0]
    if job.subtree_path:
        for sub in ("10b_polish", "10_reorient", "09_polish"):
            p = Path(job.subtree_path) / sub / f"{sample.barcode}.fasta"
            if p.exists():
                return p
    return None

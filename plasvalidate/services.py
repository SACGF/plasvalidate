"""Service functions — the operations the routes call, kept out of the view layer.

Registering a run is where the project's core mapping happens: a ``fastq_pass`` +
sample sheet become Run/Sample/Job rows, each barcode bound to a client (from the
sheet's optional ``client`` column, or left for the operator to assign), and each
sample enqueued as a pipeline job.
"""

from __future__ import annotations

import csv
import shutil
from pathlib import Path

from sqlalchemy import select
from sqlalchemy.orm import Session

from . import jobs, models
from .config import settings

# Stage dir -> friendly label, for the "currently doing" hint on running jobs.
STAGE_LABELS = [
    ("01_concat", "Concatenating"), ("03_trim", "Read QC"), ("04_predict", "Sizing"),
    ("05_subsample", "Subsampling"), ("06_assemble", "Assembling"),
    ("07_deconcat", "De-concatenating"), ("08_reconcile", "Reconciling"),
    ("09_polish", "Polishing"), ("10_reorient", "Reorienting"),
    ("11_annotate", "Annotating"), ("12_variants", "Variants"),
]


def current_stage(subtree_path: str | None) -> str:
    """Infer the furthest stage a running job has reached from its scratch subtree."""
    if not subtree_path:
        return "starting"
    out = Path(subtree_path)
    label = "starting"
    for d, lab in STAGE_LABELS:
        p = out / d
        if p.is_dir() and any(p.iterdir()):
            label = lab
    return label


def get_or_create_client(db: Session, name: str) -> models.Client:
    name = name.strip()
    client = db.scalar(select(models.Client).where(models.Client.name == name))
    if client is None:
        client = models.Client(name=name)
        db.add(client)
        db.flush()
    return client


def _resolve_fastq_pass(raw_path: Path) -> Path:
    """Accept a fastq_pass dir directly, or a run folder that contains one."""
    if raw_path.is_dir() and any(
        d.is_dir() and d.name.startswith("barcode") for d in raw_path.iterdir()
    ):
        return raw_path
    cand = raw_path / "fastq_pass"
    return cand if cand.is_dir() else raw_path


def _present_barcodes(fastq_pass: Path) -> set[str]:
    return {
        d.name for d in fastq_pass.iterdir()
        if d.is_dir() and d.name.startswith("barcode") and any(d.glob("*.fastq*"))
    }


def _read_sheet(path: Path) -> dict[str, dict]:
    """Read barcode -> {alias, approx_size, client} from a sample sheet CSV.

    Tolerant of column naming/casing; ``client`` is optional (per-client routing).
    """
    rows: dict[str, dict] = {}
    if not path or not Path(path).exists():
        return rows
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        lower = {(c or "").strip().lower(): c for c in (reader.fieldnames or [])}
        bc_col = lower.get("barcode")
        al_col = lower.get("alias")
        sz_col = lower.get("approx_size") or lower.get("approx size")
        cl_col = lower.get("client")
        if not bc_col:
            return rows
        for r in reader:
            bc = (r.get(bc_col) or "").strip()
            if not bc:
                continue
            size = None
            if sz_col and r.get(sz_col, "").strip():
                try:
                    size = int(float(r[sz_col]))
                except ValueError:
                    size = None
            rows[bc] = {
                "alias": (r.get(al_col) or bc).strip() if al_col else bc,
                "approx_size": size,
                "client": (r.get(cl_col) or "").strip() if cl_col else "",
            }
    return rows


def register_run(
    db: Session,
    *,
    name: str,
    raw_path: str,
    sample_sheet: str | None,
    operator: models.User,
) -> tuple[models.Run, int]:
    """Create a Run, its Sample+Job rows, enqueue each job. Returns (run, n_enqueued).

    Barcodes present on disk are cross-referenced with the sample sheet: if a sheet
    is given we process only its listed barcodes (dropping junk/unused kit barcodes);
    otherwise every present barcode is processed. A sheet ``client`` column
    auto-assigns each sample to a client.
    """
    fastq_pass = _resolve_fastq_pass(Path(raw_path))
    if not fastq_pass.is_dir():
        raise FileNotFoundError(f"not a directory: {raw_path}")
    present = _present_barcodes(fastq_pass)
    if not present:
        raise ValueError(f"no barcodeNN folders with FASTQ found under {fastq_pass}")

    sheet = _read_sheet(Path(sample_sheet)) if sample_sheet else {}
    barcodes = sorted(present & set(sheet)) if sheet else sorted(present)
    if not barcodes:
        raise ValueError("none of the present barcodes match the sample sheet")

    run = models.Run(
        name=name or fastq_pass.parent.name or "run",
        operator_id=operator.id,
        raw_path=str(fastq_pass),
        sample_sheet_path=str(sample_sheet) if sample_sheet else None,
        status="registered",
    )
    db.add(run)
    db.flush()

    # Create the rows but DON'T run yet — the operator configures (client, approx
    # size) and then runs selected/all from the run page. Registration therefore
    # needs no broker; only running does.
    n = 0
    for bc in barcodes:
        meta = sheet.get(bc, {})
        client = get_or_create_client(db, meta["client"]) if meta.get("client") else None
        sample = models.Sample(
            run_id=run.id,
            barcode=bc,
            alias=meta.get("alias") or bc,
            approx_size=meta.get("approx_size"),
            client_id=client.id if client else None,
        )
        db.add(sample)
        db.flush()
        db.add(models.Job(sample_id=sample.id, status=models.JOB_PENDING))
        n += 1

    db.commit()
    return run, n


def _reset_results(job: models.Job) -> None:
    """Wipe a job's outcome back to a clean pre-run state."""
    job.verdict = job.length = job.circular = job.agreement = None
    job.error = None
    job.started_at = job.finished_at = None
    job.deliverables_path = job.subtree_path = None
    job.worker = None


def _select_samples(db: Session, run_id: int, sample_ids: list[int] | None):
    q = select(models.Sample).where(models.Sample.run_id == run_id)
    if sample_ids:
        q = q.where(models.Sample.id.in_(sample_ids))
    return db.scalars(q).all()


def _launch(db: Session, run_id: int, samples, *, force: bool) -> int:
    """Queue the given samples.

    ``force`` (requeue) resets results and re-runs any non-running job; otherwise
    (run) only not-yet-run/errored jobs are queued. The ``queued`` status is
    committed BEFORE enqueue so a worker can never pop a job before its state is
    visible (avoids a run→worker race).
    """
    if not jobs.queue_available():
        raise ValueError(
            f"job queue (Redis) is not reachable at {settings.redis_url} — "
            "start redis-server (or set REDIS_URL)"
        )
    queued = []
    for s in samples:
        job = s.job
        if job is None:
            job = models.Job(sample_id=s.id)
            db.add(job)
            db.flush()
        if force:
            if job.status == models.JOB_RUNNING:
                continue  # don't disturb an in-flight job
            if job.rq_id:
                jobs.cancel_job(job.rq_id)
            _reset_results(job)
        elif job.status not in (models.JOB_PENDING, models.JOB_ERROR):
            continue
        job.status = models.JOB_QUEUED
        job.error = None
        job.rq_id = None
        queued.append((s.id, job))

    if queued:
        db.get(models.Run, run_id).status = "running"
    db.commit()                      # persist 'queued' before the worker can see it
    for sid, job in queued:
        job.rq_id = jobs.enqueue_sample(sid)
    db.commit()
    return len(queued)


def run_samples(db: Session, run_id: int, sample_ids: list[int] | None = None) -> int:
    """Queue not-yet-run / errored samples (safe to re-click). None = all in the run."""
    return _launch(db, run_id, _select_samples(db, run_id, sample_ids), force=False)


def requeue_samples(db: Session, run_id: int, sample_ids: list[int]) -> int:
    """Force re-run the SELECTED samples — retry errors, or re-run after changing
    config. Running jobs are left alone; everything else is reset and re-queued."""
    if not sample_ids:
        return 0
    return _launch(db, run_id, _select_samples(db, run_id, sample_ids), force=True)


def clear_samples(db: Session, run_id: int, sample_ids: list[int]) -> int:
    """Un-run the SELECTED samples: cancel any queued job and reset to pending.
    Running jobs are left alone (a worker can't be safely interrupted mid-run)."""
    if not sample_ids:
        return 0
    n = 0
    for s in _select_samples(db, run_id, sample_ids):
        job = s.job
        if job is None or job.status == models.JOB_RUNNING:
            continue
        if job.rq_id:
            jobs.cancel_job(job.rq_id)
        job.status = models.JOB_PENDING
        _reset_results(job)
        job.rq_id = None
        n += 1
    db.commit()
    return n


def _remove_output_dirs(run_id: int, barcode: str | None = None) -> None:
    """Best-effort delete of a run's (or one barcode's) scratch + deliverable dirs.

    Paths are built from our own data/scratch roots + integer run id + barcode, so
    there's no traversal risk.
    """
    for base in (settings.deliverables_dir, settings.scratch_dir):
        target = base / f"run{run_id}"
        if barcode:
            target = target / barcode
        try:
            if target.exists():
                shutil.rmtree(target, ignore_errors=True)
        except Exception:
            pass


def delete_samples(db: Session, run_id: int, sample_ids: list[int]) -> int:
    """Delete the SELECTED samples: cancel their queued jobs, remove their outputs,
    and drop the rows (the Job cascades)."""
    if not sample_ids:
        return 0
    n = 0
    for s in _select_samples(db, run_id, sample_ids):
        if s.job and s.job.rq_id:
            jobs.cancel_job(s.job.rq_id)
        _remove_output_dirs(run_id, s.barcode)
        db.delete(s)
        n += 1
    db.commit()
    return n


def delete_run(db: Session, run_id: int) -> bool:
    """Delete a whole run: cancel its queued jobs, remove its outputs, drop it (its
    samples + jobs cascade). Any job still running will simply error out at the end."""
    run = db.get(models.Run, run_id)
    if run is None:
        return False
    for s in run.samples:
        if s.job and s.job.rq_id:
            jobs.cancel_job(s.job.rq_id)
    _remove_output_dirs(run_id)
    db.delete(run)
    db.commit()
    return True


def bulk_assign(db: Session, sample_ids: list[int], client_name: str) -> int:
    """Assign (or, with an empty name, unassign) a client for many samples at once."""
    client_id = get_or_create_client(db, client_name).id if client_name.strip() else None
    n = 0
    for sid in sample_ids:
        s = db.get(models.Sample, sid)
        if s is not None:
            s.client_id = client_id
            n += 1
    db.commit()
    return n


def bulk_set_size(db: Session, sample_ids: list[int], approx_size: int | None) -> int:
    """Set the expected (approx) plasmid size for many samples at once."""
    n = 0
    for sid in sample_ids:
        s = db.get(models.Sample, sid)
        if s is not None:
            s.approx_size = approx_size
            n += 1
    db.commit()
    return n


def assign_client(db: Session, sample_id: int, client_name: str) -> models.Sample:
    """Bind a sample to a client (operator action; enables client visibility)."""
    sample = db.get(models.Sample, sample_id)
    if sample is None:
        raise ValueError("sample not found")
    sample.client_id = get_or_create_client(db, client_name).id if client_name.strip() else None
    db.commit()
    return sample

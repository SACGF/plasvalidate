"""Job queue (RQ/Redis) + the per-barcode worker task.

Enqueuing a sample pushes one job onto Redis; a pipeline worker pops it and runs
``validation_engine.pipeline.run_barcode`` for that single barcode — isolated in a
tmpfs scratch subtree — then flushes the small deliverables to persistent disk and
writes the outcome back to the ``job`` row. This is the same per-barcode unit the
CLI ``run-barcode`` uses, now driven by the queue.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import socket
import time
from pathlib import Path

import redis
from rq import Queue

from . import models
from .config import settings

log = logging.getLogger("plasvalidate.jobs")

_redis = redis.from_url(settings.redis_url)
queue = Queue("plasvalidate", connection=_redis)

# Pipelines take minutes (Flye + Medaka); give jobs plenty of headroom.
JOB_TIMEOUT = int(os.environ.get("PLASVALIDATE_JOB_TIMEOUT", "7200"))


def queue_available() -> bool:
    """True if the Redis broker is reachable (so we can fail fast with a message)."""
    try:
        return bool(_redis.ping())
    except Exception:
        return False


def enqueue_sample(sample_id: int) -> str:
    """Queue one barcode's pipeline job. Returns the RQ job id."""
    job = queue.enqueue(run_sample_job, sample_id, job_timeout=JOB_TIMEOUT)
    return job.id


def cancel_job(rq_id: str | None) -> None:
    """Best-effort cancel + delete of a queued RQ job.

    No-op if it's already started, gone, or the broker is unreachable. Combined with
    the worker's status guard, this makes Clear/Requeue safe.
    """
    if not rq_id:
        return
    try:
        from rq.job import Job as RQJob
        rjob = RQJob.fetch(rq_id, connection=_redis)
        rjob.cancel()
        rjob.delete()
    except Exception:
        pass


def _worker_name() -> str:
    return f"{socket.gethostname()}:{os.getpid()}"


def _flush_deliverables(subtree: Path, sample: "models.Sample", sheet: Path | None) -> Path:
    """Copy the durable deliverables out of the tmpfs subtree to persistent disk.

    Reuses the engine's exporter (alias-named final FASTA + annotations), adds the
    VCF and QC summary if present, and bakes a static self-contained report.
    """
    from validation_engine import export as export_mod
    from . import reporting

    deliv = settings.deliverables_dir / f"run{sample.run_id}" / sample.barcode
    deliv.mkdir(parents=True, exist_ok=True)

    # alias-named final.fasta + annotations (.gbk/.csv/.plasmid_map.html)
    export_mod.export_barcode(subtree, sample.barcode, sample.alias, deliv)

    # variant calls, if a reference was supplied
    vcf = subtree / "12_variants" / f"{sample.barcode}.vcf"
    if vcf.exists():
        shutil.copyfile(vcf, deliv / f"{sample.alias or sample.barcode}.variants.vcf")

    # QC summary row
    qc = subtree / "qc_summary.tsv"
    if qc.exists():
        shutil.copyfile(qc, deliv / "qc_summary.tsv")

    # baked, self-contained report (works after the scratch subtree is reaped)
    try:
        data = reporting.extract(subtree, sample.barcode, sheet)
        reporting.add_download_urls(data, sample.id)
        (deliv / "report.html").write_text(reporting.build_static(data), encoding="utf-8")
    except Exception as exc:  # a report failure shouldn't lose the other deliverables
        log.warning("report bake failed for %s: %s", sample.barcode, exc)

    return deliv


def purge_queue() -> dict:
    """Empty the queue and clear the failed/finished registries.

    Useful after deleting runs whose (older) jobs weren't tracked by ``rq_id`` and so
    couldn't be cancelled individually. Running jobs are left alone. Returns how many
    entries were removed from each.
    """
    from rq.registry import FailedJobRegistry, FinishedJobRegistry

    removed = {"queued": 0, "failed": 0, "finished": 0}
    try:
        removed["queued"] = queue.count
        queue.empty()
        for key, reg in (("failed", FailedJobRegistry(queue=queue)),
                         ("finished", FinishedJobRegistry(queue=queue))):
            ids = reg.get_job_ids()
            removed[key] = len(ids)
            for jid in ids:
                try:
                    reg.remove(jid, delete_job=True)
                except Exception:
                    pass
    except Exception:
        pass
    return removed


def system_status(resolve=None) -> dict:
    """Snapshot of the RQ system for the operator log page.

    ``resolve(sample_id) -> {alias, barcode, run_id}`` (or None) turns a job's args
    (a sample id) into a readable sample. Returns ``{ok: False, error}`` if the
    broker is down, else workers + queue counts + the queued / failed lists.
    """
    from rq import Worker
    from rq.job import Job as RQJob
    from rq.registry import (
        DeferredJobRegistry, FailedJobRegistry, FinishedJobRegistry, StartedJobRegistry,
    )

    try:
        _redis.ping()
    except Exception as exc:  # broker down — the page shows this instead of erroring
        return {"ok": False, "error": f"Redis not reachable: {exc}"}

    resolve = resolve or (lambda sid: {"sample_id": sid})

    def arg0(job):
        try:
            return job.args[0] if (job and job.args) else None
        except Exception:
            return None

    workers = []
    for w in Worker.all(connection=_redis):
        cur = w.get_current_job()
        workers.append({
            "name": w.name,
            "state": w.get_state(),                       # 'busy' | 'idle' | ...
            "current": resolve(arg0(cur)) if cur else None,
            "successful": w.successful_job_count,
            "failed": w.failed_job_count,
        })
    workers.sort(key=lambda x: x["name"])

    started = StartedJobRegistry(queue=queue)
    finished = FinishedJobRegistry(queue=queue)
    failed = FailedJobRegistry(queue=queue)
    deferred = DeferredJobRegistry(queue=queue)

    def sample_list(job_ids, limit=40, with_error=False):
        out = []
        for jid in list(job_ids)[:limit]:
            try:
                j = RQJob.fetch(jid, connection=_redis)
            except Exception:
                continue
            item = dict(resolve(arg0(j)) or {"sample_id": arg0(j)})
            if with_error and j.exc_info:
                item["error"] = j.exc_info.strip().splitlines()[-1][:200]
            out.append(item)
        return out

    return {
        "ok": True,
        "workers": workers,
        "counts": {
            "queued": queue.count,
            "running": started.count,
            "finished": finished.count,
            "failed": failed.count,
            "deferred": deferred.count,
            "workers": len(workers),
        },
        "queued": sample_list(queue.job_ids),
        "failed": sample_list(failed.get_job_ids(), with_error=True),
    }


def run_sample_job(sample_id: int) -> str:
    """RQ task: run the whole pipeline for one barcode and record the result.

    Runs in a pipeline worker process. Opens its own DB session, drives
    ``run_barcode`` into the tmpfs scratch subtree, flushes deliverables, and
    updates the ``job`` row. Never raises out of the worker — failures are recorded
    on the job.
    """
    from sqlalchemy.orm import Session

    from validation_engine import qc as qc_mod
    from validation_engine.config import PipelineConfig
    from validation_engine import pipeline as pl
    from validation_engine.steps import concat as concat_step

    from .db import SessionLocal

    db: Session = SessionLocal()
    try:
        sample = db.get(models.Sample, sample_id)
        if sample is None:
            return "missing-sample"
        run = sample.run
        job = sample.job or models.Job(sample_id=sample.id)
        if job.id is None:
            db.add(job)

        # Guard: only run a still-queued job. If Clear reset it to pending (or a
        # newer Requeue superseded it), skip silently rather than run a stale job.
        if job.id is not None and job.status != models.JOB_QUEUED:
            return "skipped"

        subtree = settings.scratch_dir / f"run{run.id}" / sample.barcode
        subtree.mkdir(parents=True, exist_ok=True)
        (subtree / "_start.json").write_text(json.dumps({"t": time.time()}), encoding="utf-8")

        job.status = models.JOB_RUNNING
        job.worker = _worker_name()
        job.subtree_path = str(subtree)
        job.started_at = models.dt.datetime.now(models.dt.timezone.utc)
        job.error = None
        db.commit()

        sheet = Path(run.sample_sheet_path) if run.sample_sheet_path else None
        config = PipelineConfig(threads=settings.resources.pipeline_threads)

        # Resolve this barcode's raw reads under the run's fastq_pass.
        resolved = concat_step.resolve_input_dir(Path(run.raw_path))
        raw_dir = resolved / sample.barcode
        if not raw_dir.is_dir():
            raise FileNotFoundError(f"barcode dir '{sample.barcode}' not found under {resolved}")

        result = pl.run_barcode(
            sample.barcode, raw_dir, subtree, config, approx_size=sample.approx_size
        )
        if result.status == "error":
            raise RuntimeError(result.error or "pipeline error")

        # QC verdict for this sample.
        verdict = None
        recs = qc_mod.run(subtree, sheet)
        if recs:
            verdict = recs[0].verdict

        deliv = _flush_deliverables(subtree, sample, sheet)

        job.status = models.JOB_DONE
        job.verdict = verdict
        job.length = result.length
        job.circular = result.circular
        job.agreement = result.agreement or None
        job.deliverables_path = str(deliv)
        job.finished_at = models.dt.datetime.now(models.dt.timezone.utc)
        db.commit()
        return "done"
    except Exception as exc:
        db.rollback()
        sample = db.get(models.Sample, sample_id)
        job = sample.job if sample is not None else None
        if job is not None:
            job.status = models.JOB_ERROR
            job.error = f"{type(exc).__name__}: {exc}"
            job.finished_at = models.dt.datetime.now(models.dt.timezone.utc)
            db.commit()
        log.exception("job failed for sample %s", sample_id)
        return "error"
    finally:
        db.close()

"""PlasValidate FastAPI application.

Routes are grouped by actor:
  * public   — login / logout, health, resource split.
  * operator — register runs, assign barcodes to clients, monitor every job.
  * client   — view/download only their own samples' reports.
  * shared   — the report view + report-data + gated downloads (access-checked).

The report itself is rendered by the engine's data-driven generator (reused via
``plasvalidate.reporting``): a live-polling shell while a job runs, a baked
self-contained file once it's done.
"""

from __future__ import annotations

import datetime as dt
import io
import logging
import os
import zipfile
from html import escape
from pathlib import Path
from urllib.parse import quote

from fastapi import Depends, FastAPI, Form, HTTPException, Request, status
from fastapi.responses import (
    FileResponse, HTMLResponse, JSONResponse, RedirectResponse, Response,
)
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates
from sqlalchemy import select
from sqlalchemy.orm import Session
from starlette.exceptions import HTTPException as StarletteHTTPException
from starlette.middleware.sessions import SessionMiddleware

from . import auth, configs as configs_mod, jobs, models, references as references_mod, reporting, services
from .config import settings
from .db import get_session, init_db

log = logging.getLogger("plasvalidate")
_HERE = Path(__file__).resolve().parent

app = FastAPI(title="PlasValidate", version="0.1.0")
# 30-day session cookie; combined with a persisted secret_key (see config.py) a login
# survives both browser restarts and server restarts.
app.add_middleware(
    SessionMiddleware, secret_key=settings.secret_key,
    max_age=30 * 24 * 3600, same_site="lax",
)
app.mount("/static", StaticFiles(directory=str(_HERE / "static")), name="static")
templates = Jinja2Templates(directory=str(_HERE / "templates"))


@app.on_event("startup")
def _startup() -> None:
    settings.ensure_dirs()
    init_db()
    log.info("PlasValidate — %s", settings.resources.summary())
    for w in settings.resources.warnings:
        log.warning("resources: %s", w)
    if settings.secret_is_ephemeral:
        log.warning("session secret is ephemeral (couldn't persist a key) — logins won't "
                    "survive a restart; set PLASVALIDATE_SECRET_KEY or fix data-dir perms")


def _wants_html(request: Request) -> bool:
    """A browser page request (not an /api JSON call)."""
    if request.url.path.startswith("/api/"):
        return False
    return "text/html" in request.headers.get("accept", "")


def _safe_next(target: str | None, default: str) -> str:
    """Only allow same-site relative paths as a redirect target (no open redirect)."""
    if target and target.startswith("/") and not target.startswith("//"):
        return target
    return default


@app.exception_handler(StarletteHTTPException)
async def _auth_aware_errors(request: Request, exc: StarletteHTTPException):
    """Send un-authed browser requests to the login page with a return-to.

    401 → /login?next=<where they were going>. 403 (wrong role) → their landing.
    API/JSON callers still get the normal JSON error so pollers don't get HTML.
    """
    if _wants_html(request):
        if exc.status_code == status.HTTP_401_UNAUTHORIZED:
            nxt = request.url.path + (f"?{request.url.query}" if request.url.query else "")
            return RedirectResponse(f"/login?next={quote(nxt, safe='')}", status_code=302)
        if exc.status_code == status.HTTP_403_FORBIDDEN:
            return RedirectResponse("/", status_code=302)
    return JSONResponse({"detail": exc.detail}, status_code=exc.status_code)


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _elapsed(start, end) -> float | None:
    """Seconds between two timestamps (end defaults to now). Tolerates naive/aware."""
    if start is None:
        return None
    end = end or dt.datetime.now(dt.timezone.utc)
    if start.tzinfo is None:
        start = start.replace(tzinfo=dt.timezone.utc)
    if end.tzinfo is None:
        end = end.replace(tzinfo=dt.timezone.utc)
    return max(0.0, (end - start).total_seconds())


def _job_row(sample: models.Sample) -> dict:
    job = sample.job
    stage = ""
    elapsed = None
    if job and job.status == models.JOB_RUNNING:
        stage = services.current_stage(job.subtree_path)
        elapsed = _elapsed(job.started_at, None)                 # time so far
    elif job and job.status == models.JOB_DONE:
        elapsed = _elapsed(job.started_at, job.finished_at)      # total duration
    return {
        "sample_id": sample.id,
        "run_id": sample.run_id,
        "barcode": sample.barcode,
        "alias": sample.alias,
        "client": sample.client.name if sample.client else None,
        "status": job.status if job else "pending",
        "verdict": job.verdict if job else None,
        "length": job.length if job else None,
        "stage": stage,
        "elapsed": elapsed,
        "eta": None,
        "viewable": bool(job and job.is_viewable),
    }


def _job_duration(job) -> float | None:
    """Total wall-clock of a finished job (None if it isn't done / lacks timestamps)."""
    if job and job.status == models.JOB_DONE and job.started_at and job.finished_at:
        return _elapsed(job.started_at, job.finished_at)
    return None


def _fmt_dur(seconds: float | None) -> str:
    if not seconds:
        return "0s"
    s = int(round(seconds))
    if s >= 3600:
        return f"{s // 3600}h {(s % 3600) // 60}m"
    if s >= 60:
        return f"{s // 60}m {s % 60:02d}s"
    return f"{s}s"


def _run_processing_seconds(run: models.Run) -> float:
    """Total time spent processing this run's samples = sum of per-sample durations
    (finished jobs' full duration + any running job's time so far). With parallel
    workers this exceeds wall-clock — it's cumulative compute, as asked."""
    total = 0.0
    for s in run.samples:
        j = s.job
        if j and j.started_at:
            total += _elapsed(j.started_at, j.finished_at) or 0.0
    return total


def _augment_eta(rows: list[dict], workers: int) -> dict:
    """Fill per-running-job ETAs and compute a batch ETA from finished-job timings.

    ETA = average completed-job duration − time already elapsed. The batch estimate
    spreads the remaining running + pending work across the worker count. Returns
    ``{eta, avg}`` (None if nothing has finished yet to learn a duration from).
    """
    durations = [r["elapsed"] for r in rows
                 if r["status"] == models.JOB_DONE and r["elapsed"]]
    avg = (sum(durations) / len(durations)) if durations else None

    running_remaining = 0.0
    pending = 0
    for r in rows:
        if r["status"] == models.JOB_RUNNING and avg is not None:
            r["eta"] = max(0.0, avg - (r["elapsed"] or 0.0))
            running_remaining += r["eta"]
        elif r["status"] in (models.JOB_PENDING, models.JOB_QUEUED):
            pending += 1

    batch = ((pending * avg + running_remaining) / max(1, workers)) if avg is not None else None
    return {"eta": batch, "avg": round(avg) if avg else None}


def _sample_or_404(db: Session, sample_id: int) -> models.Sample:
    sample = db.get(models.Sample, sample_id)
    if sample is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return sample


# --------------------------------------------------------------------------- #
# public
# --------------------------------------------------------------------------- #
@app.get("/health")
def health() -> dict:
    return {"status": "ok", "version": app.version}


@app.get("/api/resources")
def api_resources() -> dict:
    return settings.resources.as_dict()


@app.get("/", response_class=HTMLResponse)
def index(request: Request, user=Depends(auth.optional_user)):
    if user is None:
        return RedirectResponse("/login", status_code=302)
    return RedirectResponse("/dashboard" if user.is_operator else "/portal", status_code=302)


@app.get("/login", response_class=HTMLResponse)
def login_form(request: Request, next: str = "", user=Depends(auth.optional_user)):
    if user is not None:
        return RedirectResponse(_safe_next(next, "/"), status_code=302)
    return templates.TemplateResponse(request, "login.html", {"error": None, "next": next})


@app.post("/login", response_class=HTMLResponse)
def login(
    request: Request,
    email: str = Form(...),
    password: str = Form(...),
    next: str = Form(""),
    db: Session = Depends(get_session),
):
    user = db.scalar(select(models.User).where(models.User.email == email.strip().lower()))
    if user is None or not auth.verify_password(password, user.password_hash):
        return templates.TemplateResponse(
            request, "login.html", {"error": "Invalid email or password.", "next": next},
            status_code=status.HTTP_401_UNAUTHORIZED,
        )
    auth.login_session(request, user)
    return RedirectResponse(_safe_next(next, "/"), status_code=302)


@app.get("/logout")
def logout(request: Request):
    auth.logout_session(request)
    return RedirectResponse("/login", status_code=302)


# --------------------------------------------------------------------------- #
# operator
# --------------------------------------------------------------------------- #
@app.get("/dashboard", response_class=HTMLResponse)
def dashboard(request: Request, op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    runs = db.scalars(select(models.Run).order_by(models.Run.created_at.desc())).all()
    clients = db.scalars(select(models.Client).order_by(models.Client.name)).all()
    return templates.TemplateResponse(
        request, "dashboard.html",
        {"user": op, "runs": runs, "clients": clients, "configs": configs_mod.list_configs(db),
         "proc": {r.id: _fmt_dur(_run_processing_seconds(r)) for r in runs},
         "resources": settings.resources},
    )


@app.get("/runs/new", response_class=HTMLResponse)
def new_run_form(request: Request, op=Depends(auth.require_operator)):
    return templates.TemplateResponse(request, "new_run.html", {"request": request, "user": op, "error": None})


@app.post("/runs")
def create_run(
    request: Request,
    op=Depends(auth.require_operator),
    name: str = Form(""),
    raw_path: str = Form(...),
    sample_sheet: str = Form(""),
    db: Session = Depends(get_session),
):
    try:
        run, n = services.register_run(
            db, name=name, raw_path=raw_path.strip(),
            sample_sheet=sample_sheet.strip() or None, operator=op,
        )
    except (FileNotFoundError, ValueError) as exc:
        return templates.TemplateResponse(
            request, "new_run.html", {"user": op, "error": str(exc)},
            status_code=status.HTTP_400_BAD_REQUEST,
        )
    log.info("registered run %s (%s) with %d sample(s)", run.id, run.name, n)
    return RedirectResponse(f"/runs/{run.id}", status_code=302)


@app.get("/runs/{run_id}", response_class=HTMLResponse)
def run_detail(run_id: int, request: Request, op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    run = db.get(models.Run, run_id)
    if run is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "run not found")
    clients = db.scalars(select(models.Client).order_by(models.Client.name)).all()
    return templates.TemplateResponse(
        request, "run_detail.html",
        {"user": op, "run": run, "clients": clients,
         "configs": configs_mod.list_configs(db),
         "proc": {run.id: _fmt_dur(_run_processing_seconds(run))}, "error": None},
    )


@app.get("/api/jobs")
def api_jobs(op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    samples = db.scalars(select(models.Sample)).all()
    rows = [_job_row(s) for s in samples]
    eta = _augment_eta(rows, settings.resources.pipeline_workers)
    summary = {
        "total": len(rows),
        "running": sum(1 for r in rows if r["status"] == models.JOB_RUNNING),
        "pending": sum(1 for r in rows if r["status"] in (models.JOB_PENDING, models.JOB_QUEUED)),
        "done": sum(1 for r in rows if r["status"] in (models.JOB_DONE, models.JOB_ERROR)),
        "pipeline_workers": settings.resources.pipeline_workers,
        **eta,
    }
    return JSONResponse({"rows": rows, "summary": summary})


@app.get("/logs", response_class=HTMLResponse)
def logs_page(request: Request, op=Depends(auth.require_operator)):
    return templates.TemplateResponse(
        request, "logs.html", {"user": op, "resources": settings.resources},
    )


@app.get("/api/logs")
def api_logs(op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    samples = {s.id: s for s in db.scalars(select(models.Sample)).all()}

    def resolve(sid):
        if sid is None:
            return None
        s = samples.get(sid)
        return {
            "sample_id": sid,
            "alias": s.alias if s else None,
            "barcode": s.barcode if s else None,
            "run_id": s.run_id if s else None,
        }

    data = jobs.system_status(resolve)
    data["resources"] = settings.resources.as_dict()
    return JSONResponse(data)


@app.post("/purge-queue")
def purge_queue(op=Depends(auth.require_operator)):
    removed = jobs.purge_queue()
    log.info("purged queue: %s", removed)
    return RedirectResponse("/logs", status_code=302)


def _run_detail_error(request: Request, op, db: Session, run_id: int, msg: str):
    run = db.get(models.Run, run_id)
    clients = db.scalars(select(models.Client).order_by(models.Client.name)).all()
    return templates.TemplateResponse(
        request, "run_detail.html",
        {"user": op, "run": run, "clients": clients, "error": msg},
        status_code=status.HTTP_400_BAD_REQUEST,
    )


@app.post("/runs/{run_id}/run")
def run_batch(
    run_id: int,
    request: Request,
    op=Depends(auth.require_operator),
    sample_ids: list[int] = Form(default=[]),
    run_all: str = Form(""),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    try:
        n = services.run_samples(db, run_id, None if run_all else (sample_ids or None))
    except ValueError as exc:
        return _run_detail_error(request, op, db, run_id, str(exc))
    log.info("run %s: queued %d job(s)", run_id, n)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/requeue")
def requeue_batch(
    run_id: int,
    request: Request,
    op=Depends(auth.require_operator),
    sample_ids: list[int] = Form(default=[]),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    try:
        n = services.requeue_samples(db, run_id, sample_ids)
    except ValueError as exc:
        return _run_detail_error(request, op, db, run_id, str(exc))
    log.info("run %s: requeued %d job(s)", run_id, n)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/clear")
def clear_batch(
    run_id: int,
    op=Depends(auth.require_operator),
    sample_ids: list[int] = Form(default=[]),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    services.clear_samples(db, run_id, sample_ids)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/delete-samples")
def delete_samples_batch(
    run_id: int,
    op=Depends(auth.require_operator),
    sample_ids: list[int] = Form(default=[]),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    n = services.delete_samples(db, run_id, sample_ids)
    log.info("run %s: deleted %d sample(s)", run_id, n)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/delete")
def delete_run(run_id: int, op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    services.delete_run(db, run_id)
    log.info("deleted run %s", run_id)
    return RedirectResponse("/dashboard", status_code=302)


@app.post("/runs/{run_id}/bulk-assign")
def bulk_assign_route(
    run_id: int,
    op=Depends(auth.require_operator),
    sample_ids: list[int] = Form(default=[]),
    client: str = Form(""),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    services.bulk_assign(db, sample_ids, client)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/bulk-size")
def bulk_size_route(
    run_id: int,
    request: Request,
    op=Depends(auth.require_operator),
    sample_ids: list[int] = Form(default=[]),
    approx_size: str = Form(""),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    raw = approx_size.strip()
    if raw:
        try:
            size = int(float(raw))
        except ValueError:
            return _run_detail_error(request, op, db, run_id, "Approx size must be a number (bp).")
    else:
        size = None  # empty clears it -> the engine predicts the size
    services.bulk_set_size(db, sample_ids, size)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/bulk-config")
def bulk_config_route(
    run_id: int,
    op=Depends(auth.require_operator),
    sample_ids: list[int] = Form(default=[]),
    configuration_id: str = Form(""),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    cid = int(configuration_id) if configuration_id.strip() else None
    configs_mod.bulk_set_config(db, sample_ids, cid)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/samples/{sample_id}/set-config")
def set_sample_config(
    sample_id: int,
    op=Depends(auth.require_operator),
    configuration_id: str = Form(""),
    rerun: str = Form(""),
    db: Session = Depends(get_session),
):
    """Inline per-sample config assignment (from the row dropdown; AJAX, no redirect).

    ``rerun`` (set when the sample already produced/started a report and the operator
    confirmed) re-queues it under the new config. The queue is checked BEFORE saving so
    a failed rerun doesn't silently leave the sample on a config it hasn't run with.
    """
    cid = int(configuration_id) if configuration_id.strip() else None
    if rerun.strip():
        sample = db.get(models.Sample, sample_id)
        if sample is None:
            return JSONResponse({"ok": False, "error": "sample not found"}, status_code=404)
        if not jobs.queue_available():
            return JSONResponse(
                {"ok": False, "error": "job queue (Redis) not reachable"}, status_code=400)
        configs_mod.bulk_set_config(db, [sample_id], cid)
        try:
            services.requeue_samples(db, sample.run_id, [sample_id])
        except ValueError as exc:
            return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)
        return JSONResponse({"ok": True, "rerun": True})
    configs_mod.bulk_set_config(db, [sample_id], cid)
    return JSONResponse({"ok": True})


# --------------------------------------------------------------------------- #
# configurations (operator) — named pipeline settings assignable to samples
# --------------------------------------------------------------------------- #
def _config_form_values(form) -> tuple[dict, int | None]:
    """Parse the config form: {field_key: value} overrides + default_approx_size."""
    overrides: dict = {}
    for f in configs_mod.FIELDS:
        if f.kind == "bool":
            overrides[f.key] = f.key in form            # checkbox present = enabled
        else:
            raw = (form.get(f.key) or "").strip()
            if raw != "":
                overrides[f.key] = configs_mod.coerce(f, raw)
    approx_raw = (form.get("default_approx_size") or "").strip()
    approx = int(float(approx_raw)) if approx_raw else None
    return overrides, approx


def _configs_view(request: Request, op, db: Session, *, selected=None, is_new: bool = False,
                  prefill: dict | None = None, prefill_approx: int | None = None,
                  error: str | None = None, status_code: int = 200):
    return templates.TemplateResponse(
        request, "configurations.html",
        {"user": op, "configs": configs_mod.list_configs(db),
         "fields": configs_mod.FIELDS, "overrides_of": configs_mod.overrides_of,
         "selected": selected, "is_new": is_new,
         "prefill": prefill or {}, "prefill_approx": prefill_approx, "error": error},
        status_code=status_code,
    )


@app.get("/configurations", response_class=HTMLResponse)
def configurations_page(request: Request, op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    return _configs_view(request, op, db, selected=configs_mod.get_default(db))


@app.get("/configurations/new", response_class=HTMLResponse)
def configurations_new(request: Request, op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    prefill, approx = configs_mod.default_prefill(db)     # new config clones the Default
    return _configs_view(request, op, db, is_new=True, prefill=prefill, prefill_approx=approx)


@app.get("/configurations/{config_id:int}", response_class=HTMLResponse)
def configurations_view(config_id: int, request: Request,
                        op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    sel = db.get(models.Configuration, config_id)
    if sel is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "configuration not found")
    return _configs_view(request, op, db, selected=sel)


@app.post("/configurations")
async def create_configuration(request: Request, op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    form = await request.form()
    overrides, approx = _config_form_values(form)
    try:
        cfg = configs_mod.create_config(db, form.get("name", ""), overrides, approx, form.get("notes"))
    except ValueError as exc:
        return _configs_view(request, op, db, is_new=True, prefill=overrides,
                             prefill_approx=approx, error=str(exc), status_code=400)
    return RedirectResponse(f"/configurations/{cfg.id}", status_code=302)


@app.post("/configurations/{config_id}")
async def update_configuration(config_id: int, request: Request,
                               op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    form = await request.form()
    overrides, approx = _config_form_values(form)
    try:
        configs_mod.update_config(db, config_id, name=form.get("name"), overrides=overrides,
                                  default_approx_size=approx, notes=form.get("notes"))
    except ValueError as exc:
        return _configs_view(request, op, db, selected=db.get(models.Configuration, config_id),
                             error=str(exc), status_code=400)
    return RedirectResponse(f"/configurations/{config_id}", status_code=302)


@app.post("/configurations/{config_id}/delete")
def delete_configuration(config_id: int, request: Request,
                         op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    try:
        configs_mod.delete_config(db, config_id)
    except ValueError as exc:
        return _configs_view(request, op, db, selected=db.get(models.Configuration, config_id),
                             error=str(exc), status_code=400)
    return RedirectResponse("/configurations", status_code=302)


# --------------------------------------------------------------------------- #
# reference library + on-demand reference validation (#4, operator)
# --------------------------------------------------------------------------- #
def _refs_page(request: Request, op, db: Session, error: str | None = None, status_code: int = 200):
    return templates.TemplateResponse(
        request, "references.html",
        {"user": op, "sets": references_mod.list_sets(db), "error": error},
        status_code=status_code,
    )


@app.get("/references", response_class=HTMLResponse)
def references_page(request: Request, op=Depends(auth.require_operator), db: Session = Depends(get_session)):
    return _refs_page(request, op, db)


@app.post("/references")
async def upload_reference_set(request: Request, op=Depends(auth.require_operator),
                               db: Session = Depends(get_session)):
    form = await request.form()

    async def _txt(field):
        f = form.get(field)
        if f is None or isinstance(f, str) or not getattr(f, "filename", ""):
            return None
        data = await f.read()
        return data.decode("utf-8", "replace") if data else None

    full_text = await _txt("full_fasta")
    if not full_text:
        return _refs_page(request, op, db, "A full-reference FASTA file is required.", status_code=400)
    try:
        references_mod.create_set(db, form.get("name", ""), form.get("notes"),
                                  full_text, await _txt("insert_fasta"), await _txt("primers_tsv"))
    except ValueError as exc:
        return _refs_page(request, op, db, str(exc), status_code=400)
    return RedirectResponse("/references", status_code=302)


@app.post("/references/{set_id}/delete")
def delete_reference_set(set_id: int, op=Depends(auth.require_operator),
                         db: Session = Depends(get_session)):
    references_mod.delete_set(db, set_id)
    return RedirectResponse("/references", status_code=302)


@app.get("/samples/{sample_id}/validate", response_class=HTMLResponse)
def validate_pick(sample_id: int, request: Request, op=Depends(auth.require_operator),
                  db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    return templates.TemplateResponse(
        request, "validate_pick.html",
        {"user": op, "sample": sample, "sets": references_mod.list_sets(db), "error": None},
    )


@app.post("/samples/{sample_id}/validate")
def validate_run(sample_id: int, request: Request, op=Depends(auth.require_operator),
                 reference_id: str = Form(""), db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    if not reference_id.strip():
        return templates.TemplateResponse(
            request, "validate_pick.html",
            {"user": op, "sample": sample, "sets": references_mod.list_sets(db),
             "error": "Pick a reference to validate against."}, status_code=400)
    try:
        references_mod.start_validation(db, sample_id, int(reference_id))
    except ValueError as exc:
        return templates.TemplateResponse(
            request, "validate_pick.html",
            {"user": op, "sample": sample, "sets": references_mod.list_sets(db),
             "error": str(exc)}, status_code=400)
    return RedirectResponse(f"/samples/{sample_id}/reference-validation", status_code=302)


@app.get("/samples/{sample_id}/reference-validation", response_class=HTMLResponse)
def ref_validation_list(sample_id: int, request: Request, op=Depends(auth.require_operator),
                        db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    vals = (db.query(models.RefValidation).filter_by(sample_id=sample_id)
            .order_by(models.RefValidation.created_at.desc()).all())
    return templates.TemplateResponse(
        request, "ref_validation.html", {"user": op, "sample": sample, "validations": vals},
    )


@app.post("/samples/{sample_id}/assign")
def assign(
    sample_id: int,
    op=Depends(auth.require_operator),
    client: str = Form(""),
    db: Session = Depends(get_session),
):
    sample = services.assign_client(db, sample_id, client)
    return RedirectResponse(f"/runs/{sample.run_id}", status_code=302)


# --------------------------------------------------------------------------- #
# client
# --------------------------------------------------------------------------- #
@app.get("/portal", response_class=HTMLResponse)
def portal(request: Request, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    if user.is_operator:
        return RedirectResponse("/dashboard", status_code=302)
    samples = db.scalars(
        select(models.Sample).where(models.Sample.client_id == user.client_id)
    ).all() if user.client_id else []
    return templates.TemplateResponse(
        request, "portal.html", {"user": user, "rows": [_job_row(s) for s in samples]},
    )


@app.get("/api/my-jobs")
def api_my_jobs(user=Depends(auth.current_user), db: Session = Depends(get_session)):
    if user.is_operator:
        samples = db.scalars(select(models.Sample)).all()
    elif user.client_id:
        samples = db.scalars(
            select(models.Sample).where(models.Sample.client_id == user.client_id)
        ).all()
    else:
        samples = []
    rows = [_job_row(s) for s in samples]
    _augment_eta(rows, settings.resources.pipeline_workers)
    return JSONResponse({"rows": rows})


# --------------------------------------------------------------------------- #
# shared: report + downloads (access-checked)
# --------------------------------------------------------------------------- #
def _safe_filename(name: str) -> str:
    return "".join(c if (c.isalnum() or c in "._-") else "_" for c in (name or "sample"))


def _inject_report_nav(html: str, sample: models.Sample, user: models.User) -> str:
    """Prepend a portal nav bar (with export actions) to a self-contained report.

    The report is its own HTML document, so we inject a sticky bar + styles right
    after <body>. Hidden when printing.
    """
    back = "/dashboard" if user.is_operator else "/portal"
    sid = sample.id
    nav = (
        '<div class="pv-rnav">'
        f'<a class="pv-back" href="{back}">&larr; Back</a>'
        f'<span class="pv-name">{escape(sample.alias or sample.barcode)}</span>'
        '<span class="pv-sp"></span>'
        '<button type="button" onclick="window.print()">Print / PDF</button>'
        f'<a href="/samples/{sid}/report.html">Save HTML</a>'
        f'<a href="/samples/{sid}/export">Export all</a>'
        '</div>'
        '<style>'
        '.pv-rnav{position:sticky;top:0;z-index:9999;display:flex;align-items:center;gap:12px;'
        'padding:9px 18px;background:#0B6E64;color:#fff;'
        'font:600 13px system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}'
        '.pv-rnav .pv-sp{flex:1}.pv-rnav .pv-name{opacity:.9;font-weight:500}'
        '.pv-rnav a{color:#fff;text-decoration:none}.pv-rnav .pv-back:hover{text-decoration:underline}'
        '.pv-rnav button,.pv-rnav .pv-sp~a{background:#ffffff26;border:1px solid #ffffff40;color:#fff;'
        'padding:5px 12px;border-radius:7px;font:inherit;font-size:12px;cursor:pointer}'
        '.pv-rnav button:hover,.pv-rnav .pv-sp~a:hover{background:#ffffff3d;text-decoration:none}'
        '@media print{.pv-rnav{display:none!important}}'
        '</style>'
    )
    return html.replace("<body>", "<body>" + nav, 1) if "<body>" in html else nav + html


def _static_report_html(sample: models.Sample) -> str:
    """A self-contained, data-baked report (finished bake if present, else a live snapshot)."""
    job = sample.job
    if job and job.status == models.JOB_DONE and job.deliverables_path:
        baked = Path(job.deliverables_path) / "report.html"
        if baked.exists():
            return baked.read_text(encoding="utf-8")
    sheet = Path(sample.run.sample_sheet_path) if sample.run.sample_sheet_path else None
    subtree = Path(job.subtree_path) if (job and job.subtree_path) else None
    if subtree and subtree.exists():
        try:
            data = reporting.extract(subtree, sample.barcode, sheet)
            reporting.add_download_urls(data, sample.id)
            return reporting.build_static(data)
        except Exception:
            pass
    return reporting.build_static({"sample": {"barcode": sample.barcode, "alias": sample.alias},
                                   "progress": [], "_done": False})


@app.get("/samples/{sample_id}/report", response_class=HTMLResponse)
def report(sample_id: int, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    job = sample.job
    if job is None or not job.is_viewable:
        raise HTTPException(status.HTTP_409_CONFLICT, "report not ready")

    if job.status == models.JOB_DONE and job.deliverables_path and \
            (Path(job.deliverables_path) / "report.html").exists():
        html = (Path(job.deliverables_path) / "report.html").read_text(encoding="utf-8")
    else:
        html = reporting.build_live_shell(f"/api/samples/{sample_id}/report-data")
    return HTMLResponse(_inject_report_nav(html, sample, user))


@app.get("/samples/{sample_id}/report.html", response_class=HTMLResponse)
def report_html_download(sample_id: int, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Download the self-contained, interactive report (data baked in, works offline)."""
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    fn = f"{_safe_filename(sample.alias or sample.barcode)}.report.html"
    return HTMLResponse(
        _static_report_html(sample),
        headers={"Content-Disposition": f'attachment; filename="{fn}"'},
    )


@app.get("/samples/{sample_id}/export")
def export_bundle(sample_id: int, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Export the report + all deliverables (FASTA, annotations, VCF, QC) as one zip."""
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    stem = _safe_filename(sample.alias or sample.barcode)

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(f"{stem}/report.html", _static_report_html(sample))
        job = sample.job
        if job and job.deliverables_path:
            ddir = Path(job.deliverables_path)
            if ddir.is_dir():
                for f in sorted(ddir.iterdir()):
                    if f.is_file() and f.name != "report.html":
                        z.write(f, f"{stem}/{f.name}")
    buf.seek(0)
    return Response(
        buf.getvalue(), media_type="application/zip",
        headers={"Content-Disposition": f'attachment; filename="{stem}_validation.zip"'},
    )


@app.get("/api/samples/{sample_id}/report-data")
def report_data(sample_id: int, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    job = sample.job
    sheet = Path(sample.run.sample_sheet_path) if sample.run.sample_sheet_path else None
    subtree = Path(job.subtree_path) if (job and job.subtree_path) else None
    if subtree and subtree.exists():
        try:
            data = reporting.extract(subtree, sample.barcode, sheet)
            reporting.add_download_urls(data, sample.id)
            # Override the report's self-contained ETA guess with the SAME method the
            # dashboard uses (avg finished-job duration − time elapsed), so the live
            # report and the dashboard always show the same number. No finished job to
            # learn from yet -> no ETA (matches the dashboard hiding it).
            if job and job.status == models.JOB_RUNNING:
                durs = [d for s2 in sample.run.samples
                        for d in (_job_duration(s2.job),) if d]
                avg = (sum(durs) / len(durs)) if durs else None
                elapsed = _elapsed(job.started_at, None) or 0.0
                data["eta"] = round(max(0.0, avg - elapsed), 1) if avg is not None else None
            else:
                data["eta"] = None
            return JSONResponse(data)
        except Exception as exc:
            log.warning("report-data extract failed: %s", exc)
    return JSONResponse({"sample": {"barcode": sample.barcode, "alias": sample.alias},
                         "progress": [], "_done": job.status == models.JOB_DONE if job else False})


# Downloadable deliverables: key -> filename builder.
_ARTIFACTS = {
    "report": lambda s: "report.html",
    "fasta": lambda s: f"{s.alias or s.barcode}.final.fasta",
    "gbk": lambda s: f"{s.alias or s.barcode}.annotations.gbk",
    "csv": lambda s: f"{s.alias or s.barcode}.annotations.csv",
    "map": lambda s: f"{s.alias or s.barcode}.plasmid_map.html",
    "vcf": lambda s: f"{s.alias or s.barcode}.variants.vcf",
    "qc": lambda s: "qc_summary.tsv",
}


@app.get("/samples/{sample_id}/download/{artifact}")
def download(sample_id: int, artifact: str, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    if artifact not in _ARTIFACTS:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "unknown artifact")
    job = sample.job
    if job is None or not job.deliverables_path:
        raise HTTPException(status.HTTP_409_CONFLICT, "deliverables not ready")
    filename = _ARTIFACTS[artifact](sample)
    path = Path(job.deliverables_path) / filename
    if not path.exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "artifact not found")

    # In production, let NGINX stream the (auth-checked) file via X-Accel-Redirect.
    xaccel = os.environ.get("PLASVALIDATE_XACCEL_PREFIX")
    if xaccel:
        internal = f"{xaccel.rstrip('/')}/run{sample.run_id}/{sample.barcode}/{filename}"
        headers = {"X-Accel-Redirect": internal, "Content-Disposition": f'attachment; filename="{filename}"'}
        return Response(headers=headers)
    return FileResponse(path, filename=filename)

"""The PlasValidate API, version 1 (1.3.1, P1b): ``/api/v1``.

A LIMS or a script makes a run, uploads its reads, submits it, polls it and fetches the
results with a personal token (api_tokens.py), sent as ``Authorization: Bearer pv_...``. It is
off unless the server turns it on (``PLASVALIDATE_API``). docs/api.md describes every route.

It is a FastAPI app of its own, mounted at ``/api/v1`` at the bottom of app.py, so that:

* its OpenAPI schema (``/api/v1/openapi.json``) lists these routes only, and is served only
  with a token, while the portal's own ``/openapi.json`` and ``/docs`` stay 404;
* every route depends on ``auth.bearer_actor``, which never reads the session cookie (the
  cookie header is also taken out of the request before it gets here);
* errors are JSON, never the portal's HTML pages.

The routes reuse the portal's own code: the same upload streaming, caps and quota (the browser
sends the same multipart body), the same owner checks (another account's run or sample is 404),
the same downloads. A token acts as its account with the owner's and labs' access only, never
a superuser's. There is no delete in version 1, of a run or a sample; an unfinished upload can
be cancelled. Every JSON body carries ``"schema_version": 1``: fields are added to version 1,
never renamed or removed.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from fastapi import Depends, FastAPI, HTTPException, Request, status
from fastapi.exceptions import RequestValidationError
from fastapi.responses import JSONResponse
from sqlalchemy import select
from sqlalchemy.orm import Session
from starlette.exceptions import HTTPException as StarletteHTTPException

from . import __version__, api_tokens, auth, jobs, labs, models, qc_json, services
from .db import get_session

SCHEMA_VERSION = 1
_API_MARK = ".api.json"          # in an upload session the API opened: its name and lab


def _web():
    """The portal app module (it mounts this one at its end, so it is loaded by then)."""
    from . import app as webapp
    return webapp


def _api_validation(job) -> dict | None:
    """A sample's Validation for the API (1.3.5): state, label, reason, notes and insert,
    without the run page's CSS class."""
    v = _web()._validation(job) if job else None
    return {k: val for k, val in v.items() if k != "cls"} if v else None


def _ids_in_range(request: Request) -> None:
    _web()._ids_in_range(request)


api = FastAPI(title="PlasValidate API", version=f"1 (PlasValidate {__version__})",
              openapi_url=None, docs_url=None, redoc_url=None,
              description="Read results and submit runs with a personal token. "
                          "See docs/api.md.",
              servers=[{"url": "/api/v1"}],
              dependencies=[Depends(_ids_in_range), Depends(auth.bearer_actor)])

read = auth.require_scope("read")
submit = auth.require_scope("submit")


@api.exception_handler(StarletteHTTPException)
async def _json_errors(request: Request, exc: StarletteHTTPException):
    body = exc.detail if isinstance(exc.detail, dict) else {"detail": exc.detail}
    return JSONResponse({"schema_version": SCHEMA_VERSION, **body}, status_code=exc.status_code,
                        headers=getattr(exc, "headers", None))


@api.exception_handler(RequestValidationError)
async def _bad_request(request: Request, exc: RequestValidationError):
    fields = ", ".join(".".join(str(p) for p in e.get("loc", ())[1:]) or "body"
                       for e in exc.errors()[:5])
    return JSONResponse({"schema_version": SCHEMA_VERSION,
                         "detail": f"the request is not as expected ({fields})"},
                        status_code=status.HTTP_400_BAD_REQUEST)


def _ok(body: dict, status_code: int = 200) -> JSONResponse:
    return JSONResponse({"schema_version": SCHEMA_VERSION, **body}, status_code=status_code)


def _passthrough(resp) -> JSONResponse:
    """A portal JSON response, with the schema version added."""
    try:
        body = json.loads(bytes(resp.body))
    except (AttributeError, ValueError):
        return resp
    return JSONResponse({"schema_version": SCHEMA_VERSION, **body}, status_code=resp.status_code)


def _iso(t) -> str | None:
    if t is None:
        return None
    return (t if t.tzinfo else t.replace(tzinfo=__import__("datetime").timezone.utc)).isoformat()


class StrippedCookies:
    """The ASGI wrapper app.py mounts: the inner app sees no cookie and an empty session, so
    nothing under /api/v1 can act on a browser's sign-in (the portal's own session is left as
    it was: the outer middleware sees the scope it made)."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] == "http":
            scope = dict(scope, headers=[(k, v) for k, v in scope.get("headers", [])
                                         if k.lower() != b"cookie"], session={})
        await self.app(scope, receive, send)


# --- who -----------------------------------------------------------------------------------

@api.get("/me")
def me(actor: auth.ApiActor = Depends(read), db: Session = Depends(get_session)):
    """The token's account, what it may do and the limits its uploads meet."""
    webapp = _web()
    token = db.get(models.ApiToken, actor.token_id)
    from .config import settings
    return _ok({"email": actor.email, "scopes": sorted(actor.scopes),
                "token": {"name": token.name if token else None,
                          "expires_at": _iso(token.expires_at) if token else None},
                "limits": {"run_bytes": webapp.MAX_RUN_BYTES, "files": webapp.MAX_UPLOAD_FILES,
                           "quota_left_bytes": settings.user_quota_remaining(actor.id),
                           "requests_per_minute": api_tokens.rate_per_min(),
                           "upload_files_per_minute": api_tokens.upload_rate_per_min(),
                           "open_uploads": api_tokens.max_open_uploads()}})


@api.get("/openapi.json", include_in_schema=False)
def openapi(actor: auth.ApiActor = Depends(read)):
    """This API's schema (its routes only), for a token holder."""
    return JSONResponse(api.openapi())


# --- uploads, until they are submitted -------------------------------------------------------

@dataclass
class NewRun:                       # a dataclass body: FastAPI validates it (no extra import)
    name: str = ""
    lab_id: int | None = None


def _open_api_uploads(db: Session, uid: int) -> int:
    from .config import settings
    root = settings.user_uploads_dir(uid)
    if not root.is_dir():
        return 0
    webapp = _web()
    return sum(1 for d in root.glob("session-*")
               if (d / _API_MARK).is_file() and not webapp._is_run_upload(db, d))


def _session(actor, upload_id: str) -> Path:
    """The upload session *upload_id* of this account, or 404."""
    base = _web()._upload_session_dir(actor.id, upload_id)
    if not (base / _API_MARK).is_file():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload not found")
    return base


@api.post("/runs", status_code=201)
def create_run(body: NewRun, actor: auth.ApiActor = Depends(submit),
               db: Session = Depends(get_session)):
    """Start an upload: answers its ``upload_id``. The run exists once it is submitted."""
    webapp = _web()
    lab_id = None
    if body.lab_id is not None:
        try:
            lab_id = labs.check_lab_choice(db, actor, body.lab_id)
        except ValueError as exc:
            raise HTTPException(status.HTTP_400_BAD_REQUEST, str(exc))
    if _open_api_uploads(db, actor.id) >= api_tokens.max_open_uploads():
        raise HTTPException(status.HTTP_409_CONFLICT,
                            f"{api_tokens.max_open_uploads()} uploads are open already: "
                            "submit or cancel one first")
    resp = webapp.create_upload_session(op=actor)
    upload_id = json.loads(bytes(resp.body))["token"]
    base = webapp._upload_session_dir(actor.id, upload_id)
    name = " ".join((body.name or "").split())[:300]
    (base / _API_MARK).write_text(json.dumps({"name": name, "lab_id": lab_id}), encoding="utf-8")
    return _ok({"upload_id": upload_id, "state": "uploading", "name": name,
                "files_url": f"/api/v1/uploads/{upload_id}/files",
                "idle_expiry_hours": services.ORPHAN_UPLOAD_AGE // 3600}, 201)


@api.post("/uploads/{upload_id}/files")
async def upload_file(upload_id: str, request: Request, actor: auth.ApiActor = Depends(submit),
                      db: Session = Depends(get_session)):
    """One reads file, as the browser sends it: multipart, a ``relpath`` field (its path in
    the run folder, e.g. ``fastq_pass/barcode01/reads_0.fastq.gz``) and the ``file``."""
    if _web()._is_run_upload(db, _session(actor, upload_id)):
        raise HTTPException(status.HTTP_409_CONFLICT, "already submitted")
    return _passthrough(await _web().upload_run_file(upload_id, request, op=actor))


@api.post("/uploads/{upload_id}/sample-sheet")
async def upload_sheet(upload_id: str, request: Request, actor: auth.ApiActor = Depends(submit)):
    """The run's sample sheet (CSV), multipart ``file``."""
    _session(actor, upload_id)
    return _passthrough(await _web().upload_run_sheet(upload_id, request, op=actor))


@api.post("/uploads/{upload_id}/references")
async def upload_design(upload_id: str, request: Request, actor: auth.ApiActor = Depends(submit)):
    """One design file (FASTA or GenBank) to check the samples against, multipart ``file``."""
    _session(actor, upload_id)
    return _passthrough(await _web().upload_run_references(upload_id, request, op=actor))


@api.get("/uploads/{upload_id}")
def upload_state(upload_id: str, actor: auth.ApiActor = Depends(submit),
                 db: Session = Depends(get_session)):
    """The files the upload holds (to resume one), until it is submitted."""
    _session(actor, upload_id)
    return _passthrough(_web().upload_status(upload_id, op=actor, db=db))


@api.delete("/uploads/{upload_id}")
def upload_cancel(upload_id: str, actor: auth.ApiActor = Depends(submit),
                  db: Session = Depends(get_session)):
    """Cancel an unfinished upload: its files are deleted. A submitted one is a run, and runs
    are not deleted over the API."""
    _session(actor, upload_id)
    return _passthrough(_web().cancel_upload(upload_id, op=actor, db=db))


@dataclass
class Submit:
    crosscheck: bool = True
    auto_validate: bool = True
    reference_set_id: int | None = None
    keep_results_days: int | None = None
    notify: bool = False


@api.post("/uploads/{upload_id}/submit", status_code=202)
def upload_submit(upload_id: str, body: Submit, actor: auth.ApiActor = Depends(submit),
                  db: Session = Depends(get_session)):
    """Make the upload a run and queue every sample: answers ``run_id``."""
    webapp = _web()
    from . import mail
    base = _session(actor, upload_id)
    if webapp._is_run_upload(db, base):
        raise HTTPException(status.HTTP_409_CONFLICT, "already submitted")
    mark = json.loads((base / _API_MARK).read_text(encoding="utf-8") or "{}")
    rs = None
    if body.reference_set_id is not None:
        rs = db.get(models.ReferenceSet, body.reference_set_id)
        if not webapp._may_use_set(db, actor, rs):
            raise HTTPException(status.HTTP_404_NOT_FOUND, "reference set not found")
    offered = [v for v, _l in services.results_choices()]
    if body.keep_results_days is not None and body.keep_results_days not in offered:
        raise HTTPException(status.HTTP_400_BAD_REQUEST,
                            "keep_results_days: choose one of the times offered. Offered: "
                            + ", ".join(str(v) for v in offered))
    if not jobs.queue_available():
        raise HTTPException(status.HTTP_503_SERVICE_UNAVAILABLE, "the job queue isn't reachable; "
                            "try again shortly")
    resp = webapp.finalize_upload(upload_id, op=actor, name=mark.get("name") or "", db=db)
    result = json.loads(bytes(resp.body))
    if resp.status_code != 200 or not result.get("ok"):
        return _ok({"detail": result.get("error") or "the upload couldn't be made a run",
                    "keep": bool(result.get("keep"))}, resp.status_code)
    run = db.get(models.Run, result["run_id"])
    run.crosscheck, run.auto_validate = bool(body.crosscheck), bool(body.auto_validate)
    if rs is not None:
        from . import references as references_mod
        references_mod.use_set(db, run, rs)
    run.lab_id = mark.get("lab_id")
    run.notify_email = actor.email if (body.notify and mail.enabled()) else None
    db.commit()
    if body.keep_results_days is not None:          # offered (checked above); a new run
        services.set_retention(db, run, results_days=body.keep_results_days, actor=actor)
    try:
        n = services.submit_run(db, run.id)
    except ValueError as exc:
        raise HTTPException(status.HTTP_503_SERVICE_UNAVAILABLE, str(exc))
    return _ok({"run_id": run.id, "queued": n, "run_url": f"/runs/{run.id}",
                "status_url": f"/api/v1/runs/{run.id}"}, 202)


# --- runs and samples ------------------------------------------------------------------------

def _counts(run: models.Run) -> dict:
    c = {"pending": 0, "queued": 0, "running": 0, "done": 0, "error": 0}
    for s in run.samples:
        st = s.job.status if s.job else models.JOB_PENDING
        c[st] = c.get(st, 0) + 1
    return c


def _state(counts: dict) -> str:
    if counts.get("running"):
        return "running"
    if counts.get("queued") or counts.get("pending"):
        return "queued"
    return "finished"


def _run_brief(run: models.Run) -> dict:
    counts = _counts(run)
    return {"id": run.id, "token": run.token, "name": run.name, "created_at": _iso(run.created_at),
            "status": _state(counts), "counts": counts}


@api.get("/runs")
def list_runs(limit: int = 50, before: int | None = None, actor: auth.ApiActor = Depends(read),
              db: Session = Depends(get_session)):
    """The runs this account can see (its own and its labs'), newest first, ``limit`` at a
    time (at most 200); ``next`` is the ``before`` for the page after."""
    limit = max(1, min(int(limit), 200))
    q = (select(models.Run).where(models.Run.submitted.is_(True),
                                  models.Run.is_archived.is_(False),
                                  labs.visible(models.Run.owner_id, models.Run.lab_id, db, actor))
         .order_by(models.Run.id.desc()).limit(limit + 1))
    if before is not None:
        q = q.where(models.Run.id < before)
    runs = db.scalars(q).all()
    more = len(runs) > limit
    runs = runs[:limit]
    return _ok({"runs": [_run_brief(r) for r in runs],
                "next": runs[-1].id if more and runs else None})


def _sample_brief(s: models.Sample) -> dict:
    job = s.job
    return {"id": s.id, "barcode": s.barcode, "alias": s.alias, "role": s.role or "sample",
            "status": job.status if job else models.JOB_PENDING,
            "verdict": job.verdict if job else None,
            # 1.3.5: the QC verdict no longer counts the design ("verdict" is the same, kept
            # for one release), and the comparison with the design is the validation
            "qc_verdict": job.verdict if job else None,
            "validation": _api_validation(job),
            "reason": job.verdict_reason if job else None,
            "length": job.length if job else None,
            "url": f"/api/v1/samples/{s.id}"}


@api.get("/runs/{run_id}")
def get_run(run_id: int, actor: auth.ApiActor = Depends(read), db: Session = Depends(get_session)):
    """One run: its state, each sample's verdict, and when its results and reads go."""
    webapp = _web()
    run = webapp._owned_run(db, run_id, actor)
    if not run.submitted:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    counts = _counts(run)
    return _ok({**_run_brief(run), "submitted": run.submitted,
                "crosscheck_pending": services.crosscheck_pending(run),
                "results_expire_at": webapp._run_expiry_iso(run),
                "reads_expire_at": webapp._input_expiry_iso(run),
                "reads_deleted_at": _iso(run.reads_deleted_at),
                "status": _state(counts),
                "samples": [_sample_brief(s) for s in run.samples]})


# What a sample's files are called here, and how they are found: the portal's own downloads,
# and the two JSON files.
_FILES = ("report", "fasta", "gbk", "csv", "vcf", "differences", "design", "qc_summary")


def _deliverables(s: models.Sample) -> Path | None:
    return _web()._deliverables_dir(s)


def _provenance(s: models.Sample) -> Path | None:
    d = _deliverables(s)
    if d is None:
        return None
    p = d / f"{_web()._alias_stem(s)}.provenance.json"
    return p if p.is_file() else None


def _file_urls(s: models.Sample) -> dict:
    webapp = _web()
    d = _deliverables(s)
    if d is None or s.job is None or not s.job.is_viewable:
        return {}
    out = {}
    for key in _FILES:
        src = "qc" if key == "qc_summary" else key
        if (d / webapp._ARTIFACTS[src](s)).is_file():
            out[key] = f"/api/v1/samples/{s.id}/files/{key}"
    if (d / qc_json.FILENAME).is_file() or (d / "qc_summary.tsv").is_file():
        out["qc"] = f"/api/v1/samples/{s.id}/files/qc"
    if _provenance(s) is not None:
        out["provenance"] = f"/api/v1/samples/{s.id}/files/provenance"
    return out


@api.get("/samples/{sample_id}")
def get_sample(sample_id: int, actor: auth.ApiActor = Depends(read),
               db: Session = Depends(get_session)):
    """One sample: its verdict and reasons, what was measured, its check against its design,
    and links to its files."""
    webapp = _web()
    s = webapp._owned_sample(db, sample_id, actor)
    if not s.run.submitted:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    job = s.job
    rec = qc_json.load(_deliverables(s), s.barcode) if job is not None and job.is_viewable else None
    measured = dict((rec or {}).get("measured") or {})
    if job is not None:
        measured.setdefault("length", job.length)
        measured.setdefault("circular", job.circular)
        measured.update({"length_range": job.length_range, "agreement": job.agreement,
                         "polish": {"subs": job.refine_subs, "inserted_bp": job.refine_inserted_bp,
                                    "deleted_bp": job.refine_deleted_bp}})
    reasons = (rec or {}).get("reasons")
    if reasons is None:
        reasons = [r for r in ((job.verdict_reason or "").split("; ") if job else []) if r]
    return _ok({"id": s.id, "run_id": s.run_id, "barcode": s.barcode, "alias": s.alias,
                "role": s.role or "sample",
                "status": job.status if job else models.JOB_PENDING,
                "verdict": job.verdict if job else None, "reasons": reasons,
                "qc_verdict": job.verdict if job else None,
                "validation": _api_validation(job),
                "qc_steps": webapp._qc_steps(job),
                "measured": measured,
                "reference": webapp._ref_result(job),
                "error": jobs.public_error(job.error) if job else None,
                "started_at": _iso(job.started_at) if job else None,
                "finished_at": _iso(job.finished_at) if job else None,
                "plasvalidate_version": __version__,
                "files": _file_urls(s)})


@api.get("/samples/{sample_id}/files/{name}")
def get_file(sample_id: int, name: str, actor: auth.ApiActor = Depends(read),
             db: Session = Depends(get_session)):
    """One of the sample's files (names as in its ``files``)."""
    webapp = _web()
    s = webapp._owned_sample(db, sample_id, actor)
    if not s.run.submitted or s.job is None or not s.job.is_viewable:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    if name == "qc":
        rec = qc_json.load(_deliverables(s), s.barcode)
        if rec is None:
            raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
        return JSONResponse(rec, headers={"Content-Disposition": webapp._attachment(
            f"{webapp._alias_stem(s)}.qc.json")})
    if name == "provenance":
        p = _provenance(s)
        if p is None:
            raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
        from fastapi.responses import FileResponse
        return FileResponse(p, media_type="application/json", filename=p.name)
    if name not in _FILES:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return webapp._serve_artifact(s, "qc" if name == "qc_summary" else name)

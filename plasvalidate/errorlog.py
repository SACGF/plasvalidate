"""The admin error log: every ERROR the website and the pipeline workers log, kept in the
database for KEEP_DAYS and shown on the superuser /admin/errors page, beside the samples whose
job failed.

The service's journal has the same lines, but reading it needs a shell on the server. A
handler on the root logger (and on the server loggers that don't pass their records up to it)
copies each ERROR record into an ErrorEvent row: when, which process, where in the code, the
message and the traceback. Passwords in URLs and ``password=``-style values are masked first.

Logging must never fail what logged it, so a record that can't be stored is dropped: storing
uses its own short-lived connection with a 2 s lock wait, at most PER_MINUTE records a minute
are stored per process (the page says how many were left out), and after a failed write the
handler stops trying for a minute.
"""

from __future__ import annotations

import datetime as dt
import logging
import os
import re
import sys
import threading
import time
import traceback as tb_mod

from sqlalchemy import delete, func, select
from sqlalchemy.orm import Session

from . import __version__, models

KEEP_DAYS = 30
MAX_ROWS = 10_000            # a flood can't fill the disk: the oldest go first
PER_MINUTE = 60
_MESSAGE_CHARS = 4_000
_TRACEBACK_CHARS = 20_000
_PAUSE_AFTER_FAILURE = 60.0

# loggers that don't pass their records up to the root logger, so get the handler themselves
_SERVER_LOGGERS = ("uvicorn.error", "gunicorn.error", "rq.worker")

_SECRETS = (
    (re.compile(r"(\b[a-z][a-z0-9+.-]*://[^\s/:@]*:)[^\s@/]+@", re.I), r"\1***@"),
    (re.compile(r"(?i)\b(password|passwd|secret|token|api_key|client_secret)=([^\s&,;]+)"),
     r"\1=***"),
)


def redact(text: str | None) -> str:
    """*text* with URL passwords and ``password=...``-style values replaced by ``***``."""
    if not text:
        return ""
    for pattern, repl in _SECRETS:
        text = pattern.sub(repl, text)
    return text


def _clip(text: str, limit: int) -> str:
    return text if len(text) <= limit else text[:limit] + f"\n... ({len(text) - limit} more characters)"


_engine = None


def _store_engine():
    """An engine of its own, with no pool (each record opens and closes its connection, so a
    forked worker never shares one) and a short lock wait, so a busy database delays the code
    that logged by 2 s at most."""
    global _engine
    if _engine is None:
        from sqlalchemy import create_engine
        from sqlalchemy.pool import NullPool

        from .config import settings
        url = settings.database_url
        args = {"timeout": 2, "check_same_thread": False} if url.startswith("sqlite") else \
            {"connect_timeout": 2}
        _engine = create_engine(url, connect_args=args, poolclass=NullPool, future=True)
    return _engine


class DatabaseHandler(logging.Handler):
    """Copies ERROR (and CRITICAL) records into the error_event table."""

    def __init__(self, kind: str):
        super().__init__(logging.ERROR)
        self.kind = kind                    # "web" or "worker"
        self._busy = threading.local()
        self._last = None                   # the record last seen (it can come by two loggers)
        self._minute = 0
        self._stored = 0
        self._dropped = 0
        self._paused_until = 0.0

    def emit(self, record: logging.LogRecord) -> None:   # called with self.lock held
        if getattr(self._busy, "on", False) or record is self._last:
            return
        self._last = record
        now = time.time()
        if now < self._paused_until:
            return
        minute = int(now // 60)
        if minute != self._minute:
            self._minute, self._stored = minute, 0
        if self._stored >= PER_MINUTE:
            self._dropped += 1
            return
        self._busy.on = True
        try:
            message = redact(record.getMessage())
            trace = None
            if record.exc_info and record.exc_info[0] is not None:
                trace = "".join(tb_mod.format_exception(*record.exc_info))
            elif record.exc_text:
                trace = record.exc_text
            if record.stack_info:
                trace = (trace + "\n" if trace else "") + record.stack_info
            if self._dropped:
                message += (f"\n({self._dropped} more errors from this process in the minute "
                            "before were not stored)")
            row = models.ErrorEvent(
                at=dt.datetime.fromtimestamp(record.created, dt.timezone.utc),
                level=record.levelname[:10], process=f"{self.kind} {os.getpid()}"[:40],
                logger=record.name[:100],
                origin=f"{record.module}:{record.funcName}:{record.lineno}"[:200],
                message=_clip(message, _MESSAGE_CHARS),
                traceback=_clip(redact(trace), _TRACEBACK_CHARS) if trace else None,
                version=__version__)
            with Session(_store_engine()) as db:
                db.add(row)
                db.commit()
            self._stored += 1
            self._dropped = 0
        except Exception:                   # never fail the caller, never log about it
            self._paused_until = now + _PAUSE_AFTER_FAILURE
        finally:
            self._busy.on = False

    def handleError(self, record) -> None:  # noqa: N802 - logging's name
        pass


class _Stderr(logging.StreamHandler):
    """What Python prints with when no handler is configured (logging.lastResort): WARNING and
    up, the bare message, to whatever sys.stderr is at the time."""

    def __init__(self):
        super().__init__()
        self.setLevel(logging.WARNING)

    @property
    def stream(self):
        return sys.stderr

    @stream.setter
    def stream(self, _value):
        pass


_handler: DatabaseHandler | None = None


def install(kind: str) -> DatabaseHandler:
    """Start copying this process's ERROR records to the error log (once per process).

    With no handler configured, Python prints warnings to stderr itself (the journal keeps
    them); adding this one would stop that, so a stderr handler that prints the same goes on
    with it."""
    global _handler
    if _handler is not None:
        return _handler
    root = logging.getLogger()
    if not root.handlers:
        root.addHandler(_Stderr())
    _handler = DatabaseHandler(kind)
    root.addHandler(_handler)
    for name in _SERVER_LOGGERS:
        logging.getLogger(name).addHandler(_handler)
    return _handler


def prune(db: Session, keep_days: int = KEEP_DAYS, max_rows: int = MAX_ROWS) -> int:
    """Delete errors older than *keep_days*, then all but the newest *max_rows*."""
    cutoff = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=keep_days)
    n = db.execute(delete(models.ErrorEvent).where(models.ErrorEvent.at < cutoff)).rowcount or 0
    edge = db.scalar(select(models.ErrorEvent.id).order_by(models.ErrorEvent.id.desc())
                     .offset(max_rows).limit(1))
    if edge is not None:
        n += db.execute(delete(models.ErrorEvent).where(models.ErrorEvent.id <= edge)).rowcount or 0
    db.commit()
    return n


def _aware(t: dt.datetime | None) -> dt.datetime | None:
    if t is not None and t.tzinfo is None:
        t = t.replace(tzinfo=dt.timezone.utc)      # SQLite stores naive
    return t


def app_errors(db: Session, *, limit: int = 300) -> list[dict]:
    rows = db.scalars(select(models.ErrorEvent).order_by(models.ErrorEvent.at.desc(),
                                                         models.ErrorEvent.id.desc())
                      .limit(limit)).all()
    return [{"kind": "app", "at": _aware(e.at), "level": e.level, "process": e.process,
             "logger": e.logger, "origin": e.origin, "message": e.message,
             "traceback": e.traceback, "version": e.version} for e in rows]


def failed_samples(db: Session, *, days: int = KEEP_DAYS, limit: int = 300) -> list[dict]:
    """Samples whose pipeline job errored (or timed out) in the last *days*, newest first."""
    cutoff = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=days)
    when = func.coalesce(models.Job.finished_at, models.Job.started_at, models.Job.queued_at)
    q = (select(models.Job, models.Sample, models.Run, models.User)
         .join(models.Sample, models.Sample.id == models.Job.sample_id)
         .join(models.Run, models.Run.id == models.Sample.run_id)
         .outerjoin(models.User, models.User.id == models.Run.owner_id)
         .where(models.Job.status == models.JOB_ERROR)
         .where((when >= cutoff) | (when.is_(None)))
         .order_by(when.desc()).limit(limit))
    out = []
    for job, sample, run, owner in db.execute(q).all():
        out.append({"kind": "sample", "at": _aware(job.finished_at or job.started_at or job.queued_at),
                    "run_id": run.id, "run_name": run.name, "alias": sample.alias,
                    "barcode": sample.barcode, "owner": owner.email if owner else None,
                    "stage": job.stage, "message": redact(job.error) or "(no message recorded)"})
    return out


def counts(db: Session, hours: int = 24) -> dict:
    """How many errors, and failed samples, in the last *hours*."""
    since = dt.datetime.now(dt.timezone.utc) - dt.timedelta(hours=hours)
    when = func.coalesce(models.Job.finished_at, models.Job.started_at)
    return {
        "app": db.scalar(select(func.count()).select_from(models.ErrorEvent)
                         .where(models.ErrorEvent.at >= since)) or 0,
        "samples": db.scalar(select(func.count()).select_from(models.Job)
                             .where(models.Job.status == models.JOB_ERROR, when >= since)) or 0,
    }

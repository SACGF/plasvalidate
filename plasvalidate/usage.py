"""Usage statistics that outlive the purge: how many runs, samples and validations, the verdict
mix, the errors, how long samples waited and ran.

Runs, samples and jobs are deleted after their retention, so counting rows can't say what the
server has done. Each event writes one UsageEvent row instead, naming no one (the day, never
the time; no account, run, IP address, file name or sequence), and nothing deletes them. The
superuser /admin/usage page and ``plasvalidate usage`` read them back as a table per day.

A failure to record never fails what is being recorded: it is logged and dropped.
"""

from __future__ import annotations

import csv
import datetime as dt
import io
import logging
import statistics
from collections import Counter

from sqlalchemy import select
from sqlalchemy.orm import Session

from . import __version__, models

log = logging.getLogger(__name__)

ACCOUNT_CREATED = "account_created"
RUN_SUBMITTED = "run_submitted"
SAMPLE_DONE = "sample_done"
SAMPLE_ERROR = "sample_error"
VALIDATION_DONE = "validation_done"
VALIDATION_ERROR = "validation_error"
UPLOAD_CANCELLED = "upload_cancelled"

# the daily table's columns, in order, with their headings
COLUMNS = (
    ("day", "Day"),
    ("accounts", "Accounts made"),
    ("runs", "Runs"),
    ("runs_no_login", "of them no-login"),
    ("samples_submitted", "Samples submitted"),
    ("samples_done", "Samples finished"),
    ("pass", "PASS"),
    ("warn", "WARN"),
    ("fail", "FAIL"),
    ("samples_error", "Samples failed"),
    ("validations", "Validations"),
    ("validations_error", "Validations failed"),
    ("uploads_cancelled", "Uploads cancelled"),
    ("median_wait_min", "Median wait (min)"),
    ("median_run_min", "Median run (min)"),
)


def _today() -> str:
    return dt.datetime.now(dt.timezone.utc).date().isoformat()


def _seconds(start, end) -> int | None:
    if start is None or end is None:
        return None
    if start.tzinfo is None:
        start = start.replace(tzinfo=dt.timezone.utc)      # SQLite stores naive
    if end.tzinfo is None:
        end = end.replace(tzinfo=dt.timezone.utc)
    return max(0, round((end - start).total_seconds()))


def record(db: Session, event: str, **fields) -> None:
    """Add one event and commit it. Call it after the caller's own commit: a failure rolls
    back only this row."""
    try:
        db.add(models.UsageEvent(day=_today(), event=event, version=__version__, **fields))
        db.commit()
    except Exception as exc:
        db.rollback()
        log.warning("usage event %s not recorded: %s", event, exc)


def _signed_in(run) -> bool | None:
    from .services import is_anonymous_run
    try:
        return not is_anonymous_run(run)
    except Exception:
        return None


def record_run(db: Session, run, n_samples: int) -> None:
    record(db, RUN_SUBMITTED, signed_in=_signed_in(run), n_samples=n_samples)


def record_sample(db: Session, sample, job, *, error: str | None = None,
                  finished_at=None) -> None:
    """A sample's job ended: done (its verdict and size) or, with *error* or an errored job,
    failed (the kind of error). The watchdog, which ends jobs by an UPDATE, passes the error
    and the time."""
    try:
        from .jobs import explain_error
        failed = error is not None or job.status != models.JOB_DONE
        fields = dict(
            signed_in=_signed_in(sample.run),
            queue_wait_s=_seconds(job.queued_at, job.started_at),
            run_s=_seconds(job.started_at, finished_at or job.finished_at),
        )
        if failed:
            fields["error_class"] = (explain_error(error or job.error) or {}).get("headline")
        else:
            fields.update(verdict=job.verdict,
                          size_kb=round(job.length / 1000) if job.length else None)
    except Exception as exc:
        log.warning("usage event for sample not recorded: %s", exc)
        return
    record(db, SAMPLE_ERROR if failed else SAMPLE_DONE, **fields)


def record_validation(db: Session, v, *, error: str | None = None) -> None:
    if error is None and v.status == models.JOB_DONE:
        record(db, VALIDATION_DONE, verdict=v.verdict)
    else:
        from .jobs import explain_error
        record(db, VALIDATION_ERROR,
               error_class=(explain_error(error or v.error) or {}).get("headline"))


def events(db: Session, since: str | None = None, until: str | None = None):
    """The events from *since* to *until* (YYYY-MM-DD, both included), oldest first."""
    q = select(models.UsageEvent).order_by(models.UsageEvent.day, models.UsageEvent.id)
    if since:
        q = q.where(models.UsageEvent.day >= since)
    if until:
        q = q.where(models.UsageEvent.day <= until)
    return db.scalars(q).all()


def _minutes(values: list[int]) -> float | None:
    return round(statistics.median(values) / 60, 1) if values else None


def _row(day: str, evs) -> dict:
    c = Counter(e.event for e in evs)
    done = [e for e in evs if e.event == SAMPLE_DONE]
    verdicts = Counter(e.verdict for e in done)
    finished = [e for e in evs if e.event in (SAMPLE_DONE, SAMPLE_ERROR)]
    runs = [e for e in evs if e.event == RUN_SUBMITTED]
    return {
        "day": day,
        "accounts": c[ACCOUNT_CREATED],
        "runs": len(runs),
        "runs_no_login": sum(1 for e in runs if e.signed_in is False),
        "samples_submitted": sum(e.n_samples or 0 for e in runs),
        "samples_done": len(done),
        "pass": verdicts["PASS"], "warn": verdicts["WARN"], "fail": verdicts["FAIL"],
        "samples_error": c[SAMPLE_ERROR],
        "validations": c[VALIDATION_DONE],
        "validations_error": c[VALIDATION_ERROR],
        "uploads_cancelled": c[UPLOAD_CANCELLED],
        "median_wait_min": _minutes([e.queue_wait_s for e in finished
                                     if e.queue_wait_s is not None]),
        "median_run_min": _minutes([e.run_s for e in finished if e.run_s is not None]),
    }


def daily(db: Session, since: str | None = None, until: str | None = None) -> list[dict]:
    """One row per day that had any event (COLUMNS), oldest first."""
    by_day: dict[str, list] = {}
    for e in events(db, since, until):
        by_day.setdefault(e.day, []).append(e)
    return [_row(day, evs) for day, evs in by_day.items()]


def summary(db: Session, since: str | None = None, until: str | None = None) -> dict:
    """The whole period: its totals (a COLUMNS row, day = the period), the errors by kind
    and the finished plasmids by size."""
    evs = events(db, since, until)
    first, last = (evs[0].day, evs[-1].day) if evs else (since or "", until or "")
    sizes: Counter = Counter()
    for e in evs:
        if e.event == SAMPLE_DONE and e.size_kb is not None:
            sizes["under 5 kb" if e.size_kb < 5 else "5 to 10 kb" if e.size_kb < 10
                  else "10 to 20 kb" if e.size_kb < 20 else "20 kb or more"] += 1
    return {
        "totals": _row(f"{first} to {last}" if first != last else first, evs),
        "errors": Counter(e.error_class or "unknown" for e in evs
                          if e.event in (SAMPLE_ERROR, VALIDATION_ERROR)).most_common(),
        "sizes": [(k, sizes[k]) for k in ("under 5 kb", "5 to 10 kb", "10 to 20 kb",
                                          "20 kb or more") if sizes[k]],
        "first": first, "last": last,
    }


def daily_csv(rows: list[dict]) -> str:
    out = io.StringIO()
    w = csv.writer(out)
    w.writerow([key for key, _ in COLUMNS])
    for r in rows:
        w.writerow(["" if r[key] is None else r[key] for key, _ in COLUMNS])
    return out.getvalue()


def check_day(text: str | None) -> str | None:
    """A YYYY-MM-DD date, or None for blank; ValueError otherwise."""
    if not text or not text.strip():
        return None
    return dt.date.fromisoformat(text.strip()).isoformat()

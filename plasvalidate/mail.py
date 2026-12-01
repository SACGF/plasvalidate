"""Optional email: a run finished, and a run's results are about to be deleted (C9).

Off unless the server is given an SMTP server (PLASVALIDATE_SMTP_URL, e.g.
``smtp://user:password@host:587`` for STARTTLS or ``smtps://...:465``), the address
mail comes from (PLASVALIDATE_MAIL_FROM) and its own public address (PLASVALIDATE_BASE_URL),
which the links need. A run gets mail only if someone asked for it: the "Email me when it
finishes" box on the configure screen (the owner's address), or the optional address on the
no-login page. That address is kept on the run (Run.notify_email) and deleted with it.

Two messages, each sent once: when the run's last sample finishes (the verdicts tally and the
link), and 3 days before its results are deleted (with the Export link). Neither carries any
sequence. Each address gets at most MAX_PER_HOUR messages an hour. Sending never fails what
triggered it: a failure is logged and retried on the next watchdog tick.
"""

from __future__ import annotations

import datetime as dt
import json
import logging
import os
import smtplib
import time
from email.message import EmailMessage
from urllib.parse import unquote, urlsplit

from sqlalchemy import select, update
from sqlalchemy.orm import Session

from . import models

log = logging.getLogger(__name__)

REMIND_DAYS = 3
MAX_PER_HOUR = 10
_sent: dict[str, list[float]] = {}          # address -> send times this hour (this process)


def _config() -> tuple[str, str, str] | None:
    from .config import settings
    url = os.environ.get("PLASVALIDATE_SMTP_URL", "").strip()
    sender = os.environ.get("PLASVALIDATE_MAIL_FROM", "").strip()
    if not (url and sender and settings.base_url):
        return None
    return url, sender, settings.base_url


def enabled() -> bool:
    return _config() is not None


def _allowed(address: str) -> bool:
    now = time.time()
    recent = [t for t in _sent.get(address, []) if now - t < 3600]
    _sent[address] = recent
    if len(recent) >= MAX_PER_HOUR:
        return False
    recent.append(now)
    return True


def send(to: str, subject: str, body: str) -> bool:
    """Send one plain-text message; False if mail is off, the address is over its hourly
    limit, or the server refused it (logged, without the password)."""
    cfg = _config()
    if cfg is None or not to:
        return False
    url, sender, _base = cfg
    if not _allowed(to.lower()):
        log.warning("mail to an address skipped: over %d an hour", MAX_PER_HOUR)
        return False
    parts = urlsplit(url)
    msg = EmailMessage()
    msg["From"], msg["To"], msg["Subject"] = sender, to, subject
    msg.set_content(body)
    try:
        if parts.scheme == "smtps":
            server = smtplib.SMTP_SSL(parts.hostname, parts.port or 465, timeout=30)
        else:
            server = smtplib.SMTP(parts.hostname, parts.port or 587, timeout=30)
        with server:
            if parts.scheme != "smtps" and (parts.port or 587) != 25:
                server.starttls()
            if parts.username:
                server.login(unquote(parts.username), unquote(parts.password or ""))
            server.send_message(msg)
        return True
    except (OSError, smtplib.SMTPException) as exc:
        log.warning("mail via %s failed: %s", parts.hostname, type(exc).__name__)
        return False


def _run_link(base: str, run: models.Run) -> str:
    from .services import is_anonymous_run
    return f"{base}/r/run/{run.share_id}" if is_anonymous_run(run) else f"{base}/runs/{run.id}"


def _finished(run: models.Run) -> bool:
    return bool(run.samples) and all(
        s.job is not None and s.job.status in (models.JOB_DONE, models.JOB_ERROR)
        for s in run.samples)


def _claim(db: Session, run_id: int, column) -> bool:
    """Mark the message as sent before sending it, so two workers never both send it."""
    won = db.execute(update(models.Run).where(models.Run.id == run_id, column.is_(None))
                     .values({column: dt.datetime.now(dt.timezone.utc)})
                     .execution_options(synchronize_session=False)).rowcount
    db.commit()
    return bool(won)


def _unclaim(db: Session, run_id: int, column) -> None:
    db.execute(update(models.Run).where(models.Run.id == run_id).values({column: None})
               .execution_options(synchronize_session=False))
    db.commit()


def run_finished(db: Session, run_id: int) -> bool:
    """Send the "run finished" message if it was asked for and is due. Returns whether sent."""
    cfg = _config()
    run = db.get(models.Run, run_id)
    if cfg is None or run is None or not run.notify_email or run.notified_done_at is not None:
        return False
    if not _finished(run) or not _claim(db, run.id, models.Run.notified_done_at):
        return False
    from collections import Counter
    from .services import result_retention_days
    verdicts = Counter((s.job.verdict or "no verdict") if s.job.status == models.JOB_DONE
                       else "failed" for s in run.samples)
    tally = "QC " + ", ".join(f"{n} {k}" for k, n in sorted(verdicts.items()))
    # 1.3.5: how the samples compare with their designs, on its own after the QC tally
    from validation_engine.reference_validation import (VALIDATION_LABELS, VALIDATION_ORDER,
                                                        validation)
    checked = Counter()
    for s in run.samples:
        if s.job.status == models.JOB_DONE and s.job.reference_result:
            try:
                rr = json.loads(s.job.reference_result)
            except ValueError:
                continue
            checked[(rr.get("validation") or validation(rr))["label"]] += 1
    if checked:
        order = {label: VALIDATION_ORDER[state] for state, label in VALIDATION_LABELS.items()}
        tally += "; validation " + ", ".join(
            f"{n} {k}" for k, n in sorted(checked.items(), key=lambda kv: order.get(kv[0], 9)))
    days = result_retention_days(run)
    if days is None:                     # kept until the owner deletes them
        kept = "The results are kept until you delete them."
    else:
        deleted = (dt.datetime.now(dt.timezone.utc)
                   + dt.timedelta(days=days)).strftime("%d %b %Y")
        kept = (f"The results are kept until about {deleted}; download anything you want to "
                "keep before then.")
    body = (f"Your PlasValidate run \"{run.name}\" has finished: {len(run.samples)} sample(s), "
            f"{tally}.\n\nOpen it: {_run_link(cfg[2], run)}\n\n{kept}\n\n"
            "You asked to be told when this run finished. This message holds "
            "no sequence data.\n")
    if send(run.notify_email, f"PlasValidate: run \"{run.name}\" finished", body):
        return True
    _unclaim(db, run.id, models.Run.notified_done_at)       # try again next tick
    return False


def _expiry(run: models.Run) -> dt.datetime | None:
    from .services import result_retention_days
    fins = [s.job.finished_at for s in run.samples if s.job and s.job.finished_at]
    if not fins:
        return None
    days = result_retention_days(run)
    if days is None:                     # kept until the owner deletes them: no reminder
        return None
    last = max(fins)
    if last.tzinfo is None:
        last = last.replace(tzinfo=dt.timezone.utc)
    return last + dt.timedelta(days=days)


def remind(db: Session, run: models.Run) -> bool:
    cfg = _config()
    expires = _expiry(run)
    now = dt.datetime.now(dt.timezone.utc)
    if (cfg is None or not run.notify_email or run.reminded_at is not None or expires is None
            or not (now < expires <= now + dt.timedelta(days=REMIND_DAYS))
            or not any(s.job and s.job.status == models.JOB_DONE for s in run.samples)):
        return False
    if not _claim(db, run.id, models.Run.reminded_at):
        return False
    link = _run_link(cfg[2], run)
    body = (f"The results of your PlasValidate run \"{run.name}\" will be deleted on about "
            f"{expires.strftime('%d %b %Y')}.\n\nOpen it: {link}\n"
            + ("" if "/r/run/" in link else f"Download everything: {cfg[2]}/runs/{run.id}/export\n")
            + "\nThis message holds no sequence data.\n")
    if send(run.notify_email, f"PlasValidate: run \"{run.name}\" is deleted in {REMIND_DAYS} days",
            body):
        return True
    _unclaim(db, run.id, models.Run.reminded_at)
    return False


def sweep() -> int:
    """The watchdog's pass: finished runs not yet told, and runs due a reminder. Returns how
    many messages went."""
    if not enabled():
        return 0
    from .db import SessionLocal
    db = SessionLocal()
    sent = 0
    try:
        runs = db.scalars(select(models.Run).where(
            models.Run.notify_email.is_not(None), models.Run.is_archived.is_(False),
            models.Run.submitted.is_(True),
            (models.Run.notified_done_at.is_(None)) | (models.Run.reminded_at.is_(None)))).all()
        for run in runs:
            try:
                sent += run_finished(db, run.id)
                sent += remind(db, run)
            except Exception:
                db.rollback()
                log.warning("mail for run %s failed", run.id, exc_info=True)
        return sent
    finally:
        db.close()

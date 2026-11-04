"""The audit trail: what was deleted or changed in a run or an account, when, and by whom.

Each ``AuditEvent`` names the run (its id, short token and name), how many samples and bytes,
the account it belongs to and the account that acted, by id. It holds no sequence, file name,
path or internet address, and no email address: emails are looked up when a page shows the
event, so an address changed or an account deleted is never kept here. ``forget_user`` deletes
an account's events with it and takes its id out of other accounts' events.

Who sees what: an owner sees the events of their runs and the ones they did themselves
(Account, Activity); a superuser sees all of them (/admin/audit). Abandoned drafts and orphan
uploads are not recorded: nothing was ever made from them.

``record`` only adds the row: the caller commits it with the change it describes.
"""

from __future__ import annotations

import datetime as dt
import json
import logging

from sqlalchemy import delete, func, or_, select, update
from sqlalchemy.orm import Session

from . import models

log = logging.getLogger("plasvalidate")

PER_PAGE = 100

RUN_DELETED = "run_deleted"
RUN_EXPIRED = "run_expired"
SAMPLES_REMOVED = "samples_removed"
RESULTS_CLEARED = "results_cleared"
READS_DELETED = "reads_deleted"
READS_EXPIRED = "reads_expired"
RETENTION_CHANGED = "retention_changed"
RUN_TRANSFERRED = "run_transferred"
ACCOUNT_DELETED = "account_deleted"
SETTINGS_CHANGED = "settings_changed"
TOKEN_MADE = "token_made"
TOKEN_REVOKED = "token_revoked"

LABELS = {
    RUN_DELETED: "Run deleted",
    RUN_EXPIRED: "Run deleted at the end of its retention period",
    SAMPLES_REMOVED: "Samples removed",
    RESULTS_CLEARED: "Results cleared",
    READS_DELETED: "Raw reads deleted",
    READS_EXPIRED: "Raw reads deleted at the end of their retention period",
    RETENTION_CHANGED: "Retention changed",
    RUN_TRANSFERRED: "Run transferred",
    ACCOUNT_DELETED: "Account deleted",
    SETTINGS_CHANGED: "Settings changed",
    TOKEN_MADE: "API token made",
    TOKEN_REVOKED: "API token revoked",
}
ACTIONS = tuple(LABELS)


def kind_for(actor, owner_id: int | None) -> str:
    """How *actor* came to act on something *owner_id* owns: ``system`` (no one, the clean-up),
    ``token`` (through an API token), ``user`` (the owner), ``admin`` or ``lab`` (a lab
    manager)."""
    if actor is None:
        return "system"
    if getattr(actor, "token_id", None) is not None:
        return "token"
    if owner_id is not None and getattr(actor, "id", None) == owner_id:
        return "user"
    if getattr(actor, "is_superuser", False):
        return "admin"
    return "lab"


def record(db: Session, action: str, *, actor=None, actor_kind: str | None = None,
           run: "models.Run | None" = None, owner_id: int | None = None,
           samples: int | None = None, n_bytes: int | None = None,
           detail: dict | None = None) -> models.AuditEvent:
    """Add one event (the caller commits). *run* fills the run's id, token, name, owner and
    lab; *owner_id* names the owner without a run (an account's own events)."""
    if action not in LABELS:
        raise ValueError(f"unknown audit action {action!r}")
    if run is not None and owner_id is None:
        owner_id = run.owner_id
    ev = models.AuditEvent(
        at=dt.datetime.now(dt.timezone.utc), action=action,
        actor_kind=actor_kind or kind_for(actor, owner_id),
        actor_id=getattr(actor, "id", None), owner_id=owner_id,
        lab_id=run.lab_id if run is not None else None,
        run_id=run.id if run is not None else None,
        run_token=(run.token if run is not None else None),
        run_name=((run.name or "")[:300] if run is not None else None),
        sample_count=samples, n_bytes=n_bytes,
        detail=json.dumps(detail, sort_keys=True) if detail else None)
    db.add(ev)
    return ev


def _page(q, page: int):
    page = max(1, int(page or 1))
    return q.order_by(models.AuditEvent.at.desc(), models.AuditEvent.id.desc()) \
            .offset((page - 1) * PER_PAGE).limit(PER_PAGE)


def for_user(db: Session, uid: int, page: int = 1) -> tuple[list[models.AuditEvent], int]:
    """The events of *uid*'s runs and account, and the ones *uid* did: ``(page, total)``."""
    where = or_(models.AuditEvent.owner_id == uid, models.AuditEvent.actor_id == uid)
    total = db.scalar(select(func.count()).select_from(models.AuditEvent).where(where)) or 0
    return db.scalars(_page(select(models.AuditEvent).where(where), page)).all(), total


def for_admin(db: Session, *, account_id: int | None = None, action: str | None = None,
              page: int = 1) -> tuple[list[models.AuditEvent], int]:
    """Every event, optionally of one account (as owner or actor) and one action."""
    conds = []
    if account_id is not None:
        conds.append(or_(models.AuditEvent.owner_id == account_id,
                         models.AuditEvent.actor_id == account_id))
    if action:
        conds.append(models.AuditEvent.action == action)
    total = db.scalar(select(func.count()).select_from(models.AuditEvent).where(*conds)) or 0
    return db.scalars(_page(select(models.AuditEvent).where(*conds), page)).all(), total


def prune(db: Session) -> int:
    """Delete events older than the audit retention (portal_settings.audit_days)."""
    from . import portal_settings
    days = portal_settings.current(db).audit_days
    cutoff = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=days)
    n = db.execute(delete(models.AuditEvent).where(models.AuditEvent.at < cutoff)).rowcount or 0
    db.commit()
    if n:
        log.info("audit: removed %d event(s) older than %d days", n, days)
    return n


def forget_user(db: Session, uid: int) -> None:
    """With an account deleted: its events go, and its id leaves other accounts' events (they
    then say "a deleted account"). The caller commits."""
    db.execute(delete(models.AuditEvent).where(models.AuditEvent.owner_id == uid))
    db.execute(update(models.AuditEvent).where(models.AuditEvent.actor_id == uid)
               .values(actor_id=None))


# --- showing an event --------------------------------------------------------------------

def _detail(ev: models.AuditEvent) -> dict:
    try:
        d = json.loads(ev.detail) if ev.detail else {}
    except ValueError:
        return {}
    return d if isinstance(d, dict) else {}


def _emails(db: Session, events) -> dict[int, str]:
    ids = set()
    for ev in events:
        ids.update(i for i in (ev.actor_id, ev.owner_id) if i)
        d = _detail(ev)
        ids.update(d[k] for k in ("to_owner", "from_owner") if isinstance(d.get(k), int))
    if not ids:
        return {}
    return dict(db.execute(select(models.User.id, models.User.email)
                           .where(models.User.id.in_(ids))).all())


def _days(v) -> str:
    if v in (None, 0, "0", "until"):
        return "until deleted"
    try:
        v = int(v)
    except (TypeError, ValueError):
        return str(v)
    return f"{v} day{'' if v == 1 else 's'}"


def _hours(v) -> str:
    try:
        v = int(v)
    except (TypeError, ValueError):
        return str(v)
    if v == 0:
        return "deleted when every sample finishes"
    if v % 24 == 0 and v >= 48:
        return f"{v // 24} days"
    return f"{v} hour{'' if v == 1 else 's'}"


def _label(ev: models.AuditEvent, emails: dict[int, str]) -> str:
    from . import portal_settings
    label = LABELS.get(ev.action, ev.action)
    d = _detail(ev)
    if ev.action == RETENTION_CHANGED:
        if "results_from" in d or "results_to" in d:
            label += f" (results: from {_days(d.get('results_from'))} to {_days(d.get('results_to'))})"
        if "reads_from" in d or "reads_to" in d:
            label += (f" (raw reads: from {_hours(d.get('reads_from'))} to "
                      f"{_hours(d.get('reads_to'))})")
    elif ev.action == RUN_TRANSFERRED:
        to = d.get("to_owner")
        frm = d.get("from_owner")
        if to is not None and to != ev.owner_id:
            label += f" to {emails.get(to, 'a deleted account')}"
        elif frm is not None:
            label += f" from {emails.get(frm, 'a deleted account')}"
    elif ev.action == SETTINGS_CHANGED and d.get("key"):
        name = portal_settings.LABELS.get(d["key"], d["key"])
        if d.get("reset"):
            label += f" ({name}: back to the default, {d.get('to')})"
        else:
            label += f" ({name}: from {d.get('from')} to {d.get('to')})"
    elif ev.action in (TOKEN_MADE, TOKEN_REVOKED) and d.get("token"):
        label += f" (token #{d['token']})"
    return label


def _by(ev: models.AuditEvent, viewer, emails: dict[int, str], *, admin_view: bool) -> str:
    kind = ev.actor_kind
    if kind == "system":
        return "the retention clean-up"
    if kind == "link":
        return "the share link"
    if ev.actor_id is None:
        return "a deleted account"
    if viewer is not None and ev.actor_id == viewer.id:
        return "you" + (" (an API token)" if kind == "token" else "")
    email = emails.get(ev.actor_id, "a deleted account")
    if kind == "admin":
        return f"an administrator, {email}" if admin_view else "an administrator"
    if kind == "lab":
        return f"a lab manager, {email}"
    if kind == "token":
        return f"an API token of {email}"
    return email


def _size(n: int | None) -> str | None:
    if not n:
        return None
    for unit, size in (("GB", 1024**3), ("MB", 1024**2), ("KB", 1024)):
        if n >= size:
            return f"{n / size:.1f} {unit}"
    return f"{n} bytes"


def describe(db: Session, events, viewer, *, admin_view: bool = False) -> list[dict]:
    """The events as rows for a page: time, label, run, samples, size, who did it (emails
    looked up now), and, on the admin page, whose it is."""
    emails = _emails(db, events)
    rows = []
    for ev in events:
        at = ev.at if ev.at.tzinfo else ev.at.replace(tzinfo=dt.timezone.utc)
        run = None
        if ev.run_name is not None or ev.run_token:
            run = f'"{ev.run_name or ""}"' + (f" ({ev.run_token})" if ev.run_token else "")
        rows.append({
            "at": at.strftime("%Y-%m-%d %H:%M"),
            "action": ev.action,
            "label": _label(ev, emails),
            "run": run,
            "samples": ev.sample_count,
            "size": _size(ev.n_bytes),
            "by": _by(ev, viewer, emails, admin_view=admin_view),
            "owner": (emails.get(ev.owner_id, "a deleted account") if ev.owner_id
                      else None) if admin_view else None,
        })
    return rows

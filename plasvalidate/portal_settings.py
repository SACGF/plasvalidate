"""Retention limits a superuser can change on the Settings page, without a restart.

The environment sets the defaults (``PLASVALIDATE_RETENTION_DAYS`` and the rest, config.py); a
value saved on the Settings page is a ``PortalSetting`` row and wins until it is reset. Every
web worker and pipeline worker reads the same rows, cached for ``CACHE_SECONDS``, so a change
reaches them all within that time. Each save and reset is recorded in the audit trail.

The keys:

=====================  ========================================================  ==========
key                    what                                                      default
=====================  ========================================================  ==========
results_days           an account's results, days after the last sample          30
input_hours            an account's raw reads, hours after the last sample       168
anon_results_days      a no-login run's results, days                            7
anon_input_hours       a no-login run's raw reads, hours                         24
choices                what an owner may choose for a run's results, in days     7,30,90
keep_until_deleted     whether "Until I delete them" is offered (on-site only)   off
audit_days             how long the audit trail is kept, days                    365
=====================  ========================================================  ==========
"""

from __future__ import annotations

import datetime as dt
import os
import threading
import time
from dataclasses import dataclass, replace

from sqlalchemy import select
from sqlalchemy.orm import Session

from . import models
from .config import (ANON_INPUT_RETENTION_HOURS, ANON_RETENTION_DAYS, INPUT_RETENTION_HOURS,
                     RETENTION_DAYS, _env_flag, _env_int)

CACHE_SECONDS = 30
DAYS_RANGE = (1, 3650)
HOURS_RANGE = (1, 8760)
MAX_CHOICES = 8


def _env_choices(name: str, default: str) -> tuple[int, ...]:
    raw = os.environ.get(name, "").strip() or default
    try:
        values = sorted({int(x) for x in raw.replace(" ", "").split(",") if x})
    except ValueError:
        values = sorted({int(x) for x in default.split(",")})
    return tuple(v for v in values if DAYS_RANGE[0] <= v <= DAYS_RANGE[1]) or (30,)


@dataclass(frozen=True)
class Retention:
    """The retention limits in force."""

    results_days: int
    input_hours: int
    anon_results_days: int
    anon_input_hours: int
    choices: tuple[int, ...]          # days an owner may choose; the default always among them
    keep_until_deleted: bool          # "Until I delete them" offered
    audit_days: int

    def as_dict(self) -> dict:
        return {"results_days": self.results_days, "input_hours": self.input_hours,
                "anon_results_days": self.anon_results_days,
                "anon_input_hours": self.anon_input_hours,
                "choices": ",".join(str(c) for c in self.choices),
                "keep_until_deleted": self.keep_until_deleted, "audit_days": self.audit_days}


def _with_default_choice(r: Retention) -> Retention:
    if r.results_days in r.choices:
        return r
    return replace(r, choices=tuple(sorted({*r.choices, r.results_days})))


DEFAULTS = _with_default_choice(Retention(
    results_days=RETENTION_DAYS,
    input_hours=INPUT_RETENTION_HOURS,
    anon_results_days=ANON_RETENTION_DAYS,
    anon_input_hours=ANON_INPUT_RETENTION_HOURS,
    choices=_env_choices("PLASVALIDATE_RETENTION_CHOICES", "7,30,90"),
    keep_until_deleted=_env_flag("PLASVALIDATE_RETENTION_KEEP_UNTIL_DELETED", False),
    audit_days=max(1, _env_int("PLASVALIDATE_AUDIT_DAYS", 365)),
))

KEYS = tuple(DEFAULTS.as_dict())

_lock = threading.Lock()
_cache: dict = {"at": 0.0, "value": None}


def clear_cache() -> None:
    """Forget the cached limits, so the next ``current()`` reads the database."""
    with _lock:
        _cache["at"], _cache["value"] = 0.0, None


def parse(key: str, raw) -> object:
    """*raw* (a form value or a stored one) as the setting *key* holds it; ValueError, in
    words for the Settings page, when it is out of range."""
    if isinstance(raw, (tuple, list)):                # an already-parsed choices value
        raw = ",".join(str(v) for v in raw)
    text = str(raw if raw is not None else "").strip()
    if key in ("results_days", "anon_results_days", "audit_days"):
        lo, hi = DAYS_RANGE
        try:
            v = int(text)
        except ValueError:
            raise ValueError(f"{_LABEL[key]}: give a whole number of days") from None
        if not lo <= v <= hi:
            raise ValueError(f"{_LABEL[key]}: give {lo} to {hi:,} days")
        return v
    if key in ("input_hours", "anon_input_hours"):
        lo, hi = HOURS_RANGE
        try:
            v = int(text)
        except ValueError:
            raise ValueError(f"{_LABEL[key]}: give a whole number of hours") from None
        if not lo <= v <= hi:
            raise ValueError(f"{_LABEL[key]}: give {lo} to {hi:,} hours")
        return v
    if key == "choices":
        try:
            values = sorted({int(x) for x in text.replace(" ", "").split(",") if x})
        except ValueError:
            raise ValueError(f"{_LABEL[key]}: give whole numbers of days, separated by "
                             "commas, such as 7,30,90") from None
        if not values or len(values) > MAX_CHOICES:
            raise ValueError(f"{_LABEL[key]}: give 1 to {MAX_CHOICES} choices")
        if any(not DAYS_RANGE[0] <= v <= DAYS_RANGE[1] for v in values):
            raise ValueError(f"{_LABEL[key]}: each must be {DAYS_RANGE[0]} to "
                             f"{DAYS_RANGE[1]:,} days")
        return tuple(values)
    if key == "keep_until_deleted":
        return text.lower() in ("1", "true", "on", "yes")
    raise KeyError(key)


def _stored(value) -> str:
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, tuple):
        return ",".join(str(v) for v in value)
    return str(value)


def load(db: Session) -> Retention:
    """The limits in force, read from the database now (no cache)."""
    rows = {r.key: r.value for r in db.scalars(select(models.PortalSetting)).all()}
    out = {}
    for key in KEYS:
        if key in rows:
            try:
                out[key] = parse(key, rows[key])
                continue
            except (ValueError, KeyError):
                pass                          # a bad row: the default, as if it were missing
        out[key] = getattr(DEFAULTS, key)
    return _with_default_choice(Retention(**out))


def current(db: Session | None = None) -> Retention:
    """The limits in force, cached for ``CACHE_SECONDS`` in this process. Never raises: with
    the database unreadable it gives the environment's defaults."""
    now = time.monotonic()
    with _lock:
        if _cache["value"] is not None and now - _cache["at"] < CACHE_SECONDS:
            return _cache["value"]
    try:
        if db is not None:
            value = load(db)
        else:
            from .db import SessionLocal
            with SessionLocal() as s:
                value = load(s)
    except Exception:                         # noqa: BLE001 - a table not made yet, a lock
        value = DEFAULTS
    with _lock:
        _cache["at"], _cache["value"] = now, value
    return value


def _audit(db: Session, actor, key: str, old, new, *, reset: bool) -> None:
    from . import audit
    audit.record(db, "settings_changed", actor=actor, actor_kind="admin",
                 detail={"key": key, "from": _stored(old), "to": _stored(new),
                         **({"reset": True} if reset else {})})


def save(db: Session, key: str, value, actor) -> bool:
    """Store *value* (already parsed, or raw) for *key*; the caller commits. Returns whether
    it changed. The results default is always one of the choices."""
    if key not in KEYS:
        raise KeyError(key)
    new = parse(key, value)
    old = getattr(load(db), key)
    if key == "choices":
        old = tuple(old)
    if new == old:
        return False
    row = db.get(models.PortalSetting, key)
    if row is None:
        row = models.PortalSetting(key=key, value=_stored(new))
        db.add(row)
    row.value = _stored(new)
    row.updated_at = dt.datetime.now(dt.timezone.utc)
    row.updated_by = getattr(actor, "id", None)
    _audit(db, actor, key, old, new, reset=False)
    clear_cache()
    return True


def reset(db: Session, key: str, actor) -> bool:
    """Back to the environment's default for *key*; the caller commits."""
    if key not in KEYS:
        raise KeyError(key)
    row = db.get(models.PortalSetting, key)
    if row is None:
        return False
    old = getattr(load(db), key)
    db.delete(row)
    _audit(db, actor, key, old, getattr(DEFAULTS, key), reset=True)
    clear_cache()
    return True


def is_set(db: Session, key: str) -> bool:
    return db.get(models.PortalSetting, key) is not None


def preview(db: Session, new: Retention) -> tuple[int, int]:
    """``(runs, reads)``: how many runs the next clean-up would delete, and how many runs'
    raw reads, under *new* that it would keep under the limits in force now."""
    from . import services
    old = load(db)
    now = dt.datetime.now(dt.timezone.utc)
    runs = reads = 0
    for run in services.retention_candidates(db):
        if services.results_due(run, new, now) and not services.results_due(run, old, now):
            runs += 1
        elif services.reads_due(run, new, now) and not services.reads_due(run, old, now):
            reads += 1
    return runs, reads


_LABEL = {
    "results_days": "Results, with an account",
    "input_hours": "Raw reads, with an account",
    "anon_results_days": "Results, without an account",
    "anon_input_hours": "Raw reads, without an account",
    "choices": "What an owner may choose",
    "keep_until_deleted": "Allow \"Until I delete them\"",
    "audit_days": "Deletion records",
}
LABELS = dict(_LABEL)

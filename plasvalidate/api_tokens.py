"""Personal API tokens (1.3.1, P1b): made on the Account page, used by ``/api/v1``.

Who may use the API is the server's choice, ``PLASVALIDATE_API``:

* ``off`` (the default): there is no API; ``/api/v1`` answers 404 and the Account page shows
  no tokens.
* ``approved``: accounts a superuser has turned it on for (``User.api_enabled``, the "API"
  switch on the Workers page's user table).
* ``all``: every account.

A token is ``pv_`` and 43 characters from :func:`secrets.token_urlsafe` (256 bits); the prefix
lets secret scanners spot one that leaks. Only its sha256 is stored, with its first 12
characters to tell tokens apart; the token itself is shown once, when it is made, and never
logged. A token reads (``read``) or also uploads and starts runs (``read,submit``). It acts as
its account with the owner's and labs' access only, never a superuser's. Revoking deletes it at
once; an expired one is refused and removed by the clean-up.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import hmac
import logging
import os
import secrets

from sqlalchemy import delete, func, select
from sqlalchemy.orm import Session

from . import models

log = logging.getLogger("plasvalidate")

MODES = ("off", "approved", "all")
PREFIX = "pv_"
SCOPES = {"read": "Read results", "read,submit": "Read results and submit runs"}


def _env_int(name: str, default: int) -> int:
    try:
        return int(os.environ.get(name, "") or default)
    except ValueError:
        return default


def mode() -> str:
    """``off``, ``approved`` or ``all`` (anything else reads as ``off``)."""
    raw = os.environ.get("PLASVALIDATE_API", "off").strip().lower()
    return raw if raw in MODES else "off"


def rate_per_min() -> int:
    return max(1, _env_int("PLASVALIDATE_API_RATE_PER_MIN", 120))


def upload_rate_per_min() -> int:
    return max(1, _env_int("PLASVALIDATE_API_UPLOAD_RATE_PER_MIN", 1200))


def max_tokens() -> int:
    return max(1, _env_int("PLASVALIDATE_API_MAX_TOKENS", 10))


def max_open_uploads() -> int:
    return max(1, _env_int("PLASVALIDATE_API_MAX_OPEN_UPLOADS", 5))


def token_max_days() -> int:
    """The longest a token may last, in days; 0 lets "Never" be chosen."""
    return max(0, _env_int("PLASVALIDATE_API_TOKEN_MAX_DAYS", 365))


def expiry_choices() -> list[tuple[str, str]]:
    """``[(value, label)]`` for the Account page's Expires choice."""
    cap = token_max_days()
    out = [(str(d), label) for d, label in ((30, "30 days"), (90, "90 days"), (365, "1 year"))
           if cap == 0 or d <= cap]
    if cap and not out:
        out = [(str(cap), f"{cap} day{'' if cap == 1 else 's'}")]
    if cap == 0:
        out.append(("never", "Never"))
    return out


def allowed(user) -> bool:
    """*user* may make and use tokens under the server's mode."""
    from .config import is_internal_email
    if user is None or getattr(user, "banned", False) or is_internal_email(user.email):
        return False
    m = mode()
    return m == "all" or (m == "approved" and bool(getattr(user, "api_enabled", False)))


def digest(token: str) -> str:
    return hashlib.sha256(token.encode("utf-8")).hexdigest()


def _now() -> dt.datetime:
    return dt.datetime.now(dt.timezone.utc)


def _utc(t):
    return t.replace(tzinfo=dt.timezone.utc) if t is not None and t.tzinfo is None else t


def active(db: Session, user_id: int) -> list[models.ApiToken]:
    """The account's tokens that work: not revoked, not expired. Newest first."""
    now = _now()
    rows = db.scalars(select(models.ApiToken).where(models.ApiToken.user_id == user_id,
                                                    models.ApiToken.revoked_at.is_(None))
                      .order_by(models.ApiToken.id.desc())).all()
    return [t for t in rows if t.expires_at is None or _utc(t.expires_at) > now]


def make(db: Session, user, *, name: str, scopes: str, expires: str) -> tuple[models.ApiToken, str]:
    """Make a token for *user*: ``(row, token text)``. The text is not kept; the caller shows
    it once. ValueError, in words for the page, for a bad choice or one too many tokens."""
    from . import audit
    if not allowed(user):
        raise ValueError("The API isn't turned on for this account.")
    name = " ".join((name or "").split())[:80]
    if not name:
        raise ValueError("Give the token a name, so you know later what uses it.")
    if scopes not in SCOPES:
        raise ValueError("Choose what the token may do.")
    choices = {v for v, _l in expiry_choices()}
    if expires not in choices:
        raise ValueError("Choose when the token expires.")
    if len(active(db, user.id)) >= max_tokens():
        raise ValueError(f"An account can have {max_tokens()} tokens at most. Revoke one you "
                         "no longer use first.")
    text = PREFIX + secrets.token_urlsafe(32)
    row = models.ApiToken(
        user_id=user.id, name=name, token_hash=digest(text), prefix=text[:12], scopes=scopes,
        created_at=_now(),
        expires_at=None if expires == "never" else _now() + dt.timedelta(days=int(expires)))
    db.add(row)
    db.flush()
    audit.record(db, audit.TOKEN_MADE, actor=user, owner_id=user.id,
                 detail={"token": row.id, "submit": "submit" in scopes})
    db.commit()
    log.info("API token %s made for account %s", row.id, user.id)
    return row, text


def revoke(db: Session, user, token_id: int) -> bool:
    """Revoke (delete) one of *user*'s tokens; False when it isn't theirs or doesn't exist."""
    from . import audit
    row = db.get(models.ApiToken, token_id)
    if row is None or row.user_id != user.id:
        return False
    audit.record(db, audit.TOKEN_REVOKED, actor=user, owner_id=user.id, detail={"token": row.id})
    db.delete(row)
    db.commit()
    log.info("API token %s revoked by account %s", token_id, user.id)
    return True


def lookup(db: Session, text: str) -> models.ApiToken | None:
    """The token row *text* is, if it is a well-formed token that is stored, not revoked and
    not expired. The hash is looked up, then compared in constant time."""
    if not text or not text.startswith(PREFIX) or len(text) > 100:
        return None
    h = digest(text)
    row = db.scalar(select(models.ApiToken).where(models.ApiToken.token_hash == h))
    if row is None or not hmac.compare_digest(row.token_hash, h):
        return None
    if row.revoked_at is not None:
        return None
    if row.expires_at is not None and _utc(row.expires_at) <= _now():
        return None
    return row


def touch(db: Session, row: models.ApiToken) -> None:
    """Record its use, at most every 5 minutes (a write per request would be a write per file
    of an upload)."""
    now = _now()
    last = _utc(row.last_used_at)
    if last is None or (now - last).total_seconds() >= 300:
        row.last_used_at = now
        db.commit()


def forget_user(db: Session, user_id: int) -> None:
    """With an account deleted, its tokens go (the caller commits)."""
    db.execute(delete(models.ApiToken).where(models.ApiToken.user_id == user_id))


def prune(db: Session) -> int:
    """Delete expired and revoked tokens."""
    now = _now()
    n = db.execute(delete(models.ApiToken).where(
        (models.ApiToken.revoked_at.is_not(None)) | (models.ApiToken.expires_at < now))).rowcount
    db.commit()
    return n or 0


def count_for(db: Session, user_id: int) -> int:
    return db.scalar(select(func.count()).select_from(models.ApiToken)
                     .where(models.ApiToken.user_id == user_id)) or 0

"""Authentication + access control - the per-user isolation the product exists for.

One flat role, distinguished by ``User.is_superuser``: a superuser sees/manages every
user's data, a normal user sees only the runs they own. Sessions are signed cookies
(Starlette ``SessionMiddleware``); passwords are bcrypt-hashed. The key rule lives in
:func:`authorize_sample`, which resolves ownership through ``Run.owner_id``.

**Pluggable auth backend.** Everything downstream of login - the session, the role
checks, the per-user authorization - only ever sees a local :class:`models.User`,
so it's backend-agnostic. Swapping *how* a user proves who they are therefore touches
exactly one seam, :func:`authenticate`, selected by ``PLASVALIDATE_AUTH_BACKEND``:

* ``local`` - email + bcrypt hash in our DB (testing / default).
* ``ldap``  - bind against an org directory, find-or-create a mirror User (deployment).
* ``oauth`` - Google/GitHub redirect flow (publish); adds its own callback routes.
"""

from __future__ import annotations

import logging
import os

import bcrypt
import redis as _redis_lib
from fastapi import Depends, HTTPException, Request, status
from sqlalchemy import select
from sqlalchemy.orm import Session

from . import models
from .config import settings
from .db import get_session

log = logging.getLogger("plasvalidate")

# A throwaway hash we verify against when the email doesn't exist, so a failed login
# takes ~the same time whether or not the account is real - closing the timing side
# channel that would otherwise reveal which emails are registered.
_DUMMY_HASH = bcrypt.hashpw(b"timing-equalizer", bcrypt.gensalt()).decode("utf-8")

# --------------------------------------------------------------------------- #
# Login rate limiting - brute-force throttle, shared across gunicorn workers via
# Redis (in-process counters wouldn't be seen by sibling workers). Counts FAILED
# attempts per client IP and per account within a rolling window; a success resets
# them so an honest typo-then-success never locks anyone out.
# --------------------------------------------------------------------------- #
LOGIN_MAX_ATTEMPTS = int(os.environ.get("PLASVALIDATE_LOGIN_MAX_ATTEMPTS", "3"))
LOGIN_WINDOW_SECONDS = int(os.environ.get("PLASVALIDATE_LOGIN_WINDOW_SECONDS", str(24 * 3600)))
_login_redis = _redis_lib.from_url(settings.redis_url)


_LOGIN_PREFIX = "pv:login:"


def _login_keys(ip: str, email: str) -> tuple[str, str]:
    return f"{_LOGIN_PREFIX}ip:{ip}", f"{_LOGIN_PREFIX}acct:{(email or '').strip().lower()}"


def _key_blocked(key: str) -> bool:
    """True if *key*'s failed-attempt counter has reached the limit in the window.

    Fails OPEN (returns False) if Redis is unreachable - a broker outage shouldn't lock
    everyone out, and the queue being down is surfaced elsewhere."""
    try:
        v = _login_redis.get(key)
    except Exception:
        log.warning("login rate-limit check skipped - Redis unreachable")
        return False
    try:
        return v is not None and int(v) >= LOGIN_MAX_ATTEMPTS
    except (ValueError, TypeError):
        return False


def login_blocked_ip(ip: str) -> bool:
    """True once this SOURCE IP has burned its attempts. Used as a PRE-auth gate so one
    address cannot hammer the password check (online brute force / bcrypt CPU)."""
    return _key_blocked(_login_keys(ip, "")[0])


def login_blocked_account(email: str) -> bool:
    """True once this ACCOUNT has burned its attempts. Consulted ONLY after a failed
    password check -- never as a pre-auth gate -- so a third party who knows only the
    email cannot lock a victim out by burning the account counter with wrong guesses
    while the victim's own correct password still logs them straight in."""
    return _key_blocked(_login_keys("", email)[1])


def record_login_failure(ip: str, email: str) -> None:
    """Count one failed attempt against both the IP and the account; the counter expires
    ``LOGIN_WINDOW_SECONDS`` after the FIRST failure (fixed window)."""
    try:
        for k in _login_keys(ip, email):
            n = _login_redis.incr(k)
            if n == 1:
                _login_redis.expire(k, LOGIN_WINDOW_SECONDS)
            elif n == LOGIN_MAX_ATTEMPTS:
                log.warning("login lockout: %s (%d failed attempts)", k, n)
    except Exception:
        pass


def reset_login_failures(ip: str, email: str) -> None:
    """Clear the counters after a successful login."""
    try:
        _login_redis.delete(*_login_keys(ip, email))
    except Exception:
        pass


def list_login_throttles() -> list[dict]:
    """Every active login throttle for the admin page: the IPs and accounts currently
    counting toward - or past - the failed-login limit, with the attempt count and the seconds
    left before the counter expires. Best-effort: an empty list if Redis is unreachable."""
    out: list[dict] = []
    try:
        for raw in _login_redis.scan_iter(match=f"{_LOGIN_PREFIX}*", count=500):
            key = raw.decode() if isinstance(raw, (bytes, bytearray)) else raw
            kind, _, value = key[len(_LOGIN_PREFIX):].partition(":")
            if kind not in ("ip", "acct") or not value:
                continue
            try:
                count = int(_login_redis.get(raw) or 0)
            except (ValueError, TypeError):
                count = 0
            ttl = _login_redis.ttl(raw)
            out.append({
                "kind": "ip" if kind == "ip" else "account",
                "raw_kind": kind,
                "value": value,
                "count": count,
                "max": LOGIN_MAX_ATTEMPTS,
                "blocked": count >= LOGIN_MAX_ATTEMPTS,
                "ttl": ttl if isinstance(ttl, int) and ttl > 0 else None,
            })
    except Exception:
        log.warning("could not list login throttles - Redis unreachable")
        return []
    out.sort(key=lambda t: (not t["blocked"], -t["count"], t["value"]))
    return out


def clear_login_throttle(kind: str, value: str) -> bool:
    """Reset one IP's or account's failed-login counter (admin unblock / self-unlock).
    Returns True if a counter was actually removed."""
    value = (value or "").strip()
    if kind == "ip":
        key = f"{_LOGIN_PREFIX}ip:{value}"
    elif kind in ("acct", "account"):
        key = f"{_LOGIN_PREFIX}acct:{value.lower()}"
    else:
        return False
    try:
        return bool(_login_redis.delete(key))
    except Exception:
        return False


def clear_all_login_throttles() -> int:
    """Reset every login throttle (all IPs + accounts). Returns the number cleared."""
    try:
        keys = list(_login_redis.scan_iter(match=f"{_LOGIN_PREFIX}*", count=500))
        return int(_login_redis.delete(*keys)) if keys else 0
    except Exception:
        return 0


# --------------------------------------------------------------------------- #
# Share-link lookup throttle - per-IP cap on ``/r/<public_id>`` requests, reusing the same
# Redis counter approach as the login throttle. With a 128-bit token this is defence in
# depth (the space can't realistically be swept anyway), so the default cap is generous and
# it fails OPEN if Redis is unreachable - a broker outage must never break a shared link.
# --------------------------------------------------------------------------- #
SHARE_MAX_LOOKUPS = int(os.environ.get("PLASVALIDATE_SHARE_MAX_LOOKUPS", "600"))
SHARE_WINDOW_SECONDS = int(os.environ.get("PLASVALIDATE_SHARE_WINDOW_SECONDS", "60"))
_SHARE_PREFIX = "pv:share:"


def share_lookup_blocked(ip: str) -> bool:
    """True once this IP has exceeded the share-lookup cap in the current window. Fails OPEN
    (returns False) if Redis is unreachable, and if the cap is <= 0 (disabled)."""
    if SHARE_MAX_LOOKUPS <= 0:
        return False
    try:
        v = _login_redis.get(f"{_SHARE_PREFIX}ip:{ip}")
    except Exception:
        return False
    try:
        return v is not None and int(v) >= SHARE_MAX_LOOKUPS
    except (ValueError, TypeError):
        return False


def record_share_lookup(ip: str) -> None:
    """Count one ``/r/`` lookup from *ip*; the counter expires ``SHARE_WINDOW_SECONDS`` after
    the first hit (fixed window). Best-effort - a Redis outage just skips counting."""
    if SHARE_MAX_LOOKUPS <= 0:
        return
    try:
        key = f"{_SHARE_PREFIX}ip:{ip}"
        n = _login_redis.incr(key)
        if n == 1:
            _login_redis.expire(key, SHARE_WINDOW_SECONDS)
    except Exception:
        pass


def hash_password(password: str) -> str:
    # bcrypt hashes at most 72 bytes; truncate explicitly (its own behaviour) so a
    # long passphrase can't raise. Use the maintained bcrypt lib directly (passlib
    # is unmaintained and breaks with modern bcrypt).
    return bcrypt.hashpw(password.encode("utf-8")[:72], bcrypt.gensalt()).decode("utf-8")


def verify_password(password: str, password_hash: str) -> bool:
    try:
        return bcrypt.checkpw(password.encode("utf-8")[:72], password_hash.encode("utf-8"))
    except (ValueError, TypeError):
        return False


def _authenticate_local(db: Session, email: str, password: str) -> models.User | None:
    """Email + bcrypt hash held in our own DB (the default/testing backend)."""
    email = (email or "").strip().lower()
    user = db.scalar(select(models.User).where(models.User.email == email))
    if user is None:
        verify_password(password, _DUMMY_HASH)      # equalize timing; ignore result
        return None
    # An OAuth-only account (e.g. GitHub) carries the unverifiable sentinel, not a real hash, so
    # it must never authenticate via the password form. verify_password already fails closed on
    # it (bcrypt.checkpw raises on a non-hash and is caught), but reject it explicitly - and
    # still spend the timing budget - so the intent is unmistakable and no future refactor of
    # verify_password can accidentally let a sentinel through.
    if user.password_hash == models.OAUTH_NO_PASSWORD_SENTINEL:
        verify_password(password, _DUMMY_HASH)      # equalize timing; ignore result
        return None
    if not verify_password(password, user.password_hash):
        return None
    return user


def authenticate(db: Session, email: str, password: str) -> models.User | None:
    """Authenticate a username/password against the configured backend, returning the
    matching local :class:`models.User` or ``None``. This is the single seam every
    credential-based auth method plugs into.

    OAuth (Google/GitHub) is a *redirect* flow, not a password form, so it does NOT go
    through here: those providers add their own ``/auth/<provider>/callback`` routes and
    call :func:`login_session` directly once the provider confirms identity.
    """
    backend = settings.auth_backend or "local"
    if backend == "local":
        return _authenticate_local(db, email, password)
    if backend == "ldap":
        # Bolt-on point: bind email/password to the directory; on success find-or-create
        # a local User (mirroring superuser status from an LDAP group). Needs `ldap3`.
        raise NotImplementedError(
            "LDAP auth backend is not wired up yet (auth._authenticate_local is the "
            "reference). Set PLASVALIDATE_AUTH_BACKEND=local until it is.")
    if backend in ("oauth", "google", "github"):
        raise NotImplementedError(
            "OAuth backends authenticate via redirect callbacks, not the password form. "
            "Set PLASVALIDATE_AUTH_BACKEND=local until the callback routes exist.")
    raise ValueError(f"unknown PLASVALIDATE_AUTH_BACKEND: {backend!r}")


def login_session(request: Request, user: models.User) -> None:
    request.session["user_id"] = user.id


def logout_session(request: Request) -> None:
    request.session.clear()


def current_user(
    request: Request, db: Session = Depends(get_session)
) -> models.User:
    """Resolve the logged-in user or 401. Use for any authenticated route."""
    uid = request.session.get("user_id")
    if not uid:
        raise HTTPException(status.HTTP_401_UNAUTHORIZED, "not authenticated")
    user = db.get(models.User, uid)
    if user is None:
        request.session.clear()
        raise HTTPException(status.HTTP_401_UNAUTHORIZED, "session invalid")
    # A ban takes effect on the banned user's next request (the row is re-read here), so an
    # existing session is killed without a session store to purge.
    if user.banned:
        request.session.clear()
        raise HTTPException(status.HTTP_403_FORBIDDEN, "account suspended")
    return user


def optional_user(
    request: Request, db: Session = Depends(get_session)
) -> models.User | None:
    """Like :func:`current_user` but returns None instead of raising (for landing pages)."""
    uid = request.session.get("user_id")
    user = db.get(models.User, uid) if uid else None
    if user is not None and user.banned:
        request.session.clear()
        return None
    return user


def require_superuser(user: models.User = Depends(current_user)) -> models.User:
    """Gate for global/admin routes (the old 'operator'): only a superuser may see or act
    across every user's data."""
    if not user.is_superuser:
        raise HTTPException(status.HTTP_403_FORBIDDEN, "superuser access required")
    return user


def owns_run(run: "models.Run | None", user: models.User) -> bool:
    """True if *user* may see/act on *run* - its owner, or any superuser."""
    return run is not None and (user.is_superuser or run.owner_id == user.id)


def authorize_run(run: "models.Run | None", user: models.User) -> "models.Run":
    """Return *run* if *user* owns it (or is a superuser), else raise 404.

    404 (not 403) so a user can't probe which run ids exist by guessing URLs."""
    if not owns_run(run, user):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return run


def authorize_sample(sample: "models.Sample | None", user: models.User) -> "models.Sample":
    """Return *sample* if *user* owns the run it belongs to (or is a superuser), else 404.
    Access is by RUN OWNER now - a user sees only what they uploaded."""
    if sample is None or not owns_run(sample.run, user):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return sample


# --------------------------------------------------------------------------- #
# Login-free sharing - capability tokens (Run.public_id)
#
# A run's ``public_id`` is an unguessable 128-bit token (see models._public_id). Possession
# of it grants READ/DOWNLOAD access to the run via the ``/r/<public_id>`` routes, with no
# session. This is privacy-by-unguessable-URL, not access control: anyone with the link can
# view and download the run (stated plainly in the UI). Mutation is NEVER reachable this way.
#
# Both authorisers raise the SAME opaque 404 the owner-gated path uses (authorize_sample),
# so a token/id miss is indistinguishable from an unknown resource and the space can't be
# probed. The token shape is validated before any DB hit.
# --------------------------------------------------------------------------- #
def resolve_run_public(db: Session, public_id: str) -> "models.Run":
    """Return the run whose ``public_id`` is *public_id*, else 404.

    Validates the token shape first (a malformed token is a cheap 404, never a query), then
    looks it up on the indexed unique column. 404 - not 403 - so an unknown or malformed
    token is indistinguishable from a real one that isn't yours to see."""
    if not public_id or not models.PUBLIC_ID_RE.match(public_id):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    run = db.scalar(select(models.Run).where(models.Run.public_id == public_id))
    if run is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return run


def authorize_sample_public(sample: "models.Sample | None", public_id: str) -> "models.Sample":
    """Return *sample* only if it belongs to the run named by *public_id*, else 404.

    The integer ``sample_id`` in the URL is honoured ONLY when it belongs to the token's run,
    so it's the token - not the guessable id - that grants access. Mirrors the opaque-404
    behaviour of :func:`authorize_sample`."""
    if sample is None or sample.run is None or sample.run.public_id != public_id:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return sample

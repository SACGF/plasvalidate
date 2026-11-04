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
# attempts in TWO independent dimensions, each with its OWN cap and window because
# they defend against different things:
#   * per ACCOUNT - targeted-guess lockout protection. Tight (few attempts, long
#     window), keyed on the email, so it can only ever slow guessing at ONE account
#     and is consulted only AFTER a failed password check (never as a pre-auth gate).
#   * per source IP - a PRE-auth CPU/brute-force throttle (stops one address hammering
#     the bcrypt check). On a shared-NAT deployment a whole institution egresses from
#     ONE address, so this MUST be a short-window rate limit with a generous cap, not a
#     day-long ban - otherwise a few fumbled passwords from one workstation lock every
#     co-located user out of the sign-in page for the whole window. The caller passes the
#     client KEY, not the raw address: an IPv4 address, or an IPv6 address's /64 (see
#     app._anon_client_key), because an IPv6 client holds a whole /64 and could otherwise
#     rotate to a fresh address for every guess.
# A success resets both so an honest typo-then-success never locks anyone out.
# --------------------------------------------------------------------------- #
LOGIN_MAX_ATTEMPTS = int(os.environ.get("PLASVALIDATE_LOGIN_MAX_ATTEMPTS", "3"))
LOGIN_WINDOW_SECONDS = int(os.environ.get("PLASVALIDATE_LOGIN_WINDOW_SECONDS", str(24 * 3600)))
# The IP gate is a rate throttle, not a lockout: generous cap, short rolling window. Tune the
# window up for deployments where many users share one NAT egress IP.
LOGIN_IP_MAX_ATTEMPTS = int(os.environ.get("PLASVALIDATE_LOGIN_IP_MAX_ATTEMPTS", "50"))
LOGIN_IP_WINDOW_SECONDS = int(os.environ.get("PLASVALIDATE_LOGIN_IP_WINDOW_SECONDS", str(15 * 60)))
_login_redis = _redis_lib.from_url(settings.redis_url)


_LOGIN_PREFIX = "pv:login:"


def _login_keys(ip: str, email: str) -> tuple[str, str]:
    return f"{_LOGIN_PREFIX}ip:{ip}", f"{_LOGIN_PREFIX}acct:{(email or '').strip().lower()}"


def _key_blocked(key: str, limit: int) -> bool:
    """True if *key*'s failed-attempt counter has reached *limit* in the window.

    Fails OPEN (returns False) if Redis is unreachable - a broker outage shouldn't lock
    everyone out, and the queue being down is surfaced elsewhere."""
    try:
        v = _login_redis.get(key)
    except Exception:
        log.warning("login rate-limit check skipped - Redis unreachable")
        return False
    try:
        return v is not None and int(v) >= limit
    except (ValueError, TypeError):
        return False


def login_blocked_ip(ip: str) -> bool:
    """True once this SOURCE client has burned its attempts. Used as a PRE-auth gate so one
    address cannot hammer the password check (online brute force / bcrypt CPU). Uses the
    generous IP cap over a short window, not the tight per-account lockout, so a shared-NAT
    egress IP isn't day-banned by a few co-located fumbles. *ip* is the client key: the IPv4
    address, or the IPv6 /64."""
    return _key_blocked(_login_keys(ip, "")[0], LOGIN_IP_MAX_ATTEMPTS)


def login_blocked_account(email: str) -> bool:
    """True once this ACCOUNT has burned its attempts. Consulted ONLY after a failed
    password check -- never as a pre-auth gate -- so a third party who knows only the
    email cannot lock a victim out by burning the account counter with wrong guesses
    while the victim's own correct password still logs them straight in."""
    return _key_blocked(_login_keys("", email)[1], LOGIN_MAX_ATTEMPTS)


def _incr_within_window(key: str, window_seconds: int) -> int:
    """INCR *key* and make sure it carries a TTL, returning the new count.

    INCR and EXPIRE are separate round-trips, so a fault in the gap (a Redis restart or a
    dropped connection at the instant of the first hit, or an EXPIRE that simply errors) used
    to leave a counter with NO TTL that never resets and blocked the IP/account/report forever.
    Re-arming the expiry whenever the key has none (``ttl < 0``) is self-healing: a counter that
    lost its TTL re-acquires one on the very next hit instead of persisting for good. A counter
    that still holds a live TTL is left untouched, so the fixed window is preserved."""
    n = _login_redis.incr(key)
    if _login_redis.ttl(key) < 0:
        _login_redis.expire(key, window_seconds)
    return n


def record_login_failure(ip: str, email: str) -> None:
    """Count one failed attempt against both the IP and the account. Each counter expires its
    OWN window after its FIRST failure (fixed window): the short IP window and the long account
    window, so the pre-auth IP throttle self-clears quickly while the account lockout persists."""
    ip_key, acct_key = _login_keys(ip, email)
    try:
        for k, window, limit in (
            (ip_key, LOGIN_IP_WINDOW_SECONDS, LOGIN_IP_MAX_ATTEMPTS),
            (acct_key, LOGIN_WINDOW_SECONDS, LOGIN_MAX_ATTEMPTS),
        ):
            n = _incr_within_window(k, window)
            if n == limit:
                log.warning("login lockout: %s (%d failed attempts)", k, n)
    except Exception:
        pass


def reset_login_failures(ip: str, email: str) -> None:  # noqa: ARG001
    """Clear the account's counter after a successful login. The address's counter is left
    to expire on its own: clearing it let anyone with an account of their own guess at a
    victim up to the cap, sign in to their own account, and start again."""
    try:
        _login_redis.delete(_login_keys(ip, email)[1])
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
            limit = LOGIN_IP_MAX_ATTEMPTS if kind == "ip" else LOGIN_MAX_ATTEMPTS
            ttl = _login_redis.ttl(raw)
            out.append({
                "kind": "ip" if kind == "ip" else "account",
                "raw_kind": kind,
                "value": value,
                "count": count,
                "max": limit,
                "blocked": count >= limit,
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
# Sign-up throttle - caps how many accounts one client can create per window, with the same
# Redis counter as the login throttle. The caller passes the client key (an IPv4 address, or
# an IPv6 address's /64). Every account costs a bcrypt hash and brings its own storage quota
# and run limits, so unlimited sign-ups multiply both. A slot is taken BEFORE the account is
# made (INCR, then compare), so concurrent sign-ups can't overshoot the cap, and is handed
# back when no account results. Fails OPEN if Redis is unreachable, as the login throttle
# does; a cap <= 0 turns it off.
# --------------------------------------------------------------------------- #
REGISTER_MAX_PER_IP = int(os.environ.get("PLASVALIDATE_REGISTER_MAX_PER_IP", "5"))
REGISTER_WINDOW_SECONDS = int(os.environ.get("PLASVALIDATE_REGISTER_WINDOW_SECONDS",
                                             str(24 * 3600)))
_REGISTER_PREFIX = "pv:register:"


def _register_key(client: str) -> str:
    return f"{_REGISTER_PREFIX}ip:{client}"


def take_register_slot(client: str) -> bool:
    """Reserve one account creation for *client*. False once it has created
    ``REGISTER_MAX_PER_IP`` accounts in the window (fixed, from its first sign-up). Hand the
    slot back with :func:`release_register_slot` if no account is created after all."""
    if REGISTER_MAX_PER_IP <= 0:
        return True
    key = _register_key(client)
    try:
        n = _incr_within_window(key, REGISTER_WINDOW_SECONDS)
    except Exception:
        log.warning("sign-up rate-limit check skipped - Redis unreachable")
        return True
    if n > REGISTER_MAX_PER_IP:
        release_register_slot(client)          # a refusal isn't an account
        log.warning("sign-up throttle: %s (%d accounts in the window)", key, REGISTER_MAX_PER_IP)
        return False
    return True


def release_register_slot(client: str) -> None:
    """Give back a slot :func:`take_register_slot` took, when no account came of it (the email
    was taken, or the insert failed). A counter at or below zero is removed rather than left
    without a TTL (it can drop below zero if its window ran out in between). Best-effort."""
    if REGISTER_MAX_PER_IP <= 0:
        return
    key = _register_key(client)
    try:
        if _login_redis.decr(key) <= 0:
            _login_redis.delete(key)
    except Exception:
        pass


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
        _incr_within_window(f"{_SHARE_PREFIX}ip:{ip}", SHARE_WINDOW_SECONDS)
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
    request.session["gen"] = user.session_gen or 0


def _session_current(request: Request, user: models.User) -> bool:
    """The session began after the user's last "sign out everywhere" (or ban)."""
    return (request.session.get("gen") or 0) == (user.session_gen or 0)


def end_all_sessions(user: models.User) -> None:
    """Every session of *user* ends at its next request (the caller commits)."""
    user.session_gen = (user.session_gen or 0) + 1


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
    if not _session_current(request, user):
        request.session.clear()
        raise HTTPException(status.HTTP_401_UNAUTHORIZED, "signed out")
    return user


def optional_user(
    request: Request, db: Session = Depends(get_session)
) -> models.User | None:
    """Like :func:`current_user` but returns None instead of raising (for landing pages)."""
    uid = request.session.get("user_id")
    user = db.get(models.User, uid) if uid else None
    if user is not None and (user.banned or not _session_current(request, user)):
        request.session.clear()
        return None
    return user


def require_superuser(user: models.User = Depends(current_user)) -> models.User:
    """Gate for global/admin routes (the old 'operator'): only a superuser may see or act
    across every user's data."""
    if not user.is_superuser:
        raise HTTPException(status.HTTP_403_FORBIDDEN, "superuser access required")
    return user


def owns_run(run: "models.Run | None", user: models.User, *, manage: bool = False) -> bool:
    """True if *user* may see/act on *run*: its owner, any superuser, or a member of the lab
    it is saved to (labs.py). With *manage* (deleting it or its samples, its share links), a
    lab member must be a manager."""
    if run is None:
        return False
    if user.is_superuser or run.owner_id == user.id:
        return True
    if run.lab_id is None:
        return False
    from sqlalchemy.orm import object_session
    from . import labs
    db = object_session(run)
    return db is not None and labs.may(db, user, run.owner_id, run.lab_id, manage=manage)


def authorize_run(run: "models.Run | None", user: models.User, *,
                  manage: bool = False) -> "models.Run":
    """Return *run* if *user* may see it (owns_run; *manage* to change it), else raise 404.

    404 (not 403) so a user can't probe which run ids exist by guessing URLs."""
    if not owns_run(run, user, manage=manage):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return run


def authorize_sample(sample: "models.Sample | None", user: models.User, *,
                     manage: bool = False) -> "models.Sample":
    """Return *sample* if *user* may see the run it belongs to (owns_run), else 404."""
    if sample is None or not owns_run(sample.run, user, manage=manage):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return sample


# --------------------------------------------------------------------------- #
# Login-free sharing - PER-REPORT capability tokens (Sample.public_id)
#
# The share unit is a single report. A sample's ``public_id`` is an unguessable 128-bit token
# (see models._public_id). Possession of it grants READ/DOWNLOAD access to THAT ONE report -
# and only its own downloads - via the ``/r/<public_id>`` routes, with no session. A token
# exposes exactly one sample: there is no run-wide listing, and a sibling sample in the same
# run is unreachable through it (each sibling has its own, separate token). This is
# privacy-by-unguessable-URL, not access control: anyone with the link can view and download
# that report (stated plainly in the UI). Mutation is NEVER reachable this way.
#
# The resolver raises the SAME opaque 404 the owner-gated path uses (authorize_sample), so a
# token miss is indistinguishable from an unknown resource and the space can't be probed. The
# token shape is validated before any DB hit.
# --------------------------------------------------------------------------- #
def resolve_run_share(db: Session, share_id: str) -> "models.Run":
    """Return the run whose ``share_id`` is *share_id*, else 404 (same opaque-404 and
    shape-check-first rules as :func:`resolve_sample_public`)."""
    if not share_id or not models.PUBLIC_ID_RE.match(share_id):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    run = db.scalar(select(models.Run).where(models.Run.share_id == share_id))
    if run is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return run


def resolve_sample_public(db: Session, public_id: str) -> "models.Sample":
    """Return the sample whose ``public_id`` is *public_id*, else 404.

    Validates the token shape first (a malformed token is a cheap 404, never a query), then
    looks it up on the indexed unique column. 404 - not 403 - so an unknown or malformed
    token is indistinguishable from a real one that isn't yours to see. The lookup is BY the
    sample's own token, so nothing but that one sample is ever reachable through it."""
    if not public_id or not models.PUBLIC_ID_RE.match(public_id):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    sample = db.scalar(select(models.Sample).where(models.Sample.public_id == public_id))
    if sample is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return sample


# --------------------------------------------------------------------------- #
# API tokens (1.3.1, P1b): Bearer authentication for /api/v1 only
#
# ``bearer_actor`` reads ``Authorization: Bearer pv_...`` and nothing else: never the session
# cookie, never a token in the URL. The token's sha256 is looked up and compared in constant
# time (api_tokens.lookup). It resolves to an ``ApiActor``: the account's id and email, the
# token's scopes, and ``is_superuser=False`` always, so ``owns_run``/``labs.may`` give an
# owner's and lab members' access only. Failed lookups count per client (an IPv4 address or an
# IPv6 /64), 50 per 15 minutes, like the sign-in throttle; each token has its own request rate,
# and a separate one for upload files. Like the other limits these fail open when Redis is down.
# --------------------------------------------------------------------------- #
from dataclasses import dataclass  # noqa: E402

API_BAD_MAX = int(os.environ.get("PLASVALIDATE_API_BAD_TOKEN_MAX", "50"))
API_BAD_WINDOW_SECONDS = 15 * 60
_API_PREFIX = "pv:api:"


@dataclass(frozen=True)
class ApiActor:
    """Who an API request acts as. Never a superuser."""

    id: int
    email: str
    scopes: frozenset
    token_id: int
    is_superuser: bool = False
    banned: bool = False

    def can(self, scope: str) -> bool:
        return scope in self.scopes


class ApiRateLimited(HTTPException):
    """429 with Retry-After and a body naming the limit."""

    def __init__(self, detail: str, retry_after: int):
        retry_after = max(1, int(retry_after))
        super().__init__(status.HTTP_429_TOO_MANY_REQUESTS,
                         {"detail": detail, "retry_after": retry_after},
                         headers={"Retry-After": str(retry_after)})


def _api_unauthorised(detail: str = "invalid or expired token") -> HTTPException:
    return HTTPException(status.HTTP_401_UNAUTHORIZED, detail,
                         headers={"WWW-Authenticate": "Bearer"})


def _ttl(key: str, window: int) -> int:
    try:
        t = _login_redis.ttl(key)
    except Exception:
        return window
    return t if isinstance(t, int) and t > 0 else window


def _api_bad_blocked(client: str) -> int | None:
    """Seconds left when *client* has spent its failed-token allowance, else None."""
    key = f"{_API_PREFIX}bad:{client}"
    try:
        v = _login_redis.get(key)
    except Exception:
        return None
    try:
        if v is not None and int(v) >= API_BAD_MAX:
            return _ttl(key, API_BAD_WINDOW_SECONDS)
    except (ValueError, TypeError):
        return None
    return None


def _api_bad(client: str) -> None:
    try:
        _incr_within_window(f"{_API_PREFIX}bad:{client}", API_BAD_WINDOW_SECONDS)
    except Exception:
        pass


def _api_rate(token_id: int, *, upload: bool) -> None:
    """Count one request against the token's limit; 429 past it. Fails open."""
    from . import api_tokens
    kind, limit = ("up", api_tokens.upload_rate_per_min()) if upload else (
        "tok", api_tokens.rate_per_min())
    key = f"{_API_PREFIX}{kind}:{token_id}"
    try:
        n = _incr_within_window(key, 60)
    except Exception:
        return
    if n > limit:
        what = "upload files" if upload else "requests"
        raise ApiRateLimited(f"rate limit: {limit} {what} a minute for this token",
                             _ttl(key, 60))


def bearer_actor(request: Request, db: Session = Depends(get_session)) -> ApiActor:
    """FastAPI dependency for /api/v1: the account a Bearer token acts as, or 401/403/429."""
    from . import api_tokens
    if api_tokens.mode() == "off":
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    if settings.session_https_only and request.url.scheme != "https":
        raise HTTPException(status.HTTP_403_FORBIDDEN, "use HTTPS")
    if any(k.lower() in ("token", "access_token", "api_key", "key")
           for k in request.query_params.keys()):
        raise _api_unauthorised("send the token in an Authorization: Bearer header, never in "
                                "the URL")
    from .app import _anon_client_key, _client_ip      # the same client key as the other limits
    client = _anon_client_key(_client_ip(request))
    wait = _api_bad_blocked(client)
    if wait is not None:
        raise ApiRateLimited("too many failed tokens from this address", wait)
    scheme, _, value = request.headers.get("authorization", "").partition(" ")
    if scheme.lower() != "bearer" or not value.strip():
        raise _api_unauthorised("an Authorization: Bearer token is required")
    row = api_tokens.lookup(db, value.strip())
    if row is None:
        _api_bad(client)
        raise _api_unauthorised()
    user = db.get(models.User, row.user_id)
    if user is None:
        _api_bad(client)
        raise _api_unauthorised()
    if user.banned:
        raise HTTPException(status.HTTP_403_FORBIDDEN, "account suspended")
    if not api_tokens.allowed(user):
        raise _api_unauthorised()
    _api_rate(row.id, upload=request.url.path.rstrip("/").endswith("/files"))
    api_tokens.touch(db, row)
    return ApiActor(id=user.id, email=user.email, scopes=frozenset(row.scopes.split(",")),
                    token_id=row.id)


def require_scope(scope: str):
    """A dependency: the token must carry *scope* (403 otherwise)."""
    def check(actor: ApiActor = Depends(bearer_actor)) -> ApiActor:
        if not actor.can(scope):
            raise HTTPException(status.HTTP_403_FORBIDDEN,
                                f"this token can't {scope}: make one with that access")
        return actor
    return check

"""PlasValidate FastAPI application.

Routes are grouped by access level:
  * public    - login / logout, health, resource split, and the no-account demo.
  * user      - submit runs, monitor jobs, and view/download one's own results.
  * superuser - the Workers page and cross-user administration.
  * shared    - the report view + report-data + gated downloads (access-checked).

Access control is per user, not per client: ownership resolves through
``Run.owner_id`` (see :mod:`plasvalidate.auth`). The ``Client`` model is only a
descriptive label a user may tag their own samples with.

The report itself is rendered by the engine's data-driven generator (reused via
``plasvalidate.reporting``): a live-polling shell while a job runs, a baked
self-contained file once it's done.
"""

from __future__ import annotations

import asyncio
import contextlib
import datetime as dt
import json
import logging
import math
import os
import re
import secrets
import uuid

import anyio.to_thread
from html import escape
from pathlib import Path
from urllib.parse import quote

from authlib.integrations.starlette_client import OAuth, OAuthError
from fastapi import Depends, FastAPI, File, Form, HTTPException, Request, UploadFile, status
from fastapi.responses import (
    FileResponse, HTMLResponse, JSONResponse, RedirectResponse, Response,
    StreamingResponse,
)
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates
from sqlalchemy import func, select
from sqlalchemy.orm import Session, joinedload, object_session, selectinload
from starlette.exceptions import HTTPException as StarletteHTTPException
from starlette.middleware.sessions import SessionMiddleware
from zipstream import ZIP_DEFLATED, ZipStream

from . import __version__, auth, compare as compare_mod, configs as configs_mod, errorlog, jobs, labs as labs_mod, mail, models, redeploy, references as references_mod, reporting, services, usage
from .config import (ANON_INPUT_RETENTION_HOURS, ANON_OWNER_EMAIL, ANON_RETENTION_DAYS,
                     INPUT_RETENTION_HOURS, RETENTION_DAYS, USER_QUOTA_BYTES, is_internal_email,
                     settings)
from .db import get_session, init_db
from . import db as db_mod
from . import lineups as lineups_mod, primers as primers_mod
from . import audit, portal_settings          # 1.3.1: retention limits and the audit trail
from . import api_tokens                      # 1.3.1: the API's personal tokens

log = logging.getLogger("plasvalidate")
_HERE = Path(__file__).resolve().parent

# No /docs, /redoc or /openapi.json: nothing in the portal uses them, and on a public server
# they publish every route and its parameters (and /docs loads Swagger UI from a CDN).
# The largest ID the database can hold: Postgres INTEGER columns, the narrower of the two
# databases the portal runs on. A bigger one in a path is a 404 like any missing ID, before
# the database sees it (SQLite raised OverflowError binding it: a 500).
_MAX_DB_ID = 2 ** 31 - 1
# A whole number written in plain ASCII digits, at most as long as _MAX_DB_ID. FastAPI's own
# int parsing also takes '-5', '+5', '5_000', ' 5' and '5.0', and str.isdigit() takes '²'
# (which int() then refuses), so neither decides on its own whether an ID is one.
_ID_DIGITS = re.compile(r"[0-9]{1,10}")
_INT_PATH_PARAMS: dict[int, frozenset[str]] = {}


def _int_path_params(route) -> frozenset[str]:
    """The names of *route*'s integer path parameters (its dependencies' too). Walks the
    route's dependency tree itself: FastAPI's get_flat_dependant is private and 0.142 removed
    it."""
    key = id(route)
    if key not in _INT_PATH_PARAMS:
        names, todo = set(), [getattr(route, "dependant", None)]
        while todo:
            dependant = todo.pop()
            if dependant is None:
                continue
            names.update(p.alias for p in dependant.path_params
                         if p.field_info.annotation is int)
            todo.extend(dependant.dependencies)
        _INT_PATH_PARAMS[key] = frozenset(names)
    return _INT_PATH_PARAMS[key]


def _ids_in_range(request: Request) -> None:
    """Every integer path parameter is a whole number from 1 to the database's largest ID, or
    the request is the 404 a missing ID gets, before FastAPI parses it (a 422) or the
    database binds it (SQLite's OverflowError, a 500)."""
    for name in _int_path_params(request.scope.get("route")):
        value = request.path_params.get(name)
        if value is None:
            continue
        if isinstance(value, int):          # a {name:int} route has parsed it already
            ok = 1 <= value <= _MAX_DB_ID
        else:
            ok = bool(_ID_DIGITS.fullmatch(value)) and 1 <= int(value) <= _MAX_DB_ID
        if not ok:
            raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")


app = FastAPI(title="PlasValidate", version=__version__,
              docs_url=None, redoc_url=None, openapi_url=None,
              dependencies=[Depends(_ids_in_range)])
# 30-day session cookie; combined with a persisted secret_key (see config.py) a login
# survives both browser restarts and server restarts.
app.add_middleware(
    SessionMiddleware, secret_key=settings.secret_key,
    max_age=30 * 24 * 3600, same_site="lax",
    # Secure flag: browsers only send the cookie over HTTPS. Off for local/HTTP testing,
    # on in deployment (PLASVALIDATE_HTTPS_ONLY=1). same_site=lax blocks the cookie on
    # cross-site POSTs (baseline CSRF defence) while allowing the OAuth redirect later.
    https_only=settings.session_https_only,
    session_cookie="plasvalidate_session",
)
app.mount("/static", StaticFiles(directory=str(_HERE / "static")), name="static")
templates = Jinja2Templates(directory=str(_HERE / "templates"))


def _fmt_hours(hours: int) -> str:
    """24 -> '24 hours', 168 -> '7 days' (whole days read as days)."""
    if hours % 24 == 0 and hours >= 48:
        return f"{hours // 24} days"
    return f"{hours} hour{'s' if hours != 1 else ''}"


# Retention wording shared by every template, so the text always matches the reaper.
# A release's own scripts and stylesheet: their links carry the version, so a browser fetches
# them afresh after a release instead of drawing the new page with the old ones (1.2.4 showed
# the old run table until a hard reload).
templates.env.globals["asset_v"] = __version__


def _result_retention_text(run) -> str:
    days = services.result_retention_days(run)
    return "until you delete them" if days is None else f"{days} days"


class _RetentionPolicy(dict):
    """The retention wording every template shares (``retention_policy.results`` and the
    rest), read from the limits in force (portal_settings: the environment's defaults, or what
    a superuser saved on the Settings page) each time, so the text always matches the clean-up.
    The annotation cache's wording is fixed at start and kept in the dict itself."""

    _LIVE = ("input", "results", "anon_input", "anon_results", "choices",
             "keep_until_deleted", "audit_days")

    def __missing__(self, key):
        if key not in self._LIVE:
            raise KeyError(key)
        p = portal_settings.current()
        if key == "input":
            return _fmt_hours(p.input_hours)
        if key == "results":
            return f"{p.results_days} days"
        if key == "anon_input":
            return _fmt_hours(p.anon_input_hours)
        if key == "anon_results":
            return f"{p.anon_results_days} days"
        if key == "choices":                      # the owner's choices: "7, 30 or 90 days"
            days = [str(d) for d in p.choices]
            text = (", ".join(days[:-1]) + " or " + days[-1]) if len(days) > 1 else days[0]
            return f"{text} days"
        return getattr(p, key)

    def __getattr__(self, name):
        try:
            return self[name]
        except KeyError:
            raise AttributeError(name) from None


templates.env.globals.update(
    input_retention=lambda run: _fmt_hours(services.input_retention_hours(run)),
    result_retention=_result_retention_text,
    retention_policy=_RetentionPolicy({
        # entries in the pLannotate cache go once unused this long
        "annotate_cache": f"{settings.annotate_cache_days:g} days",
        "annotate_cache_on": settings.annotate_cache_enabled,
        "annotate_cache_per_user": settings.annotate_cache_per_user,
    }),
    # the run-level second-plasmid source, under a sample's verdict (defined below)
    second_plasmid=lambda sample: _second_plasmid(sample),
    second_text=lambda sample: _crosscheck_label(sample).get("second_text"),
    second_url=lambda sample: (_crosscheck_label(sample).get("second") or {}).get("url"),
    second_version_url=lambda sample: _second_version_url(sample),
    control_text=lambda sample: _crosscheck_label(sample).get("control_text"),
    mix_tip=lambda sample: _mix_tip(sample),
    mix_summary=lambda sample: _mix_summary(sample),
    same_as=lambda sample: _same_as(sample),
    same_group=lambda sample: _same_group(sample),
    same_link=lambda sample: _same_link(sample),
    best_clone=lambda sample: _best(sample),
    # a stored job/comparison error as this viewer may see it
    shown_error=lambda text, viewer=None: _shown_error(text, viewer),
    # a finished sample's check against the run's references (Job.reference_result)
    ref_result=lambda job: _ref_result(job),
    # 1.3.5: the QC column's ring and the Validation column's pill, each on its own
    validation_of=lambda job: _validation(job),
    qc_ring=lambda job: _qc_ring(job),
    refval_validation=lambda v: _refval_validation(v),
    val_pop=lambda sample: _val_pop(sample),
    # the % linearised column: shown when a sample has a cut site, filled once it has run
    linearised=lambda job: _linearised(job),
    show_linearised=lambda run: _show_linearised(run),
    ref_tally=lambda run: services.reference_tally(run),
    ref_tally_text=lambda t: _ref_tally_text(t),
    ref_class_words=[list(c) for c in services.REFERENCE_CLASSES],
    # a sample's differences from its reference in a few words, and the key that groups the
    # samples carrying the same ones (the run page's Group alike)
    diff_brief=lambda rr: _diff_brief(rr),
    edit_counts=lambda rr: _edit_counts(rr),
    diff_key=lambda rr: _diff_key(rr),
    # the run's primers (its own, or its reference set's) and its line-ups
    primers_info=lambda run: primers_mod.info(run),
    lineup_options=lambda run: lineups_mod.options(run, _deliverables_dir),
)


def _shown_error(text: str | None, viewer=None) -> str | None:
    """A stored job or comparison error for a page: whole for a superuser (the admin views),
    for anyone else with server paths hidden (:func:`jobs.public_error`)."""
    if viewer is not None and getattr(viewer, "is_superuser", False):
        return text
    return jobs.public_error(text)


# --- "Sign in with GitHub" OAuth ------------------------------------------------------- #
# This COEXISTS with the email/password backend - it is not selected by PLASVALIDATE_AUTH_BACKEND.
# The GitHub button and the /auth/github/* routes go live only when both OAuth credentials are
# configured (settings.github_oauth_enabled); the password form works regardless. OAuth is a
# redirect flow and does NOT go through auth.authenticate - the callback calls auth.login_session
# directly (see the github_callback route below).
oauth = OAuth()
_GITHUB_AUTHORIZE_URL = "https://github.com/login/oauth/authorize"
_GITHUB_TOKEN_URL = "https://github.com/login/oauth/access_token"
_GITHUB_API_BASE = "https://api.github.com/"


def _github_client():
    """The registered GitHub OAuth client, or None when GitHub login isn't configured.

    Registered lazily from the CURRENT settings (so a deployment that sets the credentials -
    and the tests - can switch it on without an import-order dance) and cached in the Authlib
    registry thereafter."""
    if not settings.github_oauth_enabled:
        return None
    client = oauth.create_client("github")
    if client is None:
        oauth.register(
            name="github",
            client_id=settings.github_oauth_client_id,
            client_secret=settings.github_oauth_client_secret,
            access_token_url=_GITHUB_TOKEN_URL,
            authorize_url=_GITHUB_AUTHORIZE_URL,
            api_base_url=_GITHUB_API_BASE,
            client_kwargs={"scope": "read:user user:email"},
        )
        client = oauth.create_client("github")
    return client


class _ShareLinkHardening:
    """Security headers for the login-free share routes (``/r/<public_id>/...``).

    Every response under ``/r/`` - including the opaque 404s - is marked un-indexable and
    strips the Referer, so a shared link can't leak into a search index or bleed its token
    to anything the report links out to (see the auth-and-sharing design, section 6). The
    no-login design upload (``POST /demo/compare/<public_id>``) carries the same token in its
    path and renders a page with off-site footer links on every refusal, so it gets the same
    headers. Cheap prefix check; no effect on any other route.

    Plain ASGI, not ``@app.middleware("http")``: that runs the app in a task group, which
    wrapped a 413 raised while a chunked body arrived into an ExceptionGroup, so an oversized
    request got a 500 and a reset connection."""

    _HEADERS = [(b"x-robots-tag", b"noindex, nofollow"), (b"referrer-policy", b"no-referrer")]

    def __init__(self, app):
        self.app = app

    @staticmethod
    def applies(path: str) -> bool:
        return path == "/r" or path.startswith(("/r/", "/demo/compare/"))

    async def __call__(self, scope, receive, send):
        p = scope.get("path", "") if scope["type"] == "http" else ""
        if not self.applies(p):
            await self.app(scope, receive, send)
            return

        async def with_headers(message):
            if message["type"] == "http.response.start":
                drop = {k for k, _v in self._HEADERS}
                headers = [(k, v) for k, v in message.get("headers", []) if k.lower() not in drop]
                message = dict(message, headers=headers + self._HEADERS)
            await send(message)

        await self.app(scope, receive, with_headers)


app.add_middleware(_ShareLinkHardening)


_UNSAFE_METHODS = frozenset({"POST", "PUT", "PATCH", "DELETE"})


def _cross_site(request: Request) -> bool:
    """True when the browser says this request came from another site: ``Sec-Fetch-Site:
    cross-site``, or an Origin (or, without one, a Referer) that isn't this request's own
    scheme and host, built as ``_same_origin`` builds it (behind nginx, uvicorn's proxy headers
    set the scheme). ``Origin: null`` names no site: a form on a page served with
    ``Referrer-Policy: no-referrer`` sends it (the design form under /r/ does), and so do a
    sandboxed frame and a page elsewhere that asks for it. It passes only when the browser
    also says ``Sec-Fetch-Site: same-origin``. A request with none of these headers (a
    non-browser client) passes."""
    fetch_site = request.headers.get("sec-fetch-site", "").strip().lower()
    if fetch_site == "cross-site":
        return True
    if request.headers.get("origin", "").strip().lower() == "null":
        return fetch_site != "same-origin"
    return not _same_origin(request)


def _bearer_api_request(scope) -> bool:
    """A request to the API (/api/v1/...) with an ``Authorization: Bearer`` header: the one
    kind the cross-site check skips. A browser can't attach that header to a request another
    site makes without a CORS preflight, and the portal answers none; and the API never reads
    the session cookie (api_v1.StrippedCookies)."""
    if not scope.get("path", "").startswith("/api/v1/"):
        return False
    for key, value in scope.get("headers", []):
        if key == b"authorization" and value[:7].lower() == b"bearer ":
            return True
    return False


class _CrossSiteGuard:
    """Refuse a state-changing request (POST, PUT, PATCH, DELETE) that another site's page
    made the browser send: 403 before any route runs. SameSite=Lax keeps the session cookie
    off a cross-site POST, but not off one from a sibling subdomain (same site), nor in a
    browser without SameSite, and the no-login routes need no cookie at all. Nothing is
    exempt: no route has to accept a cross-site POST (the GitHub OAuth callback is a GET, and
    there are no webhooks). Plain ASGI, like _ShareLinkHardening."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if (scope["type"] == "http" and scope["method"] in _UNSAFE_METHODS
                and not _bearer_api_request(scope)
                and _cross_site(Request(scope))):
            await JSONResponse({"detail": "cross-site request refused"},
                               status_code=status.HTTP_403_FORBIDDEN)(scope, receive, send)
            return
        await self.app(scope, receive, send)


app.add_middleware(_CrossSiteGuard)


# The portal's Content-Security-Policy. Every script, style, image and fetch the portal
# uses is its own (inline <script>/<style> and style= attributes included, hence
# 'unsafe-inline'); the only data: image is the select chevron in app.css. No fonts, frames,
# plugins or workers come from anywhere, no form posts off-site, and GitHub sign-in is a
# link and a redirect, not a form. So an injected <script src>, a fetch or beacon to another
# host, a <base> hijack or an off-site form post is refused even if escaping ever slips.
# Inline script is still allowed: closing that needs nonces (no inline handlers) first.
# frame-ancestors keeps the old rule: only this origin may frame a page (none does).
_CSP = ("default-src 'self'; script-src 'self' 'unsafe-inline'; "
        "style-src 'self' 'unsafe-inline'; img-src 'self' data:; connect-src 'self'; "
        "font-src 'self'; object-src 'none'; base-uri 'none'; form-action 'self'; "
        "frame-src 'none'; frame-ancestors 'self'")
_PERMISSIONS_POLICY = "camera=(), microphone=(), geolocation=(), payment=()"


class _SecurityHeaders:
    """Default security headers on every response. Each is added only when the response
    doesn't already carry it, so a route can set its own (a stricter CSP for one page, its
    own Cache-Control). The share routes' ``no-referrer`` comes from _ShareLinkHardening,
    which sits inside this layer, so it is already there and stays.

    - ``X-Content-Type-Options: nosniff``: a download is never run as a script or style.
    - ``Content-Security-Policy``: see ``_CSP`` above.
    - ``Referrer-Policy: same-origin``: a link to another site carries no Referer.
    - ``Permissions-Policy``: no page may ask for the camera, microphone, location or payment.
    - ``Cross-Origin-Opener-Policy: same-origin``: a page opened from another site can't
      reach this one through ``window.opener`` (GitHub sign-in is a redirect, not a popup).
    - ``Cache-Control: no-store`` on everything but ``/static``: pages, JSON and downloads
      can name share links, reports and runs, and must not come back from the browser's
      cache on a shared machine after sign-out. The bundled demo files set their own
      ``public`` caching and keep it.
    - ``Strict-Transport-Security: max-age=N`` only when the portal runs HTTPS-only
      (``PLASVALIDATE_HTTPS_ONLY=1``), N from ``PLASVALIDATE_HSTS_MAX_AGE`` (default one
      day; raise it once HTTPS is known to be stable). Never ``includeSubDomains`` or
      ``preload``: the portal can't speak for other hosts on its domain.

    Plain ASGI, like _ShareLinkHardening."""

    _HEADERS = [(b"x-content-type-options", b"nosniff"),
                (b"content-security-policy", _CSP.encode()),
                (b"referrer-policy", b"same-origin"),
                (b"permissions-policy", _PERMISSIONS_POLICY.encode()),
                (b"cross-origin-opener-policy", b"same-origin")]
    _NO_STORE = (b"cache-control", b"no-store")

    def __init__(self, app):
        self.app = app

    @classmethod
    def defaults(cls, path: str) -> list[tuple[bytes, bytes]]:
        """The headers this layer gives a response for *path*, where it lacks them."""
        headers = list(cls._HEADERS)
        if not (path == "/static" or path.startswith("/static/")):
            headers.append(cls._NO_STORE)
        if settings.session_https_only:
            headers.append((b"strict-transport-security",
                            f"max-age={settings.hsts_max_age}".encode()))
        return headers

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return
        path = scope.get("path", "")

        async def with_headers(message):
            if message["type"] == "http.response.start":
                headers = list(message.get("headers", []))
                present = {k.lower() for k, _v in headers}
                headers += [(k, v) for k, v in self.defaults(path) if k not in present]
                message = dict(message, headers=headers)
            await send(message)

        await self.app(scope, receive, with_headers)


app.add_middleware(_SecurityHeaders)


# Request-body ceilings. Every form a route parses with request.form() is read whole, any file
# part spooled to a temp file, before the route's own byte budget applies; this bounds them
# all. The upload routes stream their bodies themselves and enforce the per-run caps exactly;
# the ceilings here only stop a body that could never fit.
_MAX_FORM_BYTES = 4 * 1024**2        # login, settings and bulk-action forms are tiny
_BODY_SLACK = 64 * 1024              # multipart headers and the relpath field around a file
_RUN_FILE_PATH = re.compile(r"^/runs/upload/[^/]+/file$")
_ANON_FILE_PATH = re.compile(r"^/demo/upload/[^/]+/file$")
_SHEET_PATH = re.compile(r"^/(runs|demo)/upload/[^/]+/sheet$")
_API_FILE_PATH = re.compile(r"^/api/v1/uploads/[^/]+/files$")
_API_SHEET_PATH = re.compile(r"^/api/v1/uploads/[^/]+/sample-sheet$")
_API_DESIGN_PATH = re.compile(r"^/api/v1/uploads/[^/]+/references$")


def _body_limit(path: str) -> int:
    if _RUN_FILE_PATH.match(path) or _API_FILE_PATH.match(path):
        return MAX_RUN_BYTES + _BODY_SLACK
    if _ANON_FILE_PATH.match(path):
        return MAX_ANON_RUN_BYTES + _BODY_SLACK
    if _SHEET_PATH.match(path) or _API_SHEET_PATH.match(path):
        return _MAX_SHEET_BYTES + _BODY_SLACK
    if path == "/references" or _API_DESIGN_PATH.match(path):
        return references_mod.MAX_REF_SET_BYTES + _BODY_SLACK
    return _MAX_FORM_BYTES


class _RequestSizeLimit:
    """Refuse a request body larger than its route allows: up front from Content-Length, and
    by counting as it arrives when the body is chunked."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http" or scope["method"] in ("GET", "HEAD", "OPTIONS"):
            await self.app(scope, receive, send)
            return
        limit = _body_limit(scope["path"])
        declared = None
        for key, value in scope.get("headers", []):
            if key == b"content-length":
                try:
                    declared = int(value)
                except ValueError:
                    declared = None
        if declared is not None and declared > limit:
            await JSONResponse({"detail": "request body too large"},
                               status_code=status.HTTP_413_REQUEST_ENTITY_TOO_LARGE)(
                scope, receive, send)
            return
        seen = 0

        async def counted():
            nonlocal seen
            message = await receive()
            if message["type"] == "http.request":
                seen += len(message.get("body", b""))
                if seen > limit:
                    raise HTTPException(status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
                                        "request body too large")
            return message

        await self.app(scope, counted, send)


app.add_middleware(_RequestSizeLimit)


class _HeadAsGet:
    """Answer HEAD as the matching GET, without the body. FastAPI registers each route for
    exactly the methods its decorator names and every page is ``@app.get``, so HEAD got a 405
    everywhere, while HTTP requires HEAD wherever GET works; uptime monitors and ``curl -I``
    send it. The status and headers (Content-Length included) are GET's. Added last, so it is
    the outermost layer and every route, mount and middleware sees a GET."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http" or scope["method"] != "HEAD":
            await self.app(scope, receive, send)
            return

        async def headers_only(message):
            if message["type"] == "http.response.body":
                # The headers are out; end the response and stop the app, which would
                # otherwise read a whole file, or build a whole export, to be thrown away.
                await send({"type": "http.response.body", "body": b"", "more_body": False})
                raise _HeadDone
            await send(message)

        try:
            await self.app(dict(scope, method="GET"), receive, headers_only)
        except _HeadDone:
            pass


class _HeadDone(Exception):
    """Raised through the app once a HEAD response has its headers, to stop the body."""


app.add_middleware(_HeadAsGet)


@app.on_event("startup")
def _startup() -> None:
    settings.ensure_dirs()
    init_db()
    errorlog.install("web")             # ERRORs to the admin error log (/admin/errors)
    log.info("PlasValidate - %s", settings.resources.summary())
    for w in settings.resources.warnings:
        log.warning("resources: %s", w)
    if settings.secret_is_ephemeral:
        log.warning("session secret is ephemeral (couldn't persist a key) - logins won't "
                    "survive a restart; set PLASVALIDATE_SECRET_KEY or fix data-dir perms")


_MONITOR_INTERVAL = int(os.environ.get("PLASVALIDATE_MONITOR_INTERVAL", "60"))


async def _watchdog_tick() -> None:
    """One watchdog pass, on the web worker that holds the lock this tick (a lock file in the
    data directory while Redis is down)."""
    won = jobs.try_monitor_lock(_MONITOR_INTERVAL - 5)
    if won is None:
        won = await asyncio.to_thread(jobs.try_file_monitor_lock, _MONITOR_INTERVAL - 5)
    if won:
        await asyncio.to_thread(jobs.reap_stalled_jobs)
        # storage hygiene: drop upload sessions abandoned before finalize,
        # delete runs past the retention window (or abandoned drafts), and age
        # out pLannotate cache entries.
        await asyncio.to_thread(services.purge_orphan_uploads)
        await asyncio.to_thread(services.sweep_stale_parts)
        await asyncio.to_thread(services.purge_expired_inputs)
        await asyncio.to_thread(services.purge_expired_runs)
        await asyncio.to_thread(services.prune_annotate_cache)
        await asyncio.to_thread(jobs.sweep_idle_scratch)
        await asyncio.to_thread(mail.sweep)      # finished-run mail and expiry reminders
        await asyncio.to_thread(_prune_error_log)
        await asyncio.to_thread(_prune_audit)
        jobs.record_watchdog_tick()


def _prune_audit() -> None:
    """Age out the audit trail (audit.prune). A failure here must not stop the tick."""
    try:
        with db_mod.SessionLocal() as db:
            audit.prune(db)
            api_tokens.prune(db)
    except Exception as exc:
        log.warning("audit trail not pruned: %s", exc)


def _prune_error_log() -> None:
    """Age out the admin error log. A failure here must not stop the tick being recorded."""
    try:
        with db_mod.SessionLocal() as db:
            errorlog.prune(db)
    except Exception as exc:
        log.warning("error log not pruned: %s", exc)


@app.on_event("startup")
async def _start_watchdog() -> None:
    """Periodically reap hung / lost RUNNING jobs. A Redis lock ensures only ONE web
    worker actually runs the scan each tick, so multi-worker deployments don't duplicate."""
    async def loop():
        while True:
            await asyncio.sleep(_MONITOR_INTERVAL)
            try:
                await _watchdog_tick()
            except Exception:
                log.exception("watchdog tick failed")

    asyncio.create_task(loop())


def _wants_html(request: Request) -> bool:
    """A browser page request (not an /api JSON call)."""
    if request.url.path.startswith("/api/"):
        return False
    return "text/html" in request.headers.get("accept", "")


def _safe_next(target: str | None, default: str) -> str:
    """Only allow same-site relative paths as a redirect target (no open redirect).

    Rejects protocol-relative ``//host`` and its backslash variant ``/\\host`` (browsers
    normalise ``\\`` to ``/``, so ``/\\evil.com`` would otherwise redirect off-site)."""
    if target and target.startswith("/") and not target.startswith("//") and "\\" not in target:
        return target
    return default


def _client_ip(request: Request) -> str:
    """The caller's IP for rate limiting. Behind NGINX, uvicorn's proxy-header handling
    (trusted only from the local proxy) rewrites ``request.client`` to the real client,
    so we don't parse X-Forwarded-For ourselves (which a client could spoof)."""
    return request.client.host if request.client else "?"


def _same_origin(request: Request) -> bool:
    """Same-origin check for state-changing auth POSTs (login/register). SameSite=Lax does
    NOT stop login CSRF -- a top-level cross-site form POST still carries the cookie -- but a
    cross-origin form submission always sends an Origin header, so we can reject it. If
    neither Origin nor Referer is present (rare, e.g. a strict referrer policy) we allow, to
    avoid breaking legitimate same-origin clients that omit both. _CrossSiteGuard applies the
    same test to every state-changing request."""
    src = request.headers.get("origin") or request.headers.get("referer")
    if not src:
        return True
    from urllib.parse import urlsplit
    o = urlsplit(src)
    return (o.scheme, o.hostname, o.port) == (request.url.scheme, request.url.hostname, request.url.port)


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
        # Any other error on a browser page (404 report-not-found, 409, 5xx) gets a friendly
        # page with a way back, instead of a raw JSON blob. Logged-in users go to their
        # console; anonymous visitors (e.g. an expired /r/ share link) go home.
        logged_in = bool(request.session.get("user_id"))
        return templates.TemplateResponse(
            request, "error.html",
            {"code": exc.status_code, "detail": exc.detail,
             "home_url": "/dashboard" if logged_in else "/",
             "home_label": "Return to dashboard" if logged_in else "Back to home"},
            status_code=exc.status_code,
        )
    return JSONResponse({"detail": exc.detail}, status_code=exc.status_code)


@app.exception_handler(OverflowError)
async def _overflow_is_not_found(request: Request, exc: OverflowError):
    """A number too large for the database (an ID that slipped past _ids_in_range, in a form
    field or a query) is the 404 a missing one gets, not a 500."""
    log.info("OverflowError on %s, answered 404: %s", request.url.path, exc)
    return await _auth_aware_errors(
        request, StarletteHTTPException(status.HTTP_404_NOT_FOUND, "not found"))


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


def _linearised(job) -> dict | None:
    """The % linearised cell of a finished sample measured at a cut site (Job.linearisation,
    information only): the share, its 95% interval under it, and the counts in the tooltip;
    or what stopped the measure. None for a sample without a cut site."""
    if not job or job.status != models.JOB_DONE or not job.linearisation:
        return None
    try:
        rec = json.loads(job.linearisation)
    except (TypeError, ValueError):
        return None
    from validation_engine import linearisation as lin
    site = f"{rec.get('enzyme')}, {rec.get('site')}" if rec.get("enzyme") else rec.get("site")
    if rec.get("linearised") is None:
        return {"pct": None, "text": lin.percent(rec), "sub": "",
                "title": f"Cut site {site}. {lin.status_note(rec)} Information only."}
    share, lo, hi = (rec[k] * 100 for k in ("linearised", "ci_low", "ci_high"))
    f = ".1f" if hi - lo < 4 else ".0f"
    return {"pct": round(share, 1), "text": f"{share:{f}}%", "sub": f"95% CI {lo:{f}}-{hi:{f}}%",
            "title": (f"Linearised at the cut site ({site}, {lin.where(rec)}): "
                      f"{rec['read_ends_at_site']:,} read ends at the site, two per cut "
                      f"molecule, and {rec['reads_through']:,} reads running through it, one "
                      "per uncut molecule. Information only.")}


def _cut_site_of(sample: models.Sample) -> str:
    """The cut site a sample is measured at: its own (its sample sheet's), else its
    configuration's; "" for none."""
    if sample.cut_site:
        return sample.cut_site
    cfg = sample.configuration
    if cfg is None or cfg.builtin:
        return ""
    return str(configs_mod.overrides_of(cfg).get("cut_site") or "")


def _show_linearised(run: models.Run) -> bool:
    """Whether the run page has a % linearised column: a sample with a cut site, or one
    already measured."""
    return any(_cut_site_of(s) or (s.job and s.job.linearisation) for s in run.samples)


def _job_row(sample: models.Sample, positions: dict | None = None,
             expiry: "tuple[str | None, str | None] | None" = None, *,
             full_error: bool = False) -> dict:
    """One console row. ``full_error`` (a superuser's console) keeps the stored error text
    whole; anyone else gets it with server paths hidden (:func:`jobs.public_error`)."""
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
        # Per-report share token, so the console/run-detail poll can keep each finished row's
        # "Share" affordance live without wiping it. Only ever sent to the owner-gated poll.
        "public_id": sample.public_id,
        "barcode": sample.barcode,
        "alias": sample.alias,
        "client": sample.client.name if sample.client else None,
        "status": job.status if job else "pending",
        # 1-based place in the shared waiting line (both lanes), set only while queued.
        "queue_pos": (positions.get(job.rq_id)
                      if (positions and job and job.status == models.JOB_QUEUED) else None),
        "verdict": job.verdict if job else None,
        "reason": job.verdict_reason if job else None,   # WARN/FAIL explanation for the pill tooltip
        # a sample run with the Fast preset: its name and the checks it did not run (1.3.1)
        "preset": (job.preset or "") if job and job.status == models.JOB_DONE else "",
        "preset_note": (configs_mod.preset_note(job.preset)
                        if job and job.status == models.JOB_DONE else ""),
        "length": job.length if job else None,
        "length_range": job.length_range if job else None,
        # how much of it was cut at its cut site (information only); None without one
        "linearised": _linearised(job),
        # read-anchored consensus base changes (for the run-average of the 3 stats)
        "subs": job.refine_subs if job else None,
        "ins": job.refine_inserted_bp if job else None,
        "del": job.refine_deleted_bp if job else None,
        "stage": stage,
        "elapsed": elapsed,
        "eta": None,
        "viewable": bool(job and job.is_viewable),
        "error": (job.error if full_error else jobs.public_error(job.error)) if job else None,
        "error_help": jobs.explain_error(job.error) if job else None,
        # Passed in by the caller, computed ONCE per run: both walk every sample of the run,
        # so computing them per sample made the console poll quadratic in run size.
        "expires": expiry[0] if expiry else _run_expiry_iso(sample.run),
        "input_expires": expiry[1] if expiry else _input_expiry_iso(sample.run),
        "second_plasmid": _second_plasmid(sample),
        "mix_tip": _mix_tip(sample),
        "mix_summary": _mix_summary(sample),
        # the check against the run's references, for the Reference column and its tally
        "ref": _ref_result(job),
        # the Validation cell before its check: the design chosen for it, or the closest
        "ref_waiting": (sample.reference.name if sample.reference_mode == "chosen"
                        and sample.reference else "closest match"),
        "validation": _validation(job) if job and job.status == models.JOB_DONE else None,
        "qc_steps": _qc_steps(job) if job and job.status == models.JOB_DONE else None,
        "ref_mode": sample.reference_mode if sample.run.ref_set_id else None,
        "ref_class": (services.reference_class(_ref_result(job), job)
                      if sample.run.ref_set_id and sample.reference_mode != models.REF_NONE
                      else None),
        "same_as": _same_as(sample),
        "same_group": _same_group(sample),
        "same_link": _same_link(sample),
        "best": _best(sample),
        # a blank well, and what the run-level check found in it; a second plasmid assembled
        "control": sample.role == models.ROLE_NEGATIVE,
        "control_text": _crosscheck_label(sample).get("control_text"),
        "second_text": _crosscheck_label(sample).get("second_text"),
        "second_url": (f"/samples/{sample.id}/download/second"
                       if (_crosscheck_label(sample).get("second") or {}).get("url") else None),
        "second_version_url": _second_version_url(sample),
    }


def _crosscheck_pending(run: models.Run) -> bool:
    """Every sample has finished but the run-level source check hasn't stored its labels yet
    (it runs just after the last sample, for up to about a minute): the run page keeps
    polling a little longer so they appear without a reload."""
    return services.crosscheck_pending(run)


def _crosscheck_label(sample: models.Sample) -> dict:
    """The sample's run-level labels, naming the other samples as they are called now."""
    if not sample.crosscheck:
        return {}
    try:
        label = json.loads(sample.crosscheck) or {}
    except ValueError:
        return {}
    names = {s.barcode: s.alias for s in sample.run.samples if s.alias}
    return jobs.crosscheck_named(label, names)


def _crosscheck_json(sample: models.Sample) -> str | None:
    """The labels for a served report (reporting.with_crosscheck), or None."""
    label = _crosscheck_label(sample)
    return json.dumps(label) if label else None


def _diff_brief(rr: dict) -> str:
    """The run page's differences for one sample (console.js diffBrief words it the same): the
    most serious in a few words, "+N more" for the rest, and every one on hover. A check
    stored before the words were kept says only how many. HTML."""
    n = rr.get("n_differences") or 0
    words = rr.get("differences") or []
    if not words:
        return f'<span class="mut yes">{n} difference{"" if n == 1 else "s"}</span>'
    tip = escape("\n".join(words))
    out = f'<span class="mut yes dwords" title="{tip}">{escape(words[0])}</span>'
    if len(words) > 1:
        out += f' <span class="dmore" title="{tip}">+{len(words) - 1} more</span>'
    return out


def _edit_counts(rr: dict) -> str | None:
    """"1 ins · 0 sub · 2 del": a sample's differences from its reference by kind, counted as
    changes (a 10-base deletion is one), beside the identity on the run page (console.js
    editCounts and run_share.html word it the same). None without differences, or for a check
    stored before insertions and deletions were counted apart."""
    if not rr.get("aligned") or not rr.get("n_differences"):
        return None
    ins, sub, dels = rr.get("insertions"), rr.get("snps"), rr.get("deletions")
    if ins is None or sub is None or dels is None:
        return None
    return f"{ins} ins · {sub} sub · {dels} del"


def _diff_key(rr: dict) -> str:
    """What makes two samples' differences the same, for Group alike: empty without any, the
    set of changes when stored, else unknown (the check predates it)."""
    if not rr.get("aligned"):
        return "?"
    if not rr.get("n_differences"):
        return ""
    return rr.get("difference_key") or "?"


# a Validation's colour on the run page (MATCH green, DIFFERS blue, PARTIAL amber, NO MATCH
# red, NOT COMPARED grey), by tally class and by state; console.js and run_share.html the same
VALIDATION_TALLY_CLASS = {"match": "ok", "differs": "info", "partial": "warn", "no_match": "bad"}
_VALIDATION_PILL = {"MATCH": "pass", "DIFFERS": "info", "PARTIAL": "warn", "NO_MATCH": "fail",
                    "NOT_COMPARED": "na"}


def _validation(job: "models.Job | None") -> dict | None:
    """A finished sample's Validation (reference_validation.validation) from its stored
    check, with the pill's class; None without a design."""
    rr = _ref_result(job)
    if rr is None:
        return None
    from validation_engine.reference_validation import validation
    v = dict(rr.get("validation") or validation(rr))
    v["cls"] = _VALIDATION_PILL.get(v["state"], "na")
    return v


def _refval_validation(v: "models.RefValidation") -> dict | None:
    """A finished "Validate against a design" run's Validation, from its stored check (and the
    design its name names, when another), with the pill's class; None for one with no check
    stored."""
    try:
        details = json.loads(v.details or "{}") or {}
    except ValueError:
        return None
    if not details.get("status"):
        return None
    from validation_engine.reference_validation import check_validation
    out = check_validation(details, v.reference_name or v.ref_name or "", details.get("intended"))
    out["cls"] = _VALIDATION_PILL.get(out["state"], "na")
    return out


def _qc_steps(job: "models.Job | None") -> list | None:
    """A finished sample's QC by step (qc.qc_steps, stored as the sample finished), or None
    for one run before 1.3.5 or a blank well."""
    if job is None or not getattr(job, "qc_steps", None):
        return None
    try:
        return json.loads(job.qc_steps)
    except ValueError:
        return None


_RING_COLOURS = {"pass": "#1E8A5A", "warn": "#B7791F", "fail": "#C0392B"}


def _qc_ring(job: "models.Job | None") -> str:
    """The QC ring (1.3.5): one arc per step in its colour, a button whose popover (pvpop.js)
    gives each step and why, as HTML (the template marks it safe; every text in it is escaped
    here). console.js qcRing draws the same."""
    steps = _qc_steps(job)
    if not steps:
        return ""
    size, c, r, gap = 26, 13.0, 10.0, 0.3
    unit = (2 * math.pi - len(steps) * gap) / len(steps)
    a, paths = gap / 2, []
    for st in steps:
        x0, y0 = c + r * math.sin(a), c - r * math.cos(a)
        x1, y1 = c + r * math.sin(a + unit), c - r * math.cos(a + unit)
        large = 1 if unit > math.pi else 0
        paths.append(f'<path d="M{x0:.2f} {y0:.2f} A{r} {r} 0 {large} 1 {x1:.2f} {y1:.2f}" '
                     f'fill="none" stroke="{_RING_COLOURS.get(st["state"], "#D5DDDB")}" '
                     f'stroke-width="5"/>')
        a += unit + gap
    sample = job.sample
    pop = json.dumps({"k": "qc", "sample": sample.alias or sample.barcode, "verdict": job.verdict,
                      "steps": steps, "url": _report_url(sample)})
    said = "QC by step: " + ", ".join(f'{st["label"]} {st["state"].upper()}' for st in steps)
    return (f'<button type="button" class="qcring" data-pop-key="qc-{sample.id}" data-pop="{escape(pop)}" '
            f'aria-haspopup="dialog" aria-expanded="false" aria-label="{escape(said)}">'
            f'<svg width="{size}" height="{size}" viewBox="0 0 {size} {size}" '
            f'aria-hidden="true">{"".join(paths)}</svg></button>')


def _report_url(sample: models.Sample) -> str:
    """The sample's report, at its public link when it has one (as the Report link)."""
    return f"/r/{sample.public_id}" if sample.public_id else f"/samples/{sample.id}/report"


def _val_pop(sample: models.Sample) -> str:
    """The Validation popover's data (pvpop.js), as JSON, for the Validation pill."""
    rr = _ref_result(sample.job) or {}
    return json.dumps({"k": "val", "sample": sample.alias or sample.barcode,
                       "v": _validation(sample.job), "name": rr.get("name", ""),
                       "cover": rr.get("cover"), "table": rr.get("diff_table") or [], "total": rr.get("n_differences") or 0,
                       "diffs": [] if rr.get("diff_table") else (rr.get("differences") or []),
                       "url": _report_url(sample)})


def _ref_tally_text(t: dict) -> str:
    """services.reference_tally as the run page's line (HTML; console.js and run_share.html
    word it the same): identical always shown, the rest when there are any."""
    parts = []
    for key, one, many in services.REFERENCE_CLASSES:
        n = t.get(key) or 0
        if key != "match" and not n:
            continue
        cls = VALIDATION_TALLY_CLASS.get(key, "") if n or key == "match" else ""
        words = f"{n} {one if n == 1 else many}"
        parts.append(f'<span class="{cls}">{words}</span>' if cls else words)
    return " · ".join(parts)


def _ref_result(job: "models.Job | None") -> dict | None:
    """A job's stored reference check (reference_validation.run_summary), or None."""
    if job is None or not job.reference_result:
        return None
    try:
        return json.loads(job.reference_result)
    except ValueError:
        return None


def _second_plasmid(sample: models.Sample) -> str | None:
    """The run's other plasmids this sample's reads include above the bleed level, short
    ("barcode24 (pUC-GFP) 31%"), for the run pages' MIX flag and Batch identity card
    (jobs.run_crosscheck), or None."""
    return _crosscheck_label(sample).get("second_plasmid")


def _second_version_url(sample: models.Sample, public_id: str | None = None) -> str | None:
    """The download of the sample's second version (1.3.4: the other version of a sample
    holding two, built from the reads that carry it), or None when it has none."""
    job = sample.job
    if job is None or job.status != models.JOB_DONE:
        return None
    ddir = _deliverables_dir(sample)
    if ddir is None or not (ddir / _ARTIFACTS["second_version"](sample)).is_file():
        return None
    return (f"/r/{public_id}/download/second_version" if public_id
            else f"/samples/{sample.id}/download/second_version")


def _mix_tip(sample: models.Sample) -> str | None:
    """Each plasmid of the run this sample contains, one per line: what the MIX flag and the
    Batch identity card show on hover."""
    mixes = _crosscheck_label(sample).get("mixes") or []
    return "\n".join(m["name"] for m in mixes) or None


def _same_as(sample: models.Sample) -> str | None:
    """"differs from the plasmid of barcode21 by only 4 bases (99.92% identical): ...": another
    sample of the run delivered a plasmid at most 0.1% different (jobs.run_crosscheck), or None."""
    return _crosscheck_label(sample).get("same_text")


def _same_link(sample: models.Sample) -> str | None:
    """The Compare page for the sample and the nearest other sample delivering the same
    plasmid (#38), which the SAME label opens; None without one."""
    pairs = _crosscheck_label(sample).get("same") or []
    other = next((x for x in sample.run.samples if pairs and x.barcode == pairs[0][0]), None)
    return f"/compare?a={sample.id}&b={other.id}" if other is not None else None


def _best(sample: models.Sample) -> dict | None:
    """The run's pick for the sample's design, when it is this one (#34): ``{"design", "of",
    "why", "url"}`` (the url opens every clone of the design), or None."""
    best = _crosscheck_label(sample).get("best")
    if not best:
        return None
    return {**best, "url": f"/runs/{sample.run_id}/design-clones?design={quote(best['design'])}",
            "tip": f"Closest to {best['design']} of its {best['of']} clones in this run: "
                   f"{best['why']}. Click for them side by side."}


def _same_group(sample: models.Sample) -> str | None:
    """The line for the run's card: "barcode11 and barcode21 differ by only 5 bases (...)"."""
    return _crosscheck_label(sample).get("same_group")


def _mix_summary(sample: models.Sample) -> str | None:
    """"2 other plasmids · 49% of its plasmid-length reads" for the card, or None."""
    label = _crosscheck_label(sample)
    mixes = label.get("mixes") or []
    if not mixes:
        return None
    n = len(mixes)
    return (f"{n} other plasmid{'s' if n != 1 else ''} · "
            f"{label.get('mix_share', 0) * 100:.0f}% of its plasmid-length reads")


def _run_avg_duration(db: Session, run_id: int) -> float | None:
    """Mean wall-clock of this run's finished jobs, in ONE query. Walking run.samples in
    Python cost a query per sample on every report poll (97 of the poll's 98)."""
    rows = db.execute(
        select(models.Job.started_at, models.Job.finished_at)
        .join(models.Sample, models.Sample.id == models.Job.sample_id)
        .where(models.Sample.run_id == run_id, models.Job.status == models.JOB_DONE)
    ).all()
    durs = [d for started, finished in rows for d in (_elapsed(started, finished),) if d]
    return (sum(durs) / len(durs)) if durs else None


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
    workers this exceeds wall-clock - it's cumulative compute, as asked."""
    total = 0.0
    for s in run.samples:
        j = s.job
        if j and j.started_at:
            total += _elapsed(j.started_at, j.finished_at) or 0.0
    return total


def _run_expiry_iso(run: models.Run) -> str | None:
    """When this run's results will be auto-deleted (ISO 8601), or None if there's nothing
    to save yet. Retention runs from the newest finished sample, matching the reaper."""
    import datetime as _dt
    fins = [s.job.finished_at for s in run.samples if s.job and s.job.finished_at]
    if not fins:
        return None
    days = services.result_retention_days(run)
    if days is None:                       # kept until the owner deletes them
        return None
    last = max(fins)
    if last.tzinfo is None:
        last = last.replace(tzinfo=_dt.timezone.utc)
    return (last + _dt.timedelta(days=days)).isoformat()


def _input_expiry_iso(run: models.Run) -> str | None:
    """When this run's RAW INPUT (kept ``input_retention_hours`` after the run finishes) is deleted (ISO 8601), or
    None if nothing has finished yet or a sample is still active - the reaper skips runs with an
    active sample, so the retention clock hasn't started - or the reads are gone already.
    Matches ``purge_expired_inputs``."""
    import datetime as _dt
    if run.reads_deleted_at is not None:
        return None
    active = {models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING}
    if any((s.job.status if s.job else models.JOB_PENDING) in active for s in run.samples):
        return None
    fins = [s.job.finished_at for s in run.samples if s.job and s.job.finished_at]
    if not fins:
        return None
    last = max(fins)
    if last.tzinfo is None:
        last = last.replace(tzinfo=_dt.timezone.utc)
    return (last + _dt.timedelta(hours=services.input_retention_hours(run))).isoformat()


def _augment_eta(rows: list[dict], workers: int, *, fill: list[dict] = ()) -> dict:
    """Fill per-running-job ETAs and compute a batch ETA from finished-job timings.

    ETA = average completed-job duration − time already elapsed. The batch estimate
    spreads the remaining running + pending work across the worker count. Returns
    ``{eta, avg}`` (None if nothing has finished yet to learn a duration from). The running
    rows in *fill* (the rows sent, when the timings come from more) get their ETA too.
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

    if avg is not None:
        for r in fill:
            if r["status"] == models.JOB_RUNNING:
                r["eta"] = max(0.0, avg - (r["elapsed"] or 0.0))
    batch = ((pending * avg + running_remaining) / max(1, workers)) if avg is not None else None
    return {"eta": batch, "avg": round(avg) if avg else None}


def _sample_or_404(db: Session, sample_id: int) -> models.Sample:
    sample = db.get(models.Sample, sample_id)
    if sample is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return sample


def _owned_run(db: Session, run_id: int, user: models.User, *,
               manage: bool = False) -> models.Run:
    """Fetch a run and 404 unless *user* owns it, is a superuser or is in the run's lab
    (a manager, with *manage*: deleting, share links). The one gate every run-scoped route
    goes through."""
    return auth.authorize_run(db.get(models.Run, run_id), user, manage=manage)


def _may_use_set(db: Session, user: models.User, rs, *, manage: bool = False) -> bool:
    """A reference set *user* may use (theirs, a superuser, or saved to one of their labs);
    with *manage* (change or delete it), a lab member must be a manager."""
    return rs is not None and labs_mod.may(db, user, rs.owner_id, rs.lab_id, manage=manage)


def _sets_for(db: Session, user: models.User, *, every: bool = True) -> list:
    """The reference sets *user* can choose from: their own and their labs' (every set, for a
    superuser, unless not *every*)."""
    return references_mod.list_sets(db, user.id, all_users=every and user.is_superuser,
                                    lab_ids=list(labs_mod.memberships(db, user.id)))


def _owned_sample(db: Session, sample_id: int, user: models.User, *,
                  manage: bool = False) -> models.Sample:
    """Fetch a sample and 404 unless *user* may see its run (_owned_run)."""
    return auth.authorize_sample(db.get(models.Sample, sample_id), user, manage=manage)


def _scope_to_run(run: models.Run, sample_ids: list[int]) -> list[int]:
    """Restrict caller-supplied sample_ids to samples that actually belong to *run*.

    Owning a run doesn't authorize acting on another run's samples: the bulk-* routes take
    a sample_ids list from the form, so without this a user could post their own run_id with
    someone else's sample_ids (IDOR). Every bulk mutation funnels through here."""
    owned = {s.id for s in run.samples}
    return [sid for sid in sample_ids if sid in owned]


# --------------------------------------------------------------------------- #
# public
# --------------------------------------------------------------------------- #
@app.get("/health")
def health() -> dict:
    return {"status": "ok", "version": app.version}


def _readiness() -> tuple[bool, dict]:
    """Whether the portal can do its work, check by check (for /health/ready)."""
    checks: dict = {}
    try:
        db_mod.verify_schema()
        with db_mod.SessionLocal() as s:
            s.execute(select(models.Run.ref_set_id).limit(1)).all()
        checks["database"] = "ok"
    except Exception as exc:                       # noqa: BLE001 - reported, not raised
        checks["database"] = f"failed: {type(exc).__name__}"
    checks["queue"] = "ok" if jobs.queue_available() else "unreachable"
    ok = all(v == "ok" for v in checks.values())
    return ok, checks


def _health_details() -> dict:
    """How the portal is coping, for a monitor: pipeline workers, the oldest queued barcode,
    the data disk, and the watchdog's last tick (which runs the reaping and the retention
    purges). Each problem is also named under ``warnings``; none of them makes the portal
    not ready (a redeploy's workers register a moment after the site answers)."""
    import shutil
    import time
    out: dict = {"warnings": []}
    try:
        from .queue_drain import worker_count
        out["pipeline_workers"] = worker_count(jobs._redis)
        if out["pipeline_workers"] == 0:
            out["warnings"].append("no pipeline workers registered")
    except Exception:                              # noqa: BLE001
        out["pipeline_workers"] = None
    try:
        with db_mod.SessionLocal() as s:
            oldest = s.scalar(select(func.min(models.Job.queued_at))
                              .where(models.Job.status == models.JOB_QUEUED))
        age = _elapsed(oldest, None) if oldest is not None else None
        out["oldest_queued_seconds"] = round(age) if age is not None else None
        if age is not None and age > 3600:
            out["warnings"].append("a barcode has waited in the queue over an hour")
    except Exception:                              # noqa: BLE001
        out["oldest_queued_seconds"] = None
    try:
        du = shutil.disk_usage(settings.data_dir)
        out["disk_used_pct"] = round(100 * du.used / du.total, 1)
        if out["disk_used_pct"] >= _MAX_DISK_PCT:
            out["warnings"].append(f"the data disk is at its {_MAX_DISK_PCT}% upload limit")
    except OSError:
        out["disk_used_pct"] = None
    last = jobs.last_watchdog_tick()
    out["watchdog_last_tick_seconds"] = round(time.time() - last) if last else None
    if last is None or time.time() - last > 5 * _MONITOR_INTERVAL:
        out["warnings"].append("the watchdog (reaping, retention purges) hasn't run lately")
    return out


def _health_details_allowed(request: Request) -> bool:
    """The details are for the host itself (a request that didn't come through the proxy)
    or a monitor holding PLASVALIDATE_HEALTH_TOKEN; to anyone else they are deployment
    topology, as /api/resources is."""
    import hmac
    token = os.environ.get("PLASVALIDATE_HEALTH_TOKEN", "")
    given = request.headers.get("x-health-token", "")
    if token and given and hmac.compare_digest(token.encode(), given.encode()):
        return True
    host = request.client.host if request.client else ""
    return host in ("127.0.0.1", "::1") and "x-forwarded-for" not in request.headers


@app.get("/health/ready")
def health_ready(request: Request) -> Response:
    """Readiness for monitoring and redeploys: the database (with this release's columns) and
    the queue answer. 503 with the failing checks named when not; no paths or secrets. From
    the host itself, or with the health token, also how it is coping (_health_details)."""
    ok, checks = _readiness()
    body = {"status": "ok" if ok else "not ready", "version": app.version, "checks": checks}
    if _health_details_allowed(request):
        body["details"] = _health_details()
    return JSONResponse(body, status_code=200 if ok else 503)


@app.get("/robots.txt")
def robots_txt() -> Response:
    """Keep crawlers out of the login-free share routes: a shared ``/r/<public_id>`` link is
    private-by-unguessable-URL and must never end up in a search index."""
    return Response("User-agent: *\nDisallow: /r/\n", media_type="text/plain")


@app.get("/api/resources")
def api_resources(op=Depends(auth.require_superuser)) -> dict:
    # Superuser-gated: this reports core count, worker split and disk headroom, which is
    # deployment topology an anonymous caller has no need for. It has no in-app callers
    # (the console polls /api/jobs, the Workers page /api/logs, which already returns this
    # same payload), so gating it costs operators nothing. Use /health for liveness probes.
    return settings.resources.as_dict()


@app.get("/", response_class=HTMLResponse)
def index(request: Request, user=Depends(auth.optional_user)):
    # Anonymous visitors get the landing page (what PlasValidate is, the headline numbers, and
    # one click to the no-login upload or the example), never a login wall -- NAR web servers
    # must not require signing in. Signed-in users go to their console.
    if user is None:
        return templates.TemplateResponse(request, "landing.html", {"user": None})
    return RedirectResponse("/dashboard", status_code=302)


# Fixed messages for the ?oauth_error=<code> flag the GitHub callback redirects back with, so
# the callback never has to reflect arbitrary text into the login page (it maps a known code to
# a curated message, or falls back to the generic one).
_OAUTH_LOGIN_ERRORS = {
    "failed": "GitHub sign-in didn't complete. Please try again.",
    "email": ("GitHub didn't share a verified email address, so we couldn't sign you in. "
              "Verify an email on GitHub, or sign in with a password."),
    "banned": "This account has been suspended. Contact an administrator.",
    "exists": ("That email address already has an account here. To use GitHub with it, "
               "sign in with your password, then choose Link GitHub in the bar at the bottom of the page."),
}
_OAUTH_ERROR_FALLBACK = _OAUTH_LOGIN_ERRORS["failed"]

# Offer to link GitHub only to someone with both accounts. When GitHub sign-in is refused
# because its verified email already has a password account, the (pre-sign-in) session keeps
# that email; a password sign-in to the same email in this browser then sets the offer flag, and
# every page shows the bar at the bottom until "Not now" or the link. Nothing links by itself:
# Link GitHub runs the normal owner-initiated link flow (/auth/github/link).
_GITHUB_LINK_PENDING_EMAIL = "github_link_pending_email"
_GITHUB_LINK_OFFER = "github_link_offer"


def _show_github_link_bar(request: Request, user) -> bool:
    return bool(settings.github_oauth_enabled and user is not None and not user.oauth_sub
                and request.session.get(_GITHUB_LINK_OFFER))


templates.env.globals["show_github_link_bar"] = _show_github_link_bar
# a lab member who isn't a manager sees a lab run without its Delete button (labs.py)
templates.env.globals["may_manage_run"] = lambda run, user: auth.owns_run(run, user, manage=True)
templates.env.globals["mail_enabled"] = mail.enabled      # the "email me" options (mail.py)
templates.env.globals["may_manage_set"] = lambda rs, user: labs_mod.may(
    object_session(rs), user, rs.owner_id, rs.lab_id, manage=True)

# Messages for the ?github=<outcome> flag the link flow returns to the console with.
_GITHUB_LINK_NOTICES = {
    "linked": "GitHub is now linked to this account: you can sign in with it from now on.",
    "taken": "That GitHub account is already linked to another PlasValidate account.",
    "failed": "Linking GitHub didn't complete. Please try again.",
}


def _admin_github_only() -> bool:
    """PLASVALIDATE_ADMIN_GITHUB_ONLY: superusers may sign in only with GitHub."""
    return os.environ.get("PLASVALIDATE_ADMIN_GITHUB_ONLY", "").strip().lower() in (
        "1", "true", "yes", "on")


def _login_view(request: Request, *, error: str | None = None, next: str = "",
                status_code: int = 200, notice: str | None = None):
    """Render the sign-in page with the GitHub button shown iff GitHub OAuth is enabled."""
    return templates.TemplateResponse(
        request, "login.html",
        {"error": error, "next": next, "github_oauth_enabled": settings.github_oauth_enabled,
         "notice": notice},
        status_code=status_code)


@app.get("/login", response_class=HTMLResponse)
def login_form(request: Request, next: str = "", oauth_error: str = "", signed_out: str = "",
               user=Depends(auth.optional_user)):
    if user is not None:
        return RedirectResponse(_safe_next(next, "/"), status_code=302)
    error = (_OAUTH_LOGIN_ERRORS.get(oauth_error, _OAUTH_ERROR_FALLBACK)
             if oauth_error else None)
    notice = ("You are signed out everywhere: every device this account was signed in on "
              "will ask to sign in again." if signed_out == "everywhere" else None)
    return _login_view(request, error=error, next=next, notice=notice)


@app.post("/login", response_class=HTMLResponse)
def login(
    request: Request,
    email: str = Form(...),
    password: str = Form(...),
    next: str = Form(""),
    db: Session = Depends(get_session),
):
    if not _same_origin(request):
        raise HTTPException(status.HTTP_403_FORBIDDEN, "cross-origin login blocked")
    ip = _client_ip(request)
    # The address counter covers an IPv6 client's whole /64, as the no-login limits do: an
    # IPv6 client holds the /64 and could otherwise take a fresh address for every guess.
    client = _anon_client_key(ip)
    # Pre-auth gate: throttle the SOURCE IP only, so one address cannot hammer the
    # password check. The account counter is deliberately NOT a pre-auth gate -- checking
    # it before the password would let anyone lock a victim out by burning the account's
    # counter with wrong guesses (a lock-out DoS on someone who knows only the email).
    if auth.login_blocked_ip(client):
        return _login_view(
            request,
            error="Too many failed attempts from this address. Try again in a few minutes.", next=next,
            status_code=status.HTTP_429_TOO_MANY_REQUESTS,
        )
    try:
        user = auth.authenticate(db, email, password)
    except (NotImplementedError, ValueError):
        # A non-local / mis-typed PLASVALIDATE_AUTH_BACKEND leaves authenticate() unwired;
        # show a clear message instead of an opaque 500 on every login (register already does).
        return _login_view(
            request, error="Password login is not configured on this deployment.", next=next,
            status_code=status.HTTP_400_BAD_REQUEST)
    if user is None:
        auth.record_login_failure(client, email)
        # Account-dimension throttle applies ONLY to genuine failures: a valid password is
        # verified above and always logs in, so it is never blocked by the account counter.
        if auth.login_blocked_account(email):
            return _login_view(
                request,
                error="Too many failed attempts on this account. Try again tomorrow.", next=next,
                status_code=status.HTTP_429_TOO_MANY_REQUESTS,
            )
        return _login_view(
            request, error="Invalid email or password.", next=next,
            status_code=status.HTTP_401_UNAUTHORIZED,
        )
    auth.reset_login_failures(client, email)
    if user.banned:
        return _login_view(
            request, error="This account has been suspended. Contact an administrator.", next=next,
            status_code=status.HTTP_403_FORBIDDEN,
        )
    # An install can require administrators to sign in with GitHub (its two-factor sign-in),
    # so a leaked password alone can't reach every user's data.
    if (user.is_superuser and _admin_github_only() and settings.github_oauth_enabled):
        return _login_view(
            request, error="Administrators sign in with GitHub on this site.", next=next,
            status_code=status.HTTP_403_FORBIDDEN,
        )
    # Record the sign-in (shown in the admin per-user view) before establishing the session.
    user.last_login = models.dt.datetime.now(models.dt.timezone.utc)
    user.last_ip = ip
    db.commit()
    # Drop any pre-login session state before establishing the authenticated session.
    # GitHub sign-in was just refused because this email already has a password account: now
    # that its owner has signed in with that password, offer to link the two (the bar).
    pending = request.session.get(_GITHUB_LINK_PENDING_EMAIL)
    request.session.clear()
    auth.login_session(request, user)
    if (pending and pending == user.email.strip().lower()
            and settings.github_oauth_enabled and not user.oauth_sub):
        request.session[_GITHUB_LINK_OFFER] = True
    return RedirectResponse(_safe_next(next, "/"), status_code=302)


@app.post("/auth/github/link/dismiss")
def github_link_dismiss(request: Request, next: str = Form("/"), op=Depends(auth.current_user)):
    """"Not now" on the offer to link GitHub: hide the bar until the next sign-in."""
    if not _same_origin(request):
        raise HTTPException(status.HTTP_403_FORBIDDEN, "cross-origin request blocked")
    request.session.pop(_GITHUB_LINK_OFFER, None)
    return RedirectResponse(_safe_next(next, "/"), status_code=303)


@app.post("/logout")
def logout(request: Request):
    # POST (not GET) so a cross-site <img>/link cannot force a sign-out; SameSite=Lax then
    # withholds the session cookie from a cross-site form POST too.
    auth.logout_session(request)
    return RedirectResponse("/login", status_code=302)


# --------------------------------------------------------------------------- #
# "Sign in with GitHub" - OAuth redirect flow, ADDITIVE to email/password.
#
# Not a password backend: this bypasses auth.authenticate entirely. /auth/github/login bounces
# the browser to GitHub with a CSRF `state` (Authlib stores + validates it in the session);
# GitHub redirects back to /auth/github/callback with a code we exchange for a token, then we
# fetch the profile + verified email, find-or-create a local User, and call auth.login_session
# directly. Everything downstream only ever sees a local User, so the session/role/ownership
# machinery is unchanged.
#
# CSRF note: the callback is a GET (top-level browser navigation from GitHub), which SameSite=Lax
# permits the session cookie on, so Authlib's state check works. It is NOT one of the
# state-changing POSTs guarded by _same_origin, so that check doesn't apply - nothing to relax.
# --------------------------------------------------------------------------- #
def _github_redirect_uri(request: Request) -> str:
    """Absolute callback URL GitHub redirects back to. Derived from the request by default
    (request.url_for), so no base-URL config is needed; PLASVALIDATE_BASE_URL overrides the
    scheme+host for a deployment behind a proxy that rewrites them. This exact URL must be
    registered as the GitHub OAuth App's 'Authorization callback URL'."""
    if settings.base_url:
        return f"{settings.base_url}/auth/github/callback"
    return str(request.url_for("github_callback"))


@app.get("/auth/github/login")
async def github_login(request: Request, next: str = ""):
    client = _github_client()
    if client is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "GitHub sign-in is not enabled")
    # Remember where to land after login (same-site only). Authlib stores its CSRF `state` in
    # the session alongside this and validates it on the callback.
    request.session["oauth_next"] = _safe_next(next, "/")
    request.session.pop("oauth_link_uid", None)   # a sign-in, not a leftover link request
    return await client.authorize_redirect(request, _github_redirect_uri(request))


def _github_primary_verified_email(emails) -> str | None:
    """The GitHub account's primary VERIFIED email (lower-cased), or None.

    ``/user/emails`` lists every address with ``primary``/``verified`` flags. Only VERIFIED
    addresses are eligible - an unverified address must never drive account matching or
    creation - and the primary one is preferred, else the first verified one."""
    if not isinstance(emails, list):
        return None
    verified = [e for e in emails
                if isinstance(e, dict) and e.get("verified") and e.get("email")]
    for e in verified:
        if e.get("primary"):
            return str(e["email"]).strip().lower()
    return str(verified[0]["email"]).strip().lower() if verified else None


def _find_or_create_github_user(db: Session, gh_sub, email: str | None):
    """Resolve the local ``User`` for a GitHub identity. Returns ``(user, None)`` on success or
    ``(None, reason)`` when it can't (``reason`` maps to an ``oauth_error`` code).

    1. Match on the STABLE ``(provider='github', oauth_sub)`` identity first - a returning
       GitHub user resolves here regardless of any email/handle change.
    2. Else, if a local account already has that email, REFUSE (``exists``). /register does
       not verify email, so the account may belong to whoever registered the address, not to
       the person who controls it on GitHub; linking by email handed the GitHub owner an
       account a stranger still held the password to. The owner links GitHub themselves,
       signed in, via /auth/github/link.
    3. Else create a new OAuth-only account (email = the verified primary email;
       ``password_hash`` = the unverifiable sentinel, so it can never password-login).
    A verified email is REQUIRED for 2 and 3; without one we refuse rather than guess."""
    from sqlalchemy.exc import IntegrityError

    gh_sub = str(gh_sub)
    user = db.scalar(select(models.User).where(
        models.User.oauth_provider == "github", models.User.oauth_sub == gh_sub))
    if user is not None:
        return user, None
    if not email or is_internal_email(email):
        return None, "email"
    existing = db.scalar(select(models.User).where(models.User.email == email))
    if existing is not None:
        return None, "exists"
    user = models.User(email=email, password_hash=models.OAUTH_NO_PASSWORD_SENTINEL,
                       oauth_provider="github", oauth_sub=gh_sub, is_superuser=False)
    db.add(user)
    try:
        db.commit()
    except IntegrityError:
        # Lost a race: a sibling worker created this same GitHub identity (reuse its row), or
        # an account with this email appeared meanwhile, which is refused like any other.
        db.rollback()
        user = db.scalar(select(models.User).where(
            models.User.oauth_provider == "github", models.User.oauth_sub == gh_sub))
        if user is None:
            return None, "exists"
    else:
        usage.record(db, usage.ACCOUNT_CREATED, signed_in=True)
    return user, None


def _link_github(db: Session, user: models.User, gh_sub) -> str:
    """Attach GitHub identity *gh_sub* to *user*; returns the ?github= outcome code."""
    gh_sub = str(gh_sub)
    holder = db.scalar(select(models.User).where(
        models.User.oauth_provider == "github", models.User.oauth_sub == gh_sub))
    if holder is not None and holder.id != user.id:
        return "taken"
    user.oauth_provider = "github"
    user.oauth_sub = gh_sub
    db.commit()
    return "linked"


@app.get("/auth/github/link")
async def github_link(request: Request, op=Depends(auth.current_user)):
    """Link GitHub sign-in to the signed-in account. The only way GitHub is ever attached to
    an existing account: the owner signs in (with their password) and asks for it."""
    client = _github_client()
    if client is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "GitHub sign-in is not enabled")
    request.session["oauth_link_uid"] = op.id
    return await client.authorize_redirect(request, _github_redirect_uri(request))


@app.get("/auth/github/callback", name="github_callback")
async def github_callback(request: Request, db: Session = Depends(get_session)):
    client = _github_client()
    if client is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "GitHub sign-in is not enabled")
    try:
        token = await client.authorize_access_token(request)     # validates the CSRF state
    except OAuthError:
        return RedirectResponse("/login?oauth_error=failed", status_code=302)
    # Profile gives the stable numeric id; the verified primary email comes from /user/emails
    # (GitHub may withhold the email on /user, and only a verified address is trustworthy).
    try:
        profile = (await client.get("user", token=token)).json()
        emails = (await client.get("user/emails", token=token)).json()
    except Exception:
        return RedirectResponse("/login?oauth_error=failed", status_code=302)
    gh_sub = profile.get("id") if isinstance(profile, dict) else None
    link_uid = request.session.pop("oauth_link_uid", None)
    if link_uid is not None:
        # The signed-in owner asked to link GitHub (/auth/github/link): attach this identity
        # to THEIR account, whatever email GitHub reports; they proved both sides themselves.
        request.session.pop("oauth_next", None)
        me = db.get(models.User, request.session.get("user_id") or -1)
        if gh_sub is None or me is None or me.id != link_uid or me.banned:
            return RedirectResponse("/dashboard?github=failed", status_code=302)
        return RedirectResponse(f"/dashboard?github={_link_github(db, me, gh_sub)}",
                                status_code=302)
    if gh_sub is None:
        return RedirectResponse("/login?oauth_error=failed", status_code=302)
    email = _github_primary_verified_email(emails)
    user, reason = _find_or_create_github_user(db, gh_sub, email)
    if reason == "exists" and email:
        request.session[_GITHUB_LINK_PENDING_EMAIL] = email.strip().lower()
    if user is None:
        return RedirectResponse(f"/login?oauth_error={reason or 'failed'}", status_code=302)
    if user.banned:
        # A suspended account can't be re-entered via GitHub either.
        return RedirectResponse("/login?oauth_error=banned", status_code=302)
    # Record the sign-in like the password path does (shown in the admin per-user view).
    user.last_login = models.dt.datetime.now(models.dt.timezone.utc)
    user.last_ip = _client_ip(request)
    db.commit()
    nxt = _safe_next(request.session.get("oauth_next"), "/")
    request.session.clear()             # drop the OAuth state + any pre-login session
    auth.login_session(request, user)
    return RedirectResponse(nxt, status_code=302)


@app.get("/guide", response_class=HTMLResponse)
def guide_page(request: Request, user=Depends(auth.optional_user)):
    return templates.TemplateResponse(request, "guide.html", {"user": user})


@app.get("/contact", response_class=HTMLResponse)
def contact_page(request: Request, user=Depends(auth.optional_user)):
    return templates.TemplateResponse(request, "contact.html", {"user": user})


@app.get("/privacy", response_class=HTMLResponse)
def privacy_page(request: Request, user=Depends(auth.optional_user)):
    return templates.TemplateResponse(request, "privacy.html", {"user": user})


# The demo is deliberately a *pre-generated* report rather than a live run: with a
# single pipeline worker, letting anonymous callers queue an assembly would let one
# visitor occupy the worker for the length of a run and starve signed-in users. This
# way there is no queue, no DB write and no upload path to abuse, so the routes need
# no rate limiting. It also satisfies the requirement that the service be evaluable
# without registration.
_DEMO_REPORT = _HERE / "example_data" / "demo_report.html"


@app.get("/demo", response_class=HTMLResponse)
def demo_page(request: Request, busy: int = 0, user=Depends(auth.optional_user)):
    # Rendered conditionally so a missing bundle degrades to an honest message rather
    # than advertising a link that 404s.
    return templates.TemplateResponse(
        request, "demo.html",
        {"user": user, "report_available": _DEMO_REPORT.is_file(),
         "sample_available": _SAMPLE_READS.is_file(),
         "anon_busy": _ANON_BUSY_MESSAGE if busy else None,
         "anon_paused": _anon_paused_message() if _anon_uploads_paused() else None,
         # the page checks a chosen folder against these before sending it
         "anon_limits": {"bytes": MAX_ANON_RUN_BYTES, "barcodes": MAX_ANON_BARCODES,
                         "files": MAX_ANON_UPLOAD_FILES}},
    )


def _static_file_response(request: Request, path: Path, media_type: str,
                          filename: str | None = None) -> Response:
    """Serve a bundled file with a validator, answering If-None-Match with 304.

    Starlette's FileResponse sets an ETag but never answers a conditional request, so a
    repeat visitor re-downloaded the whole thing. The example report is ~210 KB and is the
    most-hit route on the public site after /demo itself.
    """
    st = path.stat()
    etag = f'"{int(st.st_mtime)}-{st.st_size}"'
    if request.headers.get("if-none-match") == etag:
        return Response(status_code=304, headers={"ETag": etag, "Cache-Control": "public, max-age=300"})
    headers = {"ETag": etag, "Cache-Control": "public, max-age=300"}
    return FileResponse(path, media_type=media_type, filename=filename, headers=headers)


@app.get("/demo/report", response_class=HTMLResponse)
def demo_report(request: Request, download: int = 0):
    """Serve the bundled example report. Public: no account, no compute, no state."""
    if not _DEMO_REPORT.is_file():
        # Only reachable if the package was built without its data files.
        raise HTTPException(status.HTTP_404_NOT_FOUND, "example report not bundled")
    if download:
        return _static_file_response(request, _DEMO_REPORT, "text/html",
                                     filename="plasvalidate_example_report.html")
    # its reference summary links to the example's validation report; a conditional
    # request still gets a 304 (the file's validator stands for the page)
    import hashlib
    raw = _DEMO_REPORT.read_bytes()
    etag = '"%s"' % hashlib.sha256(raw + b"/demo/validation").hexdigest()[:32]
    headers = {"ETag": etag, "Cache-Control": "public, max-age=300"}
    if request.headers.get("if-none-match") == etag:
        return Response(status_code=304, headers=headers)
    html = reporting.with_validation(raw.decode("utf-8"),
                                     {"state": "done", "url": "/demo/validation"})
    return HTMLResponse(html, headers=headers)


# The report's deliverables block links here. Fixed whitelist: the path segment selects a
# dict entry and never reaches the filesystem, so there is no traversal surface. The
# equivalent portal routes are owner-gated, hence the separate public copies.
_DEMO_FILES = {
    "fasta": ("barcode01.final.fasta", "text/plain"),
    "fastq": ("barcode01.final.fastq", "text/plain"),
    "gbk": ("barcode01.annotations.gbk", "chemical/seq-na-genbank"),
    "map": ("barcode01.plasmid_map.html", "text/html"),
    "csv": ("barcode01.annotations.csv", "text/csv"),
    # the design it was checked against and the difference from it (scripts/build_demo_report)
    "design": ("barcode01.design.fasta", "text/plain"),
    "differences": ("barcode01.differences.tsv", "text/tab-separated-values"),
    "consequences": ("barcode01.consequences.tsv", "text/tab-separated-values"),
    # the files read from the other strand
    "fasta_rc": ("barcode01.final.revcomp.fasta", "text/plain"),
    "gbk_rc": ("barcode01.annotations.revcomp.gbk", "chemical/seq-na-genbank"),
    "csv_rc": ("barcode01.annotations.revcomp.csv", "text/csv"),
}
_DEMO_VALIDATION = _HERE / "example_data" / "demo" / "demo_validation.html"


@app.get("/demo/validation", response_class=HTMLResponse)
def demo_validation(request: Request):
    """The example's validation report against its design: what the planted difference does.
    Public, pre-generated (scripts/build_demo_report.py)."""
    if not _DEMO_VALIDATION.is_file():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "example validation not bundled")
    return _static_file_response(request, _DEMO_VALIDATION, "text/html")


@app.get("/demo/download/{kind}")
def demo_download(kind: str, request: Request):
    entry = _DEMO_FILES.get(kind)
    if entry is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "unknown example file")
    name, media_type = entry
    path = _HERE / "example_data" / "demo" / name
    if not path.is_file():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "example file not bundled")
    # Every file downloads, the interactive map included, as a user's own map does: the map
    # carries BokehJS inside it, and rendered here that script would run on the portal's
    # origin, with the signed-in visitor's cookies.
    return _static_file_response(request, path, media_type, filename=name)


# One-click, no-account SAMPLE RUN: assemble a bundled real barcode through the actual
# pipeline (unlike /demo/report, which is pre-generated) so a visitor can watch a live run
# and read the resulting report, without an account. It is flood-guarded to one active run
# per client IP and runs at LOWEST priority, so it can never delay a signed-in user's work.
_SAMPLE_READS = _HERE / "example_data" / "sample" / "barcode01.sample.fastq.gz"
# The example plasmid's published design, to try "Validate against a design" on the sample run.
_SAMPLE_DESIGN = _HERE / "example_data" / "sample" / "barcode01.design.fasta"
_SAMPLE_USER_EMAIL = ANON_OWNER_EMAIL


def _sample_user(db: Session) -> models.User:
    """The internal owner for anonymous sample runs. Not a login-able account (its password
    hash is the OAuth 'no local password' sentinel) and never surfaced in any dashboard; it
    just gives sample runs a normal per-owner storage bucket, and their reports are served
    through the existing public ``/r/<public_id>`` route like any shared report."""
    from sqlalchemy.exc import IntegrityError
    u = db.scalar(select(models.User).where(models.User.email == _SAMPLE_USER_EMAIL))
    if u is None:
        u = models.User(email=_SAMPLE_USER_EMAIL,
                        password_hash=models.OAUTH_NO_PASSWORD_SENTINEL,
                        is_superuser=False)
        db.add(u)
        try:
            db.commit()
        except IntegrityError:
            # Two first-ever no-login requests raced to create it; use the winner's row.
            db.rollback()
            u = db.scalar(select(models.User).where(models.User.email == _SAMPLE_USER_EMAIL))
    if u.password_hash != models.OAUTH_NO_PASSWORD_SENTINEL or u.oauth_sub:
        # Someone holds a password (or a GitHub sign-in) for the owner of every visitor's
        # run: never hand them another one.
        log.error("the no-login owner %s has a real sign-in; no-login runs are refused "
                  "until an operator removes that account", _SAMPLE_USER_EMAIL)
        raise HTTPException(status.HTTP_503_SERVICE_UNAVAILABLE,
                            "No-login runs are unavailable right now.")
    return u


@app.get("/demo/reads")
def demo_reads():
    """Download the raw sample reads the one-click demo run assembles, so a reviewer can
    inspect the actual input. Public: no account, no state."""
    if not _SAMPLE_READS.is_file():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "sample reads are not bundled")
    return FileResponse(_SAMPLE_READS, media_type="application/gzip",
                        filename=_SAMPLE_READS.name)


@app.get("/demo/design")
def demo_design():
    """Download the example plasmid's design, to compare the sample run's result against."""
    if not _SAMPLE_DESIGN.is_file():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "the example design is not bundled")
    return FileResponse(_SAMPLE_DESIGN, media_type="text/plain",
                        filename="example_design.fasta")


def _anon_run_active(db: Session, stored: str) -> bool:
    """Is the anonymous run behind a stored guard value still queued/running? The value is
    the /r/ path of what was started: ``run/<share_id>`` (an upload) or a sample token (the
    one-click sample run). Unknown or finished means the slot can be reused."""
    if stored.startswith("run/"):
        run = db.scalar(select(models.Run).where(models.Run.share_id == stored[4:]))
        samples = run.samples if run else []
    else:
        samples = db.scalars(select(models.Sample).where(models.Sample.public_id == stored)).all()
    live = (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING)
    return any(s.job is None or s.job.status in live for s in samples)


_ANON_BUSY_MESSAGE = (
    "A no-login run from this network is still in progress, and only one can run at a time "
    "without an account. If it is yours, its page is the link you were given when you "
    "started it. Create a free account to run more than one at a time.")


def _anon_busy_response() -> JSONResponse:
    """409 for a second no-login upload while this client's previous run is still going. It
    never names that run: the client key is an IP (or an IPv6 /64), which everyone behind one
    NAT shares, so the run's link would hand a colleague's results to whoever uploads next.
    Whoever started the run was given its page when they did."""
    return JSONResponse(status_code=status.HTTP_409_CONFLICT,
                        content={"detail": _ANON_BUSY_MESSAGE})


def _anon_client_key(ip: str) -> str:
    """Who a per-client limit applies to: the IPv4 address, or an IPv6 address's /64. An IPv6
    client typically holds a whole /64 and rotates through it (privacy addresses), so a
    per-address limit would not bind it at all. Used by the no-login limits, the failed sign-in
    throttle and the sign-up throttle."""
    import ipaddress
    try:
        addr = ipaddress.ip_address(ip)
    except ValueError:
        return ip
    if addr.version == 6:
        if addr.ipv4_mapped is not None:
            return str(addr.ipv4_mapped)
        return str(ipaddress.ip_network(f"{addr}/64", strict=False))
    return str(addr)


# A no-login upload session records which client opened it (".ip"), and is marked
# ".finalised" once it has become a run; the session dir is then that run's raw input dir, so
# the marker lives exactly as long as the run's inputs, which outlast the run itself.
_ANON_KEY_FILE = ".ip"
_FINALISED_FILE = ".finalised"
_MAX_ANON_OPEN_SESSIONS = 3             # unfinalised no-login uploads per client at once
_STALE_EMPTY_SESSION_SECONDS = 600       # an empty session this old is an abandoned tab


def _mark_finalised(session_dir: Path) -> None:
    """Mark a session as a queued run. The run is already queued and holds the client's slot,
    so a marker that can't be written (a full disk) is logged, not raised: raising after the
    queueing sent the client an error for a run that was going ahead."""
    try:
        (session_dir / _FINALISED_FILE).touch()
    except OSError as exc:
        log.warning("could not mark %s as finalised: %s", session_dir, exc)


def _session_client_key(session_dir: Path) -> str | None:
    try:
        return (session_dir / _ANON_KEY_FILE).read_text(encoding="utf-8").strip() or None
    except OSError:
        return None


def _session_bytes(session_dir: Path) -> int:
    """Bytes stored or reserved in an upload session (its .uploaded_bytes counter), read under
    the counter's lock so a concurrent reserve/release can't be caught half-written."""
    import fcntl
    try:
        with open(session_dir / ".uploaded_bytes", "a+", encoding="utf-8") as fh:
            fcntl.flock(fh.fileno(), fcntl.LOCK_SH)
            fh.seek(0)
            raw = fh.read().strip()
        return int(raw) if raw else 0
    except (OSError, ValueError):
        return _dir_size(session_dir / "fastq_pass")


def _open_anon_sessions(uid: int, key: str) -> list[Path]:
    """This client's no-login upload sessions that have not yet become runs."""
    root = settings.user_uploads_dir(uid)
    if not root.is_dir():
        return []
    return [d for d in root.glob("session-*")
            if d.is_dir() and not (d / _FINALISED_FILE).exists() and _session_client_key(d) == key]


@contextlib.contextmanager
def _anon_client_lock(uid: int, key: str):
    """Serialise one client's no-login byte reservations, so parallel sessions can't each
    claim the whole per-client budget."""
    import fcntl
    import hashlib
    import hmac
    root = settings.user_uploads_dir(uid)
    root.mkdir(parents=True, exist_ok=True)
    # Keyed with the server's secret: a plain hash of an IPv4 address is reversed in minutes.
    digest = hmac.new(settings.secret_key.encode("utf-8"), key.encode("utf-8"),
                      hashlib.sha256).hexdigest()[:16]
    with open(root / f".client-{digest}.lock", "a+", encoding="utf-8") as fh:
        fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
        os.utime(fh.fileno())               # its time is its last use, for the sweep
        yield


def _live_anon_run_of(db: Session, key: str) -> str | None:
    """The /r/ path of a queued or running no-login run this client started, from the durable
    record (the .ip marker in the run's inputs), or None. The Redis guard is only a fast path:
    its key expires after the job timeout and is lost with Redis, while a no-login run on the
    lowest-priority lane can wait far longer than that."""
    su = db.scalar(select(models.User).where(models.User.email == _SAMPLE_USER_EMAIL))
    if su is None:
        return None
    live = (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING)
    runs = db.scalars(
        select(models.Run)
        .join(models.Sample, models.Sample.run_id == models.Run.id)
        .join(models.Job, models.Job.sample_id == models.Sample.id)
        .where(models.Run.owner_id == su.id, models.Job.status.in_(live))
        .distinct()).all()
    for run in runs:
        if not run.raw_path:
            continue
        raw = Path(run.raw_path)             # <session>/fastq_pass; the markers are beside it
        for d in (raw.parent, raw):
            # .finalised is written only once the run was submitted, so a run whose submit
            # failed (left registered, never queued) doesn't hold the client's slot.
            if _session_client_key(d) == key and (d / _FINALISED_FILE).exists():
                return f"run/{run.share_id}"
    return None


def _claim_anon_slot(db: Session, key: str) -> tuple[bool, str | None]:
    """One anonymous run in flight per client. Returns ``(acquired, existing_path)``; a slot
    held by a run that has since finished is released and re-claimed, and a slot Redis has
    forgotten while the client's run is still going is not handed out again."""
    acquired, existing = jobs.sample_run_guard(key)
    if not acquired and existing and not _anon_run_active(db, existing):
        jobs.release_sample_run(key)
        acquired, existing = jobs.sample_run_guard(key)
    if acquired:
        live = _live_anon_run_of(db, key)
        if live:
            jobs.store_sample_run(key, live)
            return False, live
    return acquired, existing


def _anon_run_in_progress(db: Session, key: str) -> str | None:
    """This client's no-login run still going, by the Redis fast path or the durable record."""
    held = jobs.peek_sample_run(key)
    if held and _anon_run_active(db, held):
        return held
    return _live_anon_run_of(db, key)


@app.post("/demo/run")
def demo_run(request: Request, db: Session = Depends(get_session)):
    """Queue a live pipeline run on the bundled sample reads at LOWEST priority and hand back
    the public report link. No account. One active no-login run per client, and each click
    that gets one is a new run of its own, kept as long as any no-login run."""
    import shutil
    if not _SAMPLE_READS.is_file():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "sample reads are not bundled")
    if not jobs.queue_available():
        raise HTTPException(status.HTTP_503_SERVICE_UNAVAILABLE,
                            "the job queue is temporarily unavailable; please try again shortly")
    key = _anon_client_key(_client_ip(request))
    acquired, _held = _claim_anon_slot(db, key)
    if not acquired:
        # A no-login run is already in flight for this client. Its page belongs to whoever
        # started it, who was given the link: the client key is shared behind a NAT, and a
        # sample run can carry its visitor's design comparisons, so say why instead.
        return RedirectResponse("/demo?busy=1", status_code=303)

    # Everything from here until the run is queued gives the slot back if it fails (a full
    # disk while copying, say), or the placeholder would lock the client out for the job timeout (4 h).
    try:
        su = _sample_user(db)
        settings.ensure_user_dirs(su.id)
        base = settings.user_uploads_dir(su.id) / f"sample-{uuid.uuid4().hex}"
        bc_dir = base / "fastq_pass" / "barcode01"
        bc_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(_SAMPLE_READS, bc_dir / _SAMPLE_READS.name)
        (base / _ANON_KEY_FILE).write_text(key, encoding="utf-8")
        run, _n = services.register_run(db, name="Sample plasmid run", raw_path=str(base),
                                        sample_sheet=None, owner=su)
        services.submit_run(db, run.id, low_priority=True)
    except (FileNotFoundError, ValueError) as exc:
        jobs.release_sample_run(key)
        if rs is not None:
            references_mod.delete_set(db, rs.id)
        raise HTTPException(status.HTTP_400_BAD_REQUEST, str(exc))
    except BaseException:
        jobs.release_sample_run(key)
        if rs is not None:
            references_mod.delete_set(db, rs.id)
        raise
    sample = run.samples[0]
    jobs.store_sample_run(key, sample.public_id)
    _mark_finalised(base)
    log.info("anonymous sample run %s queued (low priority) for client=%s", run.id, key)
    return RedirectResponse(f"/r/{sample.public_id}", status_code=303)


# --- No-login upload: assemble your OWN reads without an account -------------------------
# Mirrors the authenticated /runs/upload flow but is owned by the anonymous sample user,
# capped tighter (MAX_ANON_RUN_BYTES across all of a client's open sessions, and
# MAX_ANON_BARCODES), and submitted straight to the low-priority lane. One in-flight run per
# client is enforced at finalize, from the durable record as well as the Redis fast path.
def _refuse_during_redeploy() -> None:
    """A redeploy is waiting for the uploads in progress before it restarts the portal: a new
    one would be cut off part-way. (Uploads already started carry on.)"""
    if jobs.uploads_paused():
        raise HTTPException(status.HTTP_503_SERVICE_UNAVAILABLE,
                            "PlasValidate is being updated. Please start your upload again in "
                            "a few minutes.")


@app.post("/demo/upload")
def demo_upload_start(request: Request, db: Session = Depends(get_session)):
    """Start a no-login upload session; returns the token the client streams FASTQs into."""
    _refuse_during_redeploy()
    if not jobs.queue_available():
        raise HTTPException(status.HTTP_503_SERVICE_UNAVAILABLE,
                            "the job queue is temporarily unavailable; please try again shortly")
    if _anon_uploads_paused():
        raise HTTPException(status.HTTP_507_INSUFFICIENT_STORAGE, _anon_paused_message())
    key = _anon_client_key(_client_ip(request))
    # Refuse up front (before any bytes move) if this client's previous run is still going;
    # the slot itself is only claimed at finalize.
    held = _anon_run_in_progress(db, key)
    if held:
        return _anon_busy_response()
    su = _sample_user(db)
    settings.ensure_user_dirs(su.id)
    with _anon_client_lock(su.id, key):
        open_sessions = _open_anon_sessions(su.id, key)
        now = dt.datetime.now().timestamp()
        for s in list(open_sessions):
            # An empty session left by an abandoned tab shouldn't lock its owner out.
            try:
                stale = now - s.stat().st_mtime > _STALE_EMPTY_SESSION_SECONDS
            except OSError:
                continue
            if stale and _session_bytes(s) == 0:
                import shutil
                shutil.rmtree(s, ignore_errors=True)
                open_sessions.remove(s)
        if len(open_sessions) >= _MAX_ANON_OPEN_SESSIONS:
            return JSONResponse(status_code=status.HTTP_429_TOO_MANY_REQUESTS, content={
                "detail": f"You already have {len(open_sessions)} no-login uploads in progress. "
                          "Finish one of them, or wait for abandoned ones to expire (6 hours), "
                          "then start again. Create a free account to upload more at once."})
        token = uuid.uuid4().hex
        base = settings.user_uploads_dir(su.id) / f"session-{token}"
        (base / "fastq_pass").mkdir(parents=True, exist_ok=True)
        (base / _ANON_KEY_FILE).write_text(key, encoding="utf-8")
    return JSONResponse({"token": token})


@app.post("/demo/upload/{token}/file")
async def demo_upload_file(token: str, request: Request, db: Session = Depends(get_session)):
    """Receive one FASTQ of a no-login upload. Its bytes are reserved against the no-login cap
    across ALL of this client's open sessions (not per session, which let one client multiply
    the cap by opening more) and the no-login disk ceiling. Same streaming, FASTQ validation and
    barcode routing as the signed-in path; the body is read only once the bytes fit."""
    su = _sample_user(db)
    base = _upload_session_dir(su.id, token)
    if not (base / "fastq_pass").is_dir() or (base / _FINALISED_FILE).exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    if _anon_uploads_paused():
        raise HTTPException(status.HTTP_507_INSUFFICIENT_STORAGE, _anon_paused_message())
    key = _session_client_key(base) or _anon_client_key(_client_ip(request))
    with _anon_client_lock(su.id, key):
        others = sum(_session_bytes(s) for s in _open_anon_sessions(su.id, key) if s != base)
        granted = _reserve_for_request(request, base, max(0, MAX_ANON_RUN_BYTES - others),
                                       disk_pct=_ANON_MAX_DISK_PCT)
    if granted < 0:
        raise HTTPException(
            status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
            f"upload paused - the server is at its {_ANON_MAX_DISK_PCT}% no-login storage "
            f"limit, or your no-login uploads reached their "
            f"{MAX_ANON_RUN_BYTES // 1024**3} GB cap.")
    return await _receive_fastq(request, base, granted, MAX_ANON_UPLOAD_FILES)


@app.get("/demo/upload/{token}/status")
def demo_upload_status(token: str, db: Session = Depends(get_session)):
    """The files an unfinished no-login upload holds, so a paused upload sends only the rest.
    The token is the capability, as for the file route."""
    su = _sample_user(db)
    base = _upload_session_dir(su.id, token)
    if not (base / "fastq_pass").is_dir() or (base / _FINALISED_FILE).exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    return _upload_status(base)


@app.post("/demo/upload/{token}/cancel")
def demo_upload_cancel(token: str, db: Session = Depends(get_session)):
    """Drop an unfinished no-login upload, which the page does when a file is refused or the
    user discards a paused upload: the session and its bytes used to count against the
    client's allowance for 6 hours, so the retry was refused. The token is the capability, as for the file route; a session that became a
    run is never touched."""
    import shutil
    su = _sample_user(db)
    base = _upload_session_dir(su.id, token)
    if not (base / "fastq_pass").is_dir() or (base / _FINALISED_FILE).exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    with _anon_client_lock(su.id, _session_client_key(base) or ""):
        shutil.rmtree(base, ignore_errors=True)
    usage.record(db, usage.UPLOAD_CANCELLED, signed_in=False)
    return JSONResponse({"ok": True})


@app.post("/demo/upload/{token}/sheet")
async def demo_upload_sheet(token: str, request: Request, db: Session = Depends(get_session)):
    """Optional: a sample sheet for a no-login upload (barcode, alias, approx_size and
    reference columns; client and config are for accounts), read as it lands."""
    su = _sample_user(db)
    base = _upload_session_dir(su.id, token)
    if not (base / "fastq_pass").is_dir() or (base / _FINALISED_FILE).exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    if _anon_uploads_paused():
        raise HTTPException(status.HTTP_507_INSUFFICIENT_STORAGE, _anon_paused_message())
    return await _receive_sheet(request, base)


@app.post("/demo/upload/{token}/references")
async def demo_upload_references(token: str, request: Request,
                                 db: Session = Depends(get_session)):
    """Optional: one design file for a no-login run's samples to be checked against (each
    against the closest design)."""
    su = _sample_user(db)
    base = _upload_session_dir(su.id, token)
    if not (base / "fastq_pass").is_dir() or (base / _FINALISED_FILE).exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    if _anon_uploads_paused():
        raise HTTPException(status.HTTP_507_INSUFFICIENT_STORAGE, _anon_paused_message())
    return await _receive_design(request, base, _MAX_ANON_DESIGN_BYTES)


@app.post("/demo/upload/{token}/finalize")
def demo_upload_finalize(request: Request, token: str, auto_validate: str = Form("1"),
                         email: str = Form(""), db: Session = Depends(get_session)):
    """Register the uploaded FASTQs as an anonymous, low-priority run and return the login-free
    report link. One in-flight run per client; a hard barcode ceiling bounds anonymous compute."""
    if not jobs.queue_available():
        raise HTTPException(status.HTTP_503_SERVICE_UNAVAILABLE,
                            "the job queue is temporarily unavailable; please try again shortly")
    notify = (email or "").strip()[:200] or None
    if notify and not mail.enabled():
        notify = None
    elif notify and not _EMAIL_RE.match(notify):
        raise HTTPException(status.HTTP_400_BAD_REQUEST,
                            "that email address doesn't look right; leave it blank or fix it")
    su = _sample_user(db)
    base = _upload_session_dir(su.id, token)
    if not (base / "fastq_pass").is_dir() or (base / _FINALISED_FILE).exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    services.remove_parts(base)        # left by a file cut off when its worker stopped
    # reads basecalling couldn't assign aren't a sample: not counted against the limit
    bc_dirs = [d for d in _present_fastq_dirs(base) if d.name.lower() != "unclassified"]
    refusal = None
    if not bc_dirs:
        refusal = "no FASTQ reads were uploaded"
    elif len(bc_dirs) > MAX_ANON_BARCODES:
        refusal = (f"no-login runs are limited to {MAX_ANON_BARCODES} barcodes; this upload has "
                   f"{len(bc_dirs)}. Create a free account to validate larger sets.")
    else:
        refusal = _flat_sample_problem(base) or _bam_problem(base)
    if refusal:
        # This session can never become a run, and its bytes counted against the client's
        # allowance for 6 hours: the re-upload the message asks for was refused as too big.
        import shutil
        shutil.rmtree(base, ignore_errors=True)
        raise HTTPException(status.HTTP_400_BAD_REQUEST, refusal)
    key = _session_client_key(base) or _anon_client_key(_client_ip(request))
    acquired, existing = _claim_anon_slot(db, key)
    if not acquired:
        # One anonymous run in flight per client. Say so rather than silently sending them to
        # the old run, which would look as though this upload had been accepted. The upload
        # is kept: the page offers to try again once the other run finishes.
        busy = _anon_busy_response()
        return JSONResponse(status_code=busy.status_code,
                            content={"detail": _ANON_BUSY_MESSAGE, "keep": True})
    rs = None
    try:
        if not (base / _ANON_KEY_FILE).exists():
            (base / _ANON_KEY_FILE).write_text(key, encoding="utf-8")
        rs = _session_reference_set(db, base, su.id, f"designs-{uuid.uuid4().hex}")
        sheet = base / "sample_sheet.csv"
        run, _n = services.register_run(db, name="No-login upload", raw_path=str(base),
                                        sample_sheet=str(sheet) if sheet.exists() else None,
                                        owner=su, ref_set=rs, sheet_labels=False)
        run.auto_validate = bool(auto_validate.strip()) and auto_validate.strip() != "0"
        run.notify_email = notify            # optional; deleted with the run (mail.py)
        db.commit()
        services.submit_run(db, run.id, low_priority=True)
    except (FileNotFoundError, ValueError) as exc:
        jobs.release_sample_run(key)
        raise HTTPException(status.HTTP_400_BAD_REQUEST, str(exc))
    except BaseException:
        jobs.release_sample_run(key)
        raise
    # Every upload lands on its run page (all barcodes, live), even a single barcode. The
    # guard stores the path under /r/ so a repeat attempt is sent back to the same page.
    jobs.store_sample_run(key, f"run/{run.share_id}")
    _mark_finalised(base)
    log.info("anonymous upload run %s queued (low priority, %d barcode(s)) for client=%s",
             run.id, len(bc_dirs), key)
    return JSONResponse({"ok": True, "report_url": f"/r/run/{run.share_id}"})


_EMAIL_RE = re.compile(r"^[^@\s]+@[^@\s]+\.[^@\s]+$")


def _register_view(request: Request, error: str | None = None, email: str = "",
                   status_code: int = 200):
    return templates.TemplateResponse(
        request, "register.html",
        {"error": error, "email": email, "github_oauth_enabled": settings.github_oauth_enabled},
        status_code=status_code)


_REGISTER_THROTTLED = ("Too many accounts have been created from this network recently. "
                       "Try again later.")


@app.get("/register", response_class=HTMLResponse)
def register_form(request: Request, user=Depends(auth.optional_user)):
    if user is not None:
        return RedirectResponse("/dashboard", status_code=302)
    return _register_view(request)


@app.post("/register", response_class=HTMLResponse)
def register(request: Request, email: str = Form(""), password: str = Form(""),
             confirm: str = Form(""), db: Session = Depends(get_session)):
    """Self-service account creation (local backend). Creates a normal, non-superuser
    account and signs the person straight in."""
    from sqlalchemy.exc import IntegrityError

    if not _same_origin(request):
        raise HTTPException(status.HTTP_403_FORBIDDEN, "cross-origin registration blocked")
    if settings.auth_backend != "local":
        return _register_view(request,
            "Self-registration isn't available on this deployment.", status_code=400)
    email = (email or "").strip().lower()
    if not _EMAIL_RE.match(email) or is_internal_email(email):
        return _register_view(request, "Enter a valid email address.", email, 400)
    if len(password) < 8:
        return _register_view(request, "Password must be at least 8 characters.", email, 400)
    if password != confirm:
        return _register_view(request, "The two passwords don't match.", email, 400)
    # Sign-up throttle: a few accounts per client (IPv4 address, IPv6 /64) per window. The
    # slot is taken before the account is made and handed back if none is.
    client = _anon_client_key(_client_ip(request))
    if not auth.take_register_slot(client):
        return _register_view(request, _REGISTER_THROTTLED, email,
                              status.HTTP_429_TOO_MANY_REQUESTS)
    created = False
    try:
        if db.scalar(select(models.User).where(models.User.email == email)) is not None:
            return _register_view(request, "An account with that email already exists.",
                                  email, 400)

        user = models.User(email=email, password_hash=auth.hash_password(password),
                           is_superuser=False)
        db.add(user)
        try:
            db.commit()
        except IntegrityError:                # lost a race on the unique email
            db.rollback()
            return _register_view(request, "An account with that email already exists.",
                                  email, 400)
        created = True
    finally:
        if not created:
            auth.release_register_slot(client)

    log.info("registered new user %s (uid %s)", user.email, user.id)
    usage.record(db, usage.ACCOUNT_CREATED, signed_in=True)
    request.session.clear()
    auth.login_session(request, user)         # sign them straight in
    return RedirectResponse("/dashboard", status_code=302)


# --------------------------------------------------------------------------- #
# operator
# --------------------------------------------------------------------------- #
RUNS_PER_PAGE = 10


@app.get("/dashboard", response_class=HTMLResponse)
def dashboard(request: Request, page: int = 1, github: str = "", op=Depends(auth.current_user),
              db: Session = Depends(get_session)):
    # A normal user sees only their own runs; a superuser sees everyone's. Drafts (not yet
    # submitted from the configure screen) are hidden until submitted.
    q = (select(models.Run)
         .where(models.Run.is_archived.is_(False), models.Run.submitted.is_(True))
         .order_by(models.Run.created_at.desc()))
    if not op.is_superuser:                      # and their labs' (labs.py)
        q = q.where(labs_mod.visible(models.Run.owner_id, models.Run.lab_id, db, op))
    # Paginate: every run renders its full sample table (collapsed runs are only hidden with
    # CSS), so an operator with a few 96-barcode runs - or a superuser, who sees everyone's -
    # was rendering thousands of rows per page load.
    total = db.scalar(select(func.count()).select_from(q.subquery())) or 0
    pages = max(1, -(-total // RUNS_PER_PAGE))
    page = max(1, min(page, pages))
    runs = db.scalars(q.limit(RUNS_PER_PAGE).offset((page - 1) * RUNS_PER_PAGE)).all()
    clients = _clients_for(db, op)
    return templates.TemplateResponse(
        request, "dashboard.html",
        {"user": op, "runs": runs, "clients": clients, "drafts": _unsubmitted(db, op),
         "page": page, "pages": pages, "total_runs": total,
         "configs": _configs_for(db, op),
         "proc": {r.id: _fmt_dur(_run_processing_seconds(r)) for r in runs},
         "expiry": {r.id: _run_expiry_iso(r) for r in runs},
         "input_expiry": {r.id: _input_expiry_iso(r) for r in runs},
         "resources": settings.resources,
         "github_notice": _GITHUB_LINK_NOTICES.get(github)},
    )


def _unsubmitted(db: Session, op: models.User) -> list[dict]:
    """The user's own uploads registered but not yet submitted (a closed tab, a crash), each
    with how long until the sweep removes it: the console links back to their configure
    screens. A superuser's are theirs alone, like anyone's."""
    drafts = db.scalars(
        select(models.Run).where(models.Run.owner_id == op.id, models.Run.submitted.is_(False),
                                 models.Run.is_archived.is_(False))
        .options(selectinload(models.Run.samples))
        .order_by(models.Run.created_at.desc()).limit(5)).all()
    out = []
    for run in drafts:
        left = services.DRAFT_KEEP_HOURS * 3600 - (_elapsed(run.created_at, None) or 0)
        hours = math.ceil(left / 3600) if left > 0 else 0
        out.append({"run": run, "n": len(run.samples),
                    "left": (f"in about {hours} hours" if hours > 1 else "within the hour")})
    return out


def _upload_limits(op: models.User) -> dict:
    """What the New run page checks a chosen folder against before sending it (the server
    enforces them too)."""
    return {"bytes": MAX_RUN_BYTES, "files": MAX_UPLOAD_FILES,
            "quota": settings.user_quota_remaining(op.id)}


@app.get("/runs/new", response_class=HTMLResponse)
def new_run_form(request: Request, op=Depends(auth.current_user)):
    return templates.TemplateResponse(request, "new_run.html",
                                      {"request": request, "user": op, "error": None,
                                       "limits": _upload_limits(op)})


@app.post("/runs")
def create_run(
    request: Request,
    op=Depends(auth.require_superuser),      # registering an arbitrary SERVER path is a
    name: str = Form(""),                    # superuser action; normal users upload instead
    raw_path: str = Form(...),
    sample_sheet: str = Form(""),
    db: Session = Depends(get_session),
):
    try:
        run, n = services.register_run(
            db, name=name, raw_path=raw_path.strip(),
            sample_sheet=sample_sheet.strip() or None, owner=op,
        )
    except (FileNotFoundError, ValueError) as exc:
        return templates.TemplateResponse(
            request, "new_run.html", {"user": op, "error": str(exc),
                                      "limits": _upload_limits(op)},
            status_code=status.HTTP_400_BAD_REQUEST,
        )
    log.info("registered run %s (%s) with %d sample(s)", run.id, run.name, n)
    return RedirectResponse(f"/runs/{run.id}", status_code=302)


# --- browser upload of a fastq_pass folder (multi-file, streamed) ----------- #
# Operators pick the fastq_pass folder in the browser; the client uploads each file
# individually (so multi-GB runs stream to disk one part at a time, never buffered
# whole), then finalises. Files land under uploads/session-<token>/fastq_pass/<barcode>/.
_TOKEN_RE = re.compile(r"^[0-9a-f]{16,64}$")
_FASTQ_RE = re.compile(r"\.(fastq|fq)(\.gz)?$", re.IGNORECASE)
# what an upload keeps: FASTQ, or unaligned BAM as Dorado writes it (validation_engine/bam.py)
_READS_RE = re.compile(r"\.((fastq|fq)(\.gz)?|bam)$", re.IGNORECASE)
_BAM_MAGIC = b"BAM\x01"         # a BAM file's first bytes, once its BGZF (gzip) is unpacked
_UPLOAD_CHUNK = 1 << 20      # 1 MiB


class _UploadRejected(Exception):
    """Raised mid-stream to reject an upload (bad content or over quota). The partial file
    is removed and the route turns this into an HTTP error."""

    def __init__(self, status_code: int, detail: str):
        self.status_code = status_code
        self.detail = detail


# Stop accepting uploads once the data volume passes this fraction full, so processing +
# deliverables always have headroom (tunable). At/above it, new uploads are refused.
# Upload ceilings by disk use: no-login uploads pause first (75%) so the remaining space
# goes to signed-in users, whose uploads pause at 90%.
_MAX_DISK_PCT = int(os.environ.get("PLASVALIDATE_MAX_DISK_PCT", "90"))
_ANON_MAX_DISK_PCT = int(os.environ.get("PLASVALIDATE_ANON_MAX_DISK_PCT", "75"))
# Max total raw upload per run (per upload session). Raw is transient - deleted once the run
# finishes - so the limit is per-run, not a per-user store quota.
MAX_RUN_BYTES = int(os.environ.get("PLASVALIDATE_MAX_RUN_GB", "20")) * 1024**3
# Anonymous (no-login) uploads are abuse-exposed, so they get their own, tighter per-run cap
# and a hard barcode ceiling. Tunable via env; defaults chosen for the public NAR deployment.
MAX_ANON_RUN_BYTES = int(os.environ.get("PLASVALIDATE_MAX_ANON_RUN_GB", "5")) * 1024**3
MAX_ANON_BARCODES = int(os.environ.get("PLASVALIDATE_MAX_ANON_BARCODES", "96"))
# Files in one upload session. The disk ceiling counts bytes, not inodes, and 5 GB of tiny
# files is millions of them. MinKNOW writes a barcode's reads as a file per few thousand
# reads, so a big run has a few hundred files per barcode at most: 20,000 for a signed-in
# upload, and 100 per barcode at the no-login barcode limit (9,600 at 96).
MAX_UPLOAD_FILES = int(os.environ.get("PLASVALIDATE_MAX_UPLOAD_FILES", "20000"))
MAX_ANON_UPLOAD_FILES = int(os.environ.get("PLASVALIDATE_MAX_ANON_UPLOAD_FILES",
                                           str(100 * MAX_ANON_BARCODES)))
# Sample sheets are tiny CSVs; cap them hard so a giant ".csv" can't fill the disk.
_MAX_SHEET_BYTES = 5 * 1024**2
# Reference sets are small FASTA/TSV text (a handful of constructs). The whole upload is capped
# at references.MAX_REF_SET_BYTES (PLASVALIDATE_MAX_REF_SET_MB), read at request time, so it
# can't be buffered unbounded in the web process (the /references path holds the text in RAM
# to parse it, unlike the streamed-to-disk FASTQ/sheet paths).
# Upload compression is ADAPTIVE: store raw as-is (fast, no CPU) while there's room, and
# start gzipping on arrival once the volume passes this fraction full - trading speed for
# space only when space starts to matter (uploads still stop entirely at _MAX_DISK_PCT).
# Force it always-on with PLASVALIDATE_COMPRESS_UPLOADS=1.
_COMPRESS_ABOVE_PCT = int(os.environ.get("PLASVALIDATE_COMPRESS_ABOVE_PCT", "50"))
_COMPRESS_UPLOADS = os.environ.get("PLASVALIDATE_COMPRESS_UPLOADS", "").strip().lower() in (
    "1", "true", "yes", "on")


def _disk_pct() -> float:
    """Current data-volume usage as a percentage (0 if it can't be read)."""
    import shutil
    try:
        du = shutil.disk_usage(settings.data_dir)
        return du.used / du.total * 100 if du.total else 0.0
    except OSError:
        return 0.0


def _dir_size(path: Path) -> int:
    total = 0
    try:
        for dp, _dn, files in os.walk(path):
            for f in files:
                try:
                    total += (Path(dp) / f).stat().st_size
                except OSError:
                    pass
    except OSError:
        pass
    return total


def _reserve_session_bytes(session_dir: Path, want: int,
                           max_run_bytes: int | None = None, *,
                           disk_pct: int | None = None,
                           quota_remaining: int | None = None) -> int:
    """Atomically reserve up to *want* upload bytes for this run and return how many were
    granted (0 once the per-run cap or the disk ceiling is reached). ``max_run_bytes`` lets
    the anonymous no-login path enforce its own, tighter per-run cap; it defaults to the
    module-level MAX_RUN_BYTES read at call time (so tests can monkeypatch that global).

    The budget is the 20 GB per-run limit minus what's already been reserved, intersected with
    the headroom left before the data volume passes the usage ceiling (default 90%) - all read
    from AND written back to the .uploaded_bytes counter under a SINGLE exclusive advisory lock
    (worker processes share this file). Doing the check and the increment atomically is what
    stops N concurrent uploads in one session from each seeing the same pre-increment total and
    each claiming the full remaining budget (a check-then-increment TOCTOU that let the per-run
    cap be overshot ~N times). A missing counter (in-flight legacy session) is seeded from a
    one-time walk of the dir. Give back any granted bytes you don't actually write with
    _release_session_bytes()."""
    import fcntl
    import shutil
    if max_run_bytes is None:
        max_run_bytes = MAX_RUN_BYTES
    try:
        du = shutil.disk_usage(settings.data_dir)
    except OSError:
        return 0
    ceiling = _MAX_DISK_PCT if disk_pct is None else disk_pct
    disk_headroom = max(0, int(du.total * ceiling / 100) - du.used)
    counter = session_dir / ".uploaded_bytes"
    try:
        with open(counter, "a+", encoding="utf-8") as fh:
            fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
            fh.seek(0)
            raw = fh.read().strip()
            try:
                cur = int(raw) if raw else _dir_size(session_dir / "fastq_pass")
            except ValueError:
                cur = _dir_size(session_dir / "fastq_pass")
            # The per-user quota is a ceiling on every write, not just on session create:
            # a user sitting at 49 of 50 GB passed that one check and could then upload a
            # further 20 GB (the per-run cap) on top.
            limits = [want, max_run_bytes - cur, disk_headroom]
            if quota_remaining is not None:
                limits.append(quota_remaining - cur)
            granted = max(0, min(limits))
            fh.seek(0)
            fh.truncate()
            fh.write(str(cur + granted))
            return granted
    except OSError:
        return 0


def _release_session_bytes(session_dir: Path, n: int) -> None:
    """Return *n* reserved-but-unwritten bytes to the run's budget (a rejected upload, or a
    client that sent fewer bytes than it reserved), under the same exclusive lock as the
    reserve so the read-modify-write can't lose a concurrent update."""
    import fcntl
    if n <= 0:
        return
    counter = session_dir / ".uploaded_bytes"
    try:
        with open(counter, "a+", encoding="utf-8") as fh:
            fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
            fh.seek(0)
            raw = fh.read().strip()
            try:
                cur = int(raw) if raw else 0
            except ValueError:
                cur = 0
            fh.seek(0)
            fh.truncate()
            fh.write(str(max(0, cur - n)))
    except OSError:
        pass


# What an upload session has received, beside its .uploaded_bytes counter and under that
# counter's lock: "<decoded> <received> <files>", the bytes its FASTQs unpack to, the bytes
# that arrived for them (actual bytes, not the reservations .uploaded_bytes also holds), and
# how many files it holds.
_TALLY_FILE = ".upload_tally"


def _tally_session(session_dir: Path, *, decoded: int = 0, received: int = 0, files: int = 0,
                   max_files: int | None = None) -> None:
    """Add to the session's tally, or raise _UploadRejected (adding nothing) when the
    session's FASTQs would unpack to more than _MAX_GZ_EXPANSION times the bytes received
    plus _GZ_SESSION_FLOOR once, or hold more than *max_files* files. Negative amounts give
    back what a refused or removed file had added, without a check.

    The expansion bound is per session: checked per file, as it was, any number of small
    .gz files could each unpack 64 MB, about 1000-fold in all. It counts the bytes actually
    received rather than the reservations: a request without a Content-Length reserves the
    whole remaining budget, which would otherwise lend its own expansion allowance."""
    import fcntl
    try:
        with open(session_dir / ".uploaded_bytes", "a+", encoding="utf-8") as lock:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
            tally = session_dir / _TALLY_FILE
            try:
                cur = [int(x) for x in tally.read_text(encoding="utf-8").split()][:3]
            except (OSError, ValueError):
                cur = []
            cur += [0] * (3 - len(cur))
            new = [max(0, cur[0] + decoded), max(0, cur[1] + received), max(0, cur[2] + files)]
            if decoded > 0 and new[0] > _MAX_GZ_EXPANSION * new[1] + _GZ_SESSION_FLOOR:
                raise _UploadRejected(
                    status.HTTP_400_BAD_REQUEST,
                    f"together, this upload's files unpack to more than {_MAX_GZ_EXPANSION} "
                    f"times the size they were sent at ({_fmt_bytes(new[0])} from "
                    f"{_fmt_bytes(new[1])}), far more than sequencing reads do (they gzip "
                    "about 3-fold), so it was refused. If the reads have one quality score "
                    "throughout (made from a FASTA), upload them uncompressed (.fastq) instead")
            if files > 0 and max_files is not None and new[2] > max_files:
                raise _UploadRejected(
                    status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
                    f"this upload already holds {max_files:,} files, the most one upload can. "
                    "Join each barcode's files into one (for example, cat *.fastq.gz > "
                    "barcode01.fastq.gz) and upload again")
            tally.write_text(" ".join(map(str, new)), encoding="utf-8")
    except OSError:
        if decoded > 0 or received > 0 or files > 0:
            raise _UploadRejected(status.HTTP_409_CONFLICT,
                                  "the upload session is gone or the server could not record "
                                  "this file; start the upload again")


# The files an upload session holds, one JSON line each as it is kept ({"relpath", "bytes"}):
# an upload that paused (the connection kept dropping), resumed in the page or after a reload,
# sends only the rest.
_COMMITTED_FILE = ".committed.jsonl"


def _note_committed(session_dir: Path, relpath: str, nbytes: int | None) -> None:
    """Add a kept file to the session's record, under the counter's lock (files arrive three
    at a time). A session that has gone (discarded) is left gone."""
    import fcntl
    try:
        with open(session_dir / ".uploaded_bytes", "a+", encoding="utf-8") as lock:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
            with open(session_dir / _COMMITTED_FILE, "a", encoding="utf-8") as fh:
                fh.write(json.dumps({"relpath": relpath, "bytes": nbytes}) + "\n")
    except OSError:
        pass


def _committed_files(session_dir: Path) -> dict[str, int | None]:
    """{relpath: bytes} of the files the session holds; a resent file's latest copy."""
    out: dict[str, int | None] = {}
    try:
        lines = (session_dir / _COMMITTED_FILE).read_text(encoding="utf-8").splitlines()
    except OSError:
        return out
    for line in lines:
        try:
            rec = json.loads(line)
            out[str(rec["relpath"])] = rec.get("bytes")
        except (ValueError, KeyError, TypeError):
            continue                    # a line cut short by a crash
    return out


def _upload_status(base: Path) -> JSONResponse:
    """What an unfinished upload already holds, for the page to resume it: the files kept
    (relpath and size), whether a sample sheet and designs arrived, and how long until the
    sweep removes it (6 hours after its last file)."""
    import time
    try:
        idle = time.time() - services._tree_mtime(base)
    except OSError:
        idle = 0
    return JSONResponse({"files": _committed_files(base), "bytes": _session_bytes(base),
                         "sheet": (base / "sample_sheet.csv").is_file(),
                         "references": len(_session_designs(base)),
                         "expires_in": max(0, int(services.ORPHAN_UPLOAD_AGE - idle))})


def _upload_session_dir(uid: int, token: str) -> Path:
    if not _TOKEN_RE.match(token or ""):
        raise HTTPException(status.HTTP_400_BAD_REQUEST, "bad upload token")
    return settings.user_uploads_dir(uid) / f"session-{token}"


_DISCARDED = "this upload was discarded; start it again"


class _UploadSink:
    """One uploaded file on its way to *dest*.

    Validates it as it arrives: a FASTQ must start with '@' and a BAM with its magic bytes
    (read through gzip when the source is gzip, which must also decode cleanly to its end),
    and the stream is aborted with 413 past ``max_bytes`` source bytes. ``compress`` gzips a plain source at a fast level. The file
    is opened on the first byte, so an empty part leaves nothing behind, and writes run off
    the event loop (gzip at level 1 is ~10-15 ms per MiB, which inline would stall every other
    request the worker is serving). ``abort`` removes the partial file; ``written`` is the
    number of source bytes kept.

    Each attempt writes to its own hidden ``.upload-<id>.part`` beside *dest* and renames it
    over *dest* only once it has validated and been counted, so a resent file (the upload pages
    retry a dropped connection) replaces the old copy whole, and a late ``abort`` from an
    earlier, cut-off attempt deletes only its own part file, never the copy a retry committed.

    With ``session`` (an upload session's dir) the file is counted in the session's tally
    (_tally_session): a new file against ``max_files`` before it is created, and the bytes it
    unpacks to against the session's expansion bound as they arrive, a few MB at a time.
    ``abort`` gives back what it had added."""

    def __init__(self, dest: Path, *, compress: bool = False, input_gz: bool = False,
                 max_bytes: int | None = None, require_first: bytes | None = None,
                 session: Path | None = None, max_files: int | None = None):
        self.dest = dest
        self._part = dest.parent / f".upload-{uuid.uuid4().hex}.part"   # short: a name may be 255 bytes
        self.compress = compress
        self.max_bytes = max_bytes
        self.require_first = require_first
        self.written = 0
        self.arrived = 0                   # as written, but kept by abort (for the log)
        self._first_ok = require_first is None
        self._head = b""                   # the first decoded bytes, for require_first
        self._raw = None
        self._raw_opened = False
        self._out = None
        self._inflate = _GzipCheck() if input_gz else None
        self.session = session
        self.max_files = max_files
        self._tallied = [0, 0, 0]          # decoded, received, files added to the session

    def _decoded(self) -> int:
        """Bytes this file unpacks to so far: its gzip output, or a plain file's own bytes."""
        return self._inflate._out if self._inflate is not None else self.written

    def _tally(self, *, final: bool = False) -> None:
        """Add this file's new decoded and received bytes to the session's tally: once a few
        MB have built up, and at the end."""
        decoded = self._decoded() - self._tallied[0]
        if decoded < _DECODED_STEP and not (final and (decoded or self.written > self._tallied[1])):
            return
        received = self.written - self._tallied[1]
        _tally_session(self.session, decoded=decoded, received=received)
        self._tallied[0] += decoded
        self._tallied[1] += received

    async def write(self, chunk: bytes) -> None:
        if chunk:
            await anyio.to_thread.run_sync(self._write, chunk)

    def _write(self, chunk: bytes) -> None:
        decoded = self._inflate.feed(chunk) if self._inflate is not None else chunk
        if not self._first_ok and decoded:
            want = len(self.require_first)
            if self._inflate is not None:
                self._head = decoded              # the checker's first bytes so far
            else:
                self._head += decoded[:want - len(self._head)]
            if len(self._head) >= want:
                self._first_ok = True
                if self._head[:want] != self.require_first:
                    raise _UploadRejected(
                        status.HTTP_400_BAD_REQUEST,
                        "not a valid BAM file" if self.require_first == _BAM_MAGIC else
                        f"not a valid FASTQ - each file must start with "
                        f"'{self.require_first.decode()}'")
        if self.max_bytes is not None and self.written + len(chunk) > self.max_bytes:
            raise _UploadRejected(status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
                                  "upload would exceed your available storage")
        if self._raw is None:
            from validation_engine.fastq import gzip_open
            if self.session is not None and not self.dest.exists():
                _tally_session(self.session, files=1, max_files=self.max_files)
                self._tallied[2] = 1
            try:
                # in a session, only the barcode folder: a discarded session stays gone
                self.dest.parent.mkdir(parents=self.session is None, exist_ok=True)
            except FileNotFoundError:
                raise _UploadRejected(status.HTTP_409_CONFLICT, _DISCARDED) from None
            self._raw = self._part.open("wb")
            self._raw_opened = True
            self._out = (gzip_open(self._raw, "wb", compresslevel=1)
                         if self.compress else self._raw)
        self._out.write(chunk)
        self.written += len(chunk)
        self.arrived += len(chunk)
        if self.session is not None:
            self._tally()

    async def finish(self) -> None:
        """Flush and close; a gzip source must also have ended cleanly."""
        await anyio.to_thread.run_sync(self._finish)

    def _finish(self) -> None:
        self._close()
        if self._inflate is not None and self.written:
            self._inflate.finish()
        if self.session is not None:
            self._tally(final=True)
        if self._raw_opened:                    # nothing is written for an empty part
            try:
                os.replace(self._part, self.dest)   # last: a refusal above leaves no file behind
            except FileNotFoundError:           # the session was discarded meanwhile
                raise _UploadRejected(status.HTTP_409_CONFLICT, _DISCARDED) from None

    def _close(self) -> None:
        # Close the gzip wrapper (writing its trailer) THEN the file, each independently, so a
        # failure writing the trailer (e.g. disk full) still closes the file handle.
        out, raw = self._out, self._raw
        self._out = self._raw = None
        try:
            if out is not None and out is not raw:
                out.close()
        finally:
            if raw is not None:
                raw.close()

    def abort(self) -> None:
        try:
            self._close()
        except OSError:
            pass
        self._part.unlink(missing_ok=True)      # its own attempt only: never a committed copy
        self.written = 0
        if self.session is not None and any(self._tallied):
            decoded, received, files = self._tallied
            self._tallied = [0, 0, 0]
            _tally_session(self.session, decoded=-decoded, received=-received, files=-files)


# Nanopore FASTQ gzips to roughly a third or a quarter of its size. Anything that expands far
# beyond that is not sequencing data, and would later unpack into the job's RAM-backed scratch.
# Reads with one quality character throughout (a FASTQ made from a FASTA, or from a BAM
# without qualities) of a small plasmid gzip up to about 50-fold at -9 and are refused too:
# 20 keeps a 5 GB upload from unpacking past 100 GB, so the refusal points them at the
# uncompressed file instead, which counts in full against the quota.
# The bound is kept per upload session (_tally_session): the session's files may unpack to
# 20 times the bytes received, plus 64 MB once, so a small upload is never refused on its
# ratio alone. Each file is also checked on its own, past a few MB, for the clearer message.
_MAX_GZ_EXPANSION = 20
_GZ_EXPANSION_FLOOR = 4 * 1024**2       # per file
_GZ_SESSION_FLOOR = 64 * 1024**2        # per session, allowed once
_DECODED_STEP = 4 * 1024**2             # decoded bytes a file adds to the session's tally at once


class _GzipCheck:
    """Decompress a gzip source as it streams in, without keeping the output: returns the
    first decoded bytes (up to four, for the FASTQ or BAM check), refuses a stream that is corrupt, truncated or
    expands past _MAX_GZ_EXPANSION, and follows multi-member files (bgzip, concatenated .gz)."""

    _STEP = 1 << 20

    def __init__(self):
        from validation_engine import fastq      # gzip through ISA-L when it is installed
        self._fastq = fastq
        self._d = fastq.gzip_decompressor()
        self._in = 0
        self._out = 0
        self._head = b""

    def feed(self, chunk: bytes) -> bytes:
        self._in += len(chunk)
        data = chunk
        while data:
            if self._d.eof:
                if not data.strip(b"\x00"):         # zero padding after the last member
                    break
                self._d = self._fastq.gzip_decompressor()
            try:
                out = self._d.decompress(data, self._STEP)
            except self._fastq.ZLIB_ERRORS:
                raise _UploadRejected(
                    status.HTTP_400_BAD_REQUEST,
                    "not a valid gzip file - it may be corrupt, or not gzip at all")
            self._out += len(out)
            if len(self._head) < len(_BAM_MAGIC) and out:     # enough for either check
                self._head += out[:len(_BAM_MAGIC) - len(self._head)]
            if self._out > max(_GZ_EXPANSION_FLOOR, _MAX_GZ_EXPANSION * self._in):
                raise _UploadRejected(
                    status.HTTP_400_BAD_REQUEST,
                    f"this .gz file expands more than {_MAX_GZ_EXPANSION}-fold, far more "
                    "than sequencing reads do (about 3-fold), so it was refused. If its reads "
                    "have one quality score throughout (made from a FASTA), upload it "
                    "uncompressed (.fastq) instead")
            # A member that ended leaves the rest of the chunk (the next members) in
            # unused_data; carrying it to the next call decoded one member per chunk, so most
            # of a BGZF file (64 KB members) was never decoded at all.
            data = self._d.unused_data if self._d.eof else self._d.unconsumed_tail
        return self._head

    def finish(self) -> None:
        if not self._d.eof:
            raise _UploadRejected(
                status.HTTP_400_BAD_REQUEST,
                "this .gz file is truncated - the copy may have been cut off; "
                "please upload it again")


async def _receive_upload(request: Request, open_sink, *,
                          max_field_bytes: int = 16 * 1024) -> "_UploadSink | None":
    """Read a multipart upload straight off the request stream: the small text fields are
    collected (bounded), and the single file part goes to ``open_sink(fields, filename)``,
    which returns an ``_UploadSink``, or None to skip the file (its bytes are discarded).

    Call this only once the route's own checks (session, token, quota) have passed: nothing
    is read before that, and nothing is spooled to a temp file. Returns the finished sink, or
    None when the file was skipped or absent. On any error the partial file is removed."""
    from python_multipart.multipart import MultipartParser, parse_options_header

    ctype, params = parse_options_header(request.headers.get("content-type", ""))
    boundary = params.get(b"boundary")
    if ctype != b"multipart/form-data" or not boundary:
        raise _UploadRejected(status.HTTP_400_BAD_REQUEST, "expected a multipart file upload")

    fields: dict[str, str] = {}
    part = {"name": "", "is_file": False, "skip": False, "buf": bytearray(),
            "hname": b"", "hval": b"", "disp": b""}
    upload = {"sink": None, "files": 0}
    pending: list[bytes] = []

    def on_part_begin():
        part.update(name="", is_file=False, skip=False, buf=bytearray(), disp=b"")

    def on_header_field(data, start, end):
        part["hname"] += data[start:end]

    def on_header_value(data, start, end):
        part["hval"] += data[start:end]

    def on_header_end():
        if part["hname"].lower() == b"content-disposition":
            part["disp"] = part["hval"]
        part["hname"] = part["hval"] = b""

    def on_headers_finished():
        _, opts = parse_options_header(part["disp"])
        part["name"] = opts.get(b"name", b"").decode("utf-8", "replace")
        if b"filename" in opts:
            upload["files"] += 1
            if upload["files"] > 1:
                raise _UploadRejected(status.HTTP_400_BAD_REQUEST, "send one file per request")
            part["is_file"] = True
            sink = open_sink(fields, opts[b"filename"].decode("utf-8", "replace"))
            upload["sink"] = sink
            part["skip"] = sink is None
        elif len(fields) >= 20:
            raise _UploadRejected(status.HTTP_400_BAD_REQUEST, "too many form fields")

    def on_part_data(data, start, end):
        if part["is_file"]:
            if not part["skip"]:
                pending.append(bytes(data[start:end]))
            return
        part["buf"] += data[start:end]
        if len(part["buf"]) > max_field_bytes:
            raise _UploadRejected(status.HTTP_400_BAD_REQUEST, "form field too long")

    def on_part_end():
        if not part["is_file"] and part["name"]:
            fields[part["name"]] = part["buf"].decode("utf-8", "replace")

    parser = MultipartParser(boundary, {
        "on_part_begin": on_part_begin, "on_part_data": on_part_data,
        "on_part_end": on_part_end, "on_header_field": on_header_field,
        "on_header_value": on_header_value, "on_header_end": on_header_end,
        "on_headers_finished": on_headers_finished,
    })
    from python_multipart.exceptions import ParseError
    try:
        try:
            async for chunk in request.stream():
                parser.write(chunk)
                for data in pending:
                    await upload["sink"].write(data)
                pending.clear()
            parser.finalize()
        except ParseError as exc:          # a body the parser can't read is the client's error
            raise _UploadRejected(status.HTTP_400_BAD_REQUEST,
                                  "the upload was not a readable multipart body") from exc
        if upload["sink"] is not None:
            await upload["sink"].finish()
    except BaseException:
        if upload["sink"] is not None:
            upload["sink"].abort()
        raise
    return upload["sink"]


def _declared_length(request: Request) -> int | None:
    """The request's Content-Length, when the client sent a usable one."""
    try:
        n = int(request.headers.get("content-length", ""))
    except ValueError:
        return None
    return n if n >= 0 else None

def _storage_full() -> bool:
    """True once the data volume is at/above the signed-in upload ceiling (default 90%)."""
    import shutil
    try:
        du = shutil.disk_usage(settings.data_dir)
    except OSError:
        return False
    return du.used >= du.total * _MAX_DISK_PCT / 100


def _anon_uploads_paused() -> bool:
    """No-login uploads stop at their own (default 75%) disk ceiling, so a nearly full server
    keeps its remaining space for signed-in users. The one-click sample run is exempt: it
    uses a tiny bundled file and must always work."""
    return _disk_pct() >= _ANON_MAX_DISK_PCT


def _anon_paused_message() -> str:
    why = (f"No-login uploads are paused because the server is nearly full "
           f"(over {_ANON_MAX_DISK_PCT}% of its storage is in use).")
    if _storage_full():
        return why + " Please try again later."
    return why + " Sign in or create a free account to upload now, or try again later."


# An upload's quota, worked out once when it starts (the whole-tree walk used to run for every
# file, on the event loop): {"left": the user's quota left then, "peers": the other upload
# sessions' byte counters then}. What those sessions add later, and the counters of sessions
# started since, count against this one too, so two uploads at once can't each fill the quota.
_QUOTA_FILE = ".quota.json"


@contextlib.contextmanager
def _user_upload_lock(uid: int):
    """Serialise one user's quota reservations across sessions and workers."""
    import fcntl
    root = settings.user_uploads_dir(uid)
    root.mkdir(parents=True, exist_ok=True)
    with open(root / ".quota.lock", "a+", encoding="utf-8") as fh:
        fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
        yield


def _peer_sessions(uid: int, base: Path) -> list[Path]:
    root = settings.user_uploads_dir(uid)
    return [d for d in root.glob("session-*") if d != base and d.is_dir()] if root.is_dir() else []


def _start_quota(uid: int, base: Path) -> None:
    with _user_upload_lock(uid):
        rec = {"left": settings.user_quota_remaining(uid),
               "peers": {d.name: _session_bytes(d) for d in _peer_sessions(uid, base)
                         if (d / ".uploaded_bytes").exists()}}
        (base / _QUOTA_FILE).write_text(json.dumps(rec), encoding="utf-8")


def _session_quota(uid: int, base: Path) -> int | None:
    """The quota left for this session's files (its own counter is taken off by the reserve),
    or None for a session started before this was recorded. Call under _user_upload_lock."""
    try:
        rec = json.loads((base / _QUOTA_FILE).read_text(encoding="utf-8"))
        left, peers = int(rec["left"]), dict(rec["peers"])
    except (OSError, ValueError, KeyError, TypeError):
        return None
    added = 0
    for d in _peer_sessions(uid, base):
        if (d / ".uploaded_bytes").exists():
            added += max(0, _session_bytes(d) - int(peers.get(d.name, 0)))
    return left - added


@app.post("/runs/upload")
def create_upload_session(op=Depends(auth.current_user)):
    """Start an upload session; returns the token the client uploads files into."""
    _refuse_during_redeploy()
    if _storage_full():
        raise HTTPException(
            status.HTTP_507_INSUFFICIENT_STORAGE,
            f"Uploads are paused - the server is at its {_MAX_DISK_PCT}% storage limit. "
            "Please try again once space frees up.")
    # Enforce the per-user persistent-storage quota on the write path. A user's persistent
    # footprint (deliverables + references; prior raw is reaped) accumulates run over run, so
    # refuse a new upload once they are already at/over their quota - this bounds one user's
    # blast radius instead of letting it grow until the shared volume hits the global ceiling.
    if settings.user_quota_remaining(op.id) <= 0:
        raise HTTPException(
            status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
            f"You've used your full {_fmt_bytes(USER_QUOTA_BYTES)} per-user storage quota. "
            "Delete old runs or reference sets to free space, then start a new upload.")
    settings.ensure_user_dirs(op.id)
    token = uuid.uuid4().hex
    base = settings.user_uploads_dir(op.id) / f"session-{token}"
    (base / "fastq_pass").mkdir(parents=True, exist_ok=True)
    _start_quota(op.id, base)
    return JSONResponse({"token": token})


_FAIL_DIR_RE = re.compile(r"(^|/)(fastq|bam)_fail(/|$)", re.IGNORECASE)
_BARCODE_DIR_RE = re.compile(r"^(barcode\d+|unclassified)$", re.IGNORECASE)
_BARCODE_IN_NAME_RE = re.compile(r"(?<![A-Za-z0-9])(barcode\d+|unclassified)(?![A-Za-z0-9])",
                                 re.IGNORECASE)


def _barcode_of(relpath: str) -> str | None:
    """The barcode an uploaded file belongs to: the innermost folder named exactly barcodeNN
    (or unclassified), else a barcodeNN word in the file's own name (MinKNOW names each file
    ..._barcode07_..., which is all a phone's file chooser sends), else None (a flat sample).
    The first match anywhere in the path used to win, so a picked folder called
    "plasmids_barcode13-24" or a MinKNOW sample ID "barcode01-12" merged every barcode."""
    parts = relpath.split("/")
    for folder in reversed(parts[:-1]):
        if _BARCODE_DIR_RE.match(folder):
            return folder.lower()
    m = _BARCODE_IN_NAME_RE.search(parts[-1])
    return m.group(1).lower() if m else None


def _is_mac_metadata(relpath: str) -> bool:
    """A macOS AppleDouble file ("._reads.fastq.gz") or anything under a zip's __MACOSX
    folder: metadata named like the file beside it, never reads."""
    parts = relpath.split("/")
    return parts[-1].startswith("._") or "__MACOSX" in parts[:-1]
_CHUNK_INDEX_RE = re.compile(r"(_\d+)+$")      # MinKNOW's ..._0, ..._1 chunk numbering


def _normalised_fastq_name(name: str) -> str:
    """Lower-case the FASTQ or BAM extension ("READS.FASTQ.GZ" -> "READS.fastq.gz"): uploads
    accept any case, and the pipeline's tests match the lower-case extensions."""
    m = _READS_RE.search(name)
    return name[: m.start()] + m.group(0).lower() if m else name


def _note_flat_sample(base: Path, relpath: str, name: str) -> None:
    """Record which sample a barcode-less FASTQ appears to belong to: its folder plus its name
    without the extension and any MinKNOW chunk number. Finalize refuses a session whose
    barcode-less files look like more than one sample, rather than merging them."""
    folder = relpath.rsplit("/", 1)[0] if "/" in relpath else ""
    stem = _CHUNK_INDEX_RE.sub("", name[: _READS_RE.search(name).start()])
    key = f"{folder}/{stem}" if folder else stem
    try:
        with open(base / ".flat_samples", "a", encoding="utf-8") as fh:
            fh.write(key.replace("\n", " ") + "\n")
    except OSError:
        pass


def _present_fastq_dirs(base: Path) -> list[Path]:
    """The session's barcode folders that hold a file."""
    root = base / "fastq_pass"
    if not root.is_dir():
        return []
    return [d for d in root.iterdir() if d.is_dir() and any(d.iterdir())]


def _flat_sample_problem(base: Path) -> str | None:
    """Why this session can't be registered as uploaded, or None: its barcode-less FASTQs
    look like more than one sample (a flat folder of sampleA/sampleB files, or sample
    subfolders without barcode names), which would otherwise be validated as one clone."""
    try:
        keys = sorted({k for k in (base / ".flat_samples").read_text(encoding="utf-8").splitlines() if k})
    except OSError:
        return None
    if len(keys) < 2:
        return None
    shown = ", ".join(keys[:3]) + (f" and {len(keys) - 3} more" if len(keys) > 3 else "")
    return (f"These FASTQ files are not in barcodeNN folders, and they look like {len(keys)} "
            f"different samples ({shown}). Put each sample's reads in its own barcode01, "
            "barcode02, ... folder and upload again, or upload one sample at a time, so that "
            "separate samples are never merged into one.")


def _bam_problem(base: Path) -> str | None:
    """Why an uploaded BAM can't be used, or None: one aligned with hard clipping (its reads
    have lost bases), or one samtools can't read. Said at once, not when the run fails. Only
    the first 10,000 primary records are looked at here, so the request stays fast; the job
    counts them all before it reads them."""
    from validation_engine import bam
    root = base / "fastq_pass"
    for f in sorted(root.glob("*/*.bam")) if root.is_dir() else []:
        try:
            bam.check_usable(f, sample=10_000)
        except bam.BamInputError as exc:
            return str(exc)
    return None


def _reserve_for_request(request: Request, base: Path, cap: int, *, disk_pct: int | None = None,
                         quota_remaining: int | None = None) -> int:
    """Reserve this request's bytes against the run's budget BEFORE its body is read.

    The declared Content-Length (the whole multipart body, so a few hundred bytes over the
    file itself) must fit; a request that can't is refused without reading a byte of it. With
    no declared length the whole remaining budget is reserved and the sink's byte cap enforces
    it as the file streams in. The caller gives back what it doesn't use."""
    declared = _declared_length(request)
    want = declared if declared is not None else cap
    granted = _reserve_session_bytes(base, want, cap, disk_pct=disk_pct,
                                     quota_remaining=quota_remaining)
    if (declared is not None and granted < declared) or (want > 0 and granted <= 0):
        _release_session_bytes(base, granted)
        return -1
    return granted


# The longest file name, in bytes, the filesystems the portal runs on take (ext4, xfs, tmpfs).
_MAX_NAME_BYTES = 255
# The longest barcode folder name: a sample's barcode is stored in a 50-character column
# (models.Sample.barcode), and names every file the pipeline writes for it. A real one is
# barcode01 to barcode96; a 300-digit one was a 500 (ENAMETOOLONG).
_MAX_BARCODE_CHARS = 50


async def _receive_fastq(request: Request, base: Path, granted: int,
                         max_files: int | None = None, *, into: Path | None = None,
                         prefix: str = "") -> JSONResponse:
    """Stream one uploaded FASTQ into the session, placed by its barcode. Shared by the
    signed-in and no-login upload routes, which have already checked the session and reserved
    ``granted`` bytes; whatever isn't written is given back. The session holds at most
    ``max_files`` files, and its files' expansion is bounded as a whole (_tally_session).
    A connection that drops mid-file is logged as one line (session, file, bytes, time), not
    a traceback. *into* puts every file in that one sample's folder whatever its path (reads
    added to a sample, #19), named with *prefix* so they never replace its first reads."""
    import time
    from starlette.requests import ClientDisconnect
    placed: dict = {}
    started = time.monotonic()

    def open_sink(fields: dict, filename: str):
        relpath = (fields.get("relpath") or filename).replace("\\", "/")
        placed["relpath"] = relpath
        if "\x00" in relpath or "\x00" in (filename or ""):
            # open() raises ValueError on an embedded NUL, which was a 500
            raise _UploadRejected(status.HTTP_400_BAD_REQUEST,
                                  "a file or folder name contains a NUL character; rename it "
                                  "and upload it again")
        if not _READS_RE.search(filename or relpath or ""):
            return None                     # not FASTQ or BAM: skipped, not an error
        if _FAIL_DIR_RE.search(relpath):
            return None                     # reads that failed basecalling QC are not used
        if _is_mac_metadata(relpath) or _is_mac_metadata(filename or ""):
            return None                     # a macOS "._" twin, not reads
        if _barcode_of(relpath) == "unclassified":
            return None                     # reads basecalling couldn't assign: never processed
        name = _normalised_fastq_name(Path(filename or "reads").name)
        if name.startswith("."):
            # the pipeline skips hidden files (fastq.is_fastq), so a folder of them used to
            # fail at finalize with an error naming the server's path
            raise _UploadRejected(
                status.HTTP_400_BAD_REQUEST,
                f"{name}: its name starts with a dot, which marks a hidden file, and the "
                "pipeline skips hidden files. Rename it without the leading dot and upload "
                "it again.")
        is_bam = name.endswith(".bam")
        stored = name if name.endswith(".gz") or is_bam else name + ".gz"
        if len(stored.encode("utf-8")) > _MAX_NAME_BYTES:
            # the filesystem can't hold the name (ENAMETOOLONG was a 500); ".gz" because a
            # plain FASTQ may be gzipped on arrival, a gzipped one is stored as sent
            shown = name if len(name) <= 60 else f"{name[:40]}…{name[-12:]}"
            raise _UploadRejected(
                status.HTTP_400_BAD_REQUEST,
                f"{shown}: its name is longer than a file name can be here ({_MAX_NAME_BYTES} "
                f"bytes, {_MAX_NAME_BYTES - 3} for a FASTQ that isn't gzipped). Shorten it and "
                "upload it again.")
        placed["name"] = name
        if into is not None:
            name = prefix + name
            if len(name.encode("utf-8")) > _MAX_NAME_BYTES - 3:
                name = prefix + name[len(prefix):][-(_MAX_NAME_BYTES - 3 - len(prefix.encode())):]
            placed["name"], placed["barcode"] = name, into.name
            is_bam = name.endswith(".bam")
            already_gz = name.endswith(".gz") or is_bam
            placed["sink"] = _UploadSink(
                into / name, compress=False, input_gz=already_gz, max_bytes=granted,
                require_first=_BAM_MAGIC if is_bam else b"@", session=base, max_files=max_files)
            return placed["sink"]
        # Use the barcodeNN folder if the upload is already split into barcodes; otherwise a
        # flat folder of FASTQs is ONE sample ("barcode01"), which finalize checks.
        barcode = _barcode_of(relpath)
        if barcode is not None and len(barcode) > _MAX_BARCODE_CHARS:
            raise _UploadRejected(
                status.HTTP_400_BAD_REQUEST,
                f"{barcode[:20]}…: a barcode folder name can be at most {_MAX_BARCODE_CHARS} "
                "characters (barcode01, barcode02, ...). Rename the folder and upload again.")
        if barcode is None:
            barcode = "barcode01"
            _note_flat_sample(base, relpath, name)
            # say so with the second sample's first file, not after the whole upload
            problem = _flat_sample_problem(base)
            if problem:
                raise _UploadRejected(status.HTTP_400_BAD_REQUEST, problem)
        # Store uploads AS-IS for speed while the volume has room; once it passes the compress
        # threshold (default 50%), gzip plain FASTQ on arrival to slow the fill. Already-gzipped
        # uploads are never recompressed. The pipeline reads both plain and .gz natively.
        # A BAM is BGZF, a gzip: stored as sent, and unpacked as it arrives like a .gz, to
        # check it is a BAM and bound what it unpacks to.
        already_gz = name.endswith(".gz") or is_bam
        compress = (not already_gz) and (_COMPRESS_UPLOADS or _disk_pct() >= _COMPRESS_ABOVE_PCT)
        placed["barcode"] = barcode
        placed["sink"] = _UploadSink(
            base / "fastq_pass" / barcode / (name + ".gz" if compress else name),
            compress=compress, input_gz=already_gz, max_bytes=granted,
            require_first=_BAM_MAGIC if is_bam else b"@", session=base, max_files=max_files)
        return placed["sink"]

    sink = None
    try:
        sink = await _receive_upload(request, open_sink)
    except _UploadRejected as exc:
        # name the file: the page uploads a whole folder, and "not a valid gzip file" alone
        # left the user to guess which of hundreds it was
        detail = f"{placed['name']}: {exc.detail}" if placed.get("name") else exc.detail
        raise HTTPException(exc.status_code, detail)
    except ClientDisconnect:
        # nobody reads the reply; the page retries the file, or pauses the upload
        got = placed["sink"].arrived if placed.get("sink") is not None else 0
        log.warning("upload cut off: session %s… file %r, %s of %s bytes received in %.1f s",
                    base.name.removeprefix("session-")[:8], placed.get("relpath", "?"), got,
                    _declared_length(request) or "?", time.monotonic() - started)
        return JSONResponse({"detail": "the connection dropped"}, status_code=400)
    finally:
        # Give back whatever was reserved but not kept (a skipped or rejected file, or a
        # client that sent fewer bytes than it declared), so the total tracks bytes on disk.
        _release_session_bytes(base, granted - (sink.written if sink is not None else 0))
    if placed.get("relpath") and "\x00" not in placed["relpath"]:
        _note_committed(base, placed["relpath"], sink.written if sink is not None else None)
    if sink is None or not sink.written:
        return JSONResponse({"skipped": True})
    return JSONResponse({"ok": True, "barcode": placed["barcode"], "bytes": sink.written})


@app.post("/runs/upload/{token}/file")
async def upload_run_file(token: str, request: Request, op=Depends(auth.current_user)):
    """Receive one file of the picked folder, placed by its barcode. Non-FASTQ files are
    skipped (not an error). The body is read only after the session is known to be this
    user's and its bytes fit the per-run cap, the user's quota and the disk ceiling, and it
    goes straight to its destination, validated as a FASTQ as it arrives."""
    base = _upload_session_dir(op.id, token)
    if not (base / "fastq_pass").is_dir():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    def reserve() -> int:
        with _user_upload_lock(op.id):
            quota = _session_quota(op.id, base)
            if quota is None:
                # started before the quota was recorded: walked, as it was. The quota left
                # outside this session: the walk counts the session's own files, and the
                # reserve subtracts the session's byte counter.
                quota = settings.user_quota_remaining(op.id) + _dir_size(base)
            return _reserve_for_request(request, base, MAX_RUN_BYTES, quota_remaining=quota)
    granted = await anyio.to_thread.run_sync(reserve)
    if granted < 0:
        raise HTTPException(
            status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
            f"upload paused - the server is at its {_MAX_DISK_PCT}% storage limit, this run "
            f"hit the {MAX_RUN_BYTES // 1024**3} GB cap, or your storage quota is used up.")
    return await _receive_fastq(request, base, granted, MAX_UPLOAD_FILES)


# -- more reads for a finished sample (#19): a second flow cell, or a top-up -----------------
# They go into the sample's own folder of the run's upload, beside the first reads (or alone,
# when those were already removed), and the sample runs again on all of them.
_BATCH_RE = re.compile(r"^[A-Za-z0-9]{4,16}$")


def _add_reads_target(db: Session, sample_id: int, op) -> tuple[models.Sample, Path]:
    """The sample reads can be added to, and its upload's folder; or an HTTP error."""
    s = _owned_sample(db, sample_id, op, manage=True)
    if s.run.is_archived:
        raise HTTPException(status.HTTP_409_CONFLICT, "This run is archived (read-only).")
    if s.job is not None and s.job.status in (models.JOB_QUEUED, models.JOB_RUNNING):
        raise HTTPException(status.HTTP_409_CONFLICT,
                            "This sample is running: add reads once it has finished.")
    root = services._upload_session_root(s.run.raw_path, s.run.owner_id)
    if root is None:
        raise HTTPException(status.HTTP_409_CONFLICT,
                            "This run's reads are a folder on the server, not an upload: add "
                            "the new reads to that folder and re-run the sample.")
    return s, root


def _reads_now(raw: Path) -> tuple[int, int]:
    """(files, bytes) of reads a sample's folder holds."""
    try:
        files = [f for f in raw.iterdir() if f.is_file() and _READS_RE.search(f.name)]
    except OSError:
        return 0, 0
    return len(files), sum(f.stat().st_size for f in files)


@app.get("/samples/{sample_id}/add-reads", response_class=HTMLResponse)
def add_reads_page(sample_id: int, request: Request, op=Depends(auth.current_user),
                   db: Session = Depends(get_session)):
    s, _root = _add_reads_target(db, sample_id, op)
    n, size = _reads_now(Path(s.run.raw_path) / s.barcode)
    return templates.TemplateResponse(request, "add_reads.html", {
        "user": op, "s": s, "run": s.run, "n_files": n, "n_bytes": size,
        "limits": _upload_limits(op), "batch": secrets.token_hex(4)})


@app.post("/samples/{sample_id}/add-reads/file")
async def add_reads_file(sample_id: int, request: Request, batch: str = "",
                         op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """One file of the reads added to a sample, named for this batch (so a retried file
    replaces its own copy and never one of the sample's first reads)."""
    _refuse_during_redeploy()
    if not _BATCH_RE.match(batch or ""):
        raise HTTPException(status.HTTP_400_BAD_REQUEST, "bad batch")
    s, root = _add_reads_target(db, sample_id, op)
    into = Path(s.run.raw_path) / s.barcode
    uid = op.id

    def reserve() -> int:
        into.mkdir(parents=True, exist_ok=True)
        with _user_upload_lock(uid):
            return _reserve_for_request(request, root, MAX_RUN_BYTES,
                                        quota_remaining=settings.user_quota_remaining(uid))
    granted = await anyio.to_thread.run_sync(reserve)
    if granted < 0:
        raise HTTPException(
            status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
            f"upload paused - the server is at its {_MAX_DISK_PCT}% storage limit, this run "
            f"hit the {MAX_RUN_BYTES // 1024**3} GB cap, or your storage quota is used up.")
    return await _receive_fastq(request, root, granted, MAX_UPLOAD_FILES, into=into,
                                prefix=f"added-{batch}-")


@app.post("/samples/{sample_id}/add-reads/done")
def add_reads_done(sample_id: int, op=Depends(auth.current_user),
                   db: Session = Depends(get_session)):
    """The reads are in: run the sample again on all of them."""
    s, root = _add_reads_target(db, sample_id, op)
    services.remove_parts(root)        # left by a file cut off mid-way
    if not _reads_now(Path(s.run.raw_path) / s.barcode)[0]:
        return JSONResponse({"ok": False, "error": "no reads were added"}, status_code=400)
    if not jobs.queue_available():
        return JSONResponse({"ok": False, "error": "job queue (Redis) not reachable"},
                            status_code=503)
    try:
        services.requeue_samples(db, s.run_id, [s.id])
    except ValueError as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)
    log.info("sample %s: reads added, re-queued", s.id)
    return JSONResponse({"ok": True, "url": f"/runs/{s.run_id}"})


@app.post("/runs/upload/{token}/sheet")
async def upload_run_sheet(token: str, request: Request, op=Depends(auth.current_user)):
    """Optional: attach a sample sheet to the upload session. Must be a .csv, capped in size so
    an oversized ".csv" can't fill the disk; read only after the session check."""
    base = _upload_session_dir(op.id, token)
    if not base.is_dir():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    if _storage_full():
        raise HTTPException(
            status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
            f"upload paused - the server is at its {_MAX_DISK_PCT}% storage limit")
    return await _receive_sheet(request, base)


async def _receive_sheet(request: Request, base: Path) -> JSONResponse:
    """The session's sample sheet, read as it lands (shared by both upload paths)."""
    declared = _declared_length(request)
    if declared is not None and declared > _MAX_SHEET_BYTES + 64 * 1024:
        raise HTTPException(status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
                            "the sample sheet is too large")
    wrong_type = []

    def open_sink(fields: dict, filename: str):
        if not (filename or "").lower().endswith(".csv"):
            wrong_type.append(filename)
            return None
        return _UploadSink(base / "sample_sheet.csv", max_bytes=_MAX_SHEET_BYTES)

    try:
        sink = await _receive_upload(request, open_sink)
    except _UploadRejected as exc:
        raise HTTPException(exc.status_code, exc.detail)
    if wrong_type or sink is None:
        raise HTTPException(status.HTTP_400_BAD_REQUEST, "sample sheet must be a .csv file")
    # Read it now, before any reads are sent: a typo found at finalize used to cost the
    # whole upload. (Whether its barcodes match the folders is only known at finalize.)
    try:
        rows = services._read_sheet(base / "sample_sheet.csv")
    except ValueError as exc:
        (base / "sample_sheet.csv").unlink(missing_ok=True)
        raise HTTPException(status.HTTP_400_BAD_REQUEST, str(exc))
    if not rows:
        (base / "sample_sheet.csv").unlink(missing_ok=True)
        raise HTTPException(status.HTTP_400_BAD_REQUEST,
                            "sample sheet: no rows with a barcode were found (it needs a "
                            "barcode column)")
    return JSONResponse({"ok": True, "samples": len(rows)})


# --------------------------------------------------------------------------- #
# designs uploaded with a run (New run / the no-login upload): kept in the session's
# references/ folder until finalize makes them the run's reference set
# --------------------------------------------------------------------------- #
_DESIGN_SUFFIXES = (".fasta", ".fa", ".fna", ".fas", ".fsa", ".gb", ".gbk", ".genbank", ".gbff",
                    ".txt")
_DESIGNS_DIR = "references"
_MAX_ANON_DESIGN_BYTES = 4 * 1024**2     # a no-login run's designs, all files together


def _session_designs(base: Path) -> list[Path]:
    d = base / _DESIGNS_DIR
    if not d.is_dir():
        return []
    return [p for p in sorted(d.iterdir()) if p.is_file() and not p.name.startswith(".")]


def _session_design_texts(base: Path) -> list[str]:
    return [p.read_text(encoding="utf-8", errors="replace") for p in _session_designs(base)]


async def _receive_design(request: Request, base: Path, max_total: int) -> JSONResponse:
    """One design file (FASTA or GenBank, any number of records) into the session. It is
    read as it lands, with the files before it, so a file that isn't a design, or a set of
    more than a reference set can hold, is refused before any reads are uploaded. A resend
    of the same file replaces it."""
    import hashlib
    refdir = base / _DESIGNS_DIR
    refdir.mkdir(exist_ok=True)
    used = sum(p.stat().st_size for p in _session_designs(base))
    left = max_total - used
    declared = _declared_length(request)
    if left <= 0 or (declared is not None and declared > left + 64 * 1024):
        raise HTTPException(status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
                            f"the designs are over {max_total // 1024**2} MB together; upload "
                            "just the plasmids' sequences")
    names: list[str] = []

    def open_sink(fields: dict, filename: str):
        name = Path(filename or "").name
        names.append(name)
        if not name.lower().endswith(_DESIGN_SUFFIXES):
            return None
        key = hashlib.sha1(name.encode("utf-8", "replace")).hexdigest()[:8]
        return _UploadSink(refdir / f"{references_mod._safe(name)[:80]}-{key}", max_bytes=left)

    try:
        sink = await _receive_upload(request, open_sink)
    except _UploadRejected as exc:
        raise HTTPException(exc.status_code, exc.detail)
    shown = names[0] if names else "the file"
    if sink is None:
        raise HTTPException(status.HTTP_400_BAD_REQUEST,
                            f"{shown}: a design must be a FASTA (.fasta, .fa, .fna) or GenBank "
                            "(.gb, .gbk) file")
    try:
        # the files before it were read as they arrived: count theirs (cheap), parse this one
        counts = [references_mod.count_records(t, references_mod.MAX_REF_RECORDS)
                  for t in _session_design_texts(base)]
        if sum(counts) > references_mod.MAX_REF_RECORDS:
            raise ValueError(f"the designs hold more than {references_mod.MAX_REF_RECORDS} "
                             "sequences, the most a run can be checked against")
        text = sink.dest.read_text(encoding="utf-8", errors="replace")
        if not references_mod.read_texts([text], shown):
            raise ValueError("it holds no sequence")
        n = sum(counts)
    except ValueError as exc:
        sink.dest.unlink(missing_ok=True)
        raise HTTPException(status.HTTP_400_BAD_REQUEST,
                            f"{shown} couldn't be read as a design: {exc}")
    return JSONResponse({"ok": True, "designs": n})


def _session_reference_set(db: Session, base: Path, owner_id: int, name: str,
                           problems: list | None = None, *, reuse: bool = False):
    """The session's designs as a reference set owned by *owner_id* (None when it has none).
    A set that can't be made (the owner's set limit, a file gone bad) leaves the run without
    references, to add on the configure screen: the reads are never thrown away for it. Why
    is added to *problems*, for the configure screen to say. With *reuse*, the owner's set
    already holding exactly these designs is used instead (marked ``pv_reused``, so a failed
    registration doesn't delete it)."""
    texts = _session_design_texts(base)
    if not texts:
        return None
    try:
        if reuse:
            same = references_mod.identical_set(db, owner_id, texts)
            if same is not None:
                same.pv_reused = True
                return same
        if (db.query(models.ReferenceSet).filter(models.ReferenceSet.owner_id == owner_id)
                .count() >= references_mod.MAX_REF_SETS_PER_USER):
            raise ValueError(f"your account already keeps {references_mod.MAX_REF_SETS_PER_USER} "
                             "reference sets, the most it can; delete one on the References "
                             "page, then add them here")
        return references_mod.create_set(
            db, owner_id, references_mod.unique_set_name(db, owner_id, name),
            "uploaded with a run", texts)
    except ValueError as exc:
        db.rollback()
        log.warning("designs uploaded with a run could not be kept: %s", exc)
        if problems is not None:
            problems.append(f"The references couldn't be kept: {exc}")
        return None


@app.post("/runs/upload/{token}/references")
async def upload_run_references(token: str, request: Request, op=Depends(auth.current_user)):
    """Optional: one design file for the run's samples to be checked against."""
    base = _upload_session_dir(op.id, token)
    if not (base / "fastq_pass").is_dir():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    if _storage_full():
        raise HTTPException(status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
                            f"upload paused - the server is at its {_MAX_DISK_PCT}% storage limit")
    return await _receive_design(
        request, base,
        min(references_mod.MAX_REF_SET_BYTES, max(0, settings.user_quota_remaining(op.id))))


def _is_run_upload(db: Session, base: Path) -> bool:
    """True once the upload session has become a run."""
    return db.scalar(select(models.Run.id).where(models.Run.raw_path.in_(
        [str(base), str(base / "fastq_pass")]))) is not None


@app.get("/runs/upload/{token}/status")
def upload_status(token: str, op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """The files an unfinished upload holds, so a paused upload sends only the rest (404 once
    it is gone or has become a run)."""
    base = _upload_session_dir(op.id, token)
    if not (base / "fastq_pass").is_dir() or _is_run_upload(db, base):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    return _upload_status(base)


@app.post("/runs/upload/{token}/cancel")
def cancel_upload(token: str, op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Drop an unfinished upload, which the page does when a file is refused or the user
    discards a paused upload, so its bytes stop counting against the quota. A session that
    became a run is refused (409)."""
    import shutil
    base = _upload_session_dir(op.id, token)
    if not base.is_dir():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    if _is_run_upload(db, base):
        raise HTTPException(status.HTTP_409_CONFLICT, "this upload is already a run")
    shutil.rmtree(base, ignore_errors=True)
    usage.record(db, usage.UPLOAD_CANCELLED, signed_in=True)
    return JSONResponse({"ok": True})


@app.post("/runs/upload/{token}/finalize")
def finalize_upload(token: str, op=Depends(auth.current_user),
                    name: str = Form(""), db: Session = Depends(get_session)):
    """Register the uploaded folder as a run owned by this user. A refused upload is removed:
    the page starts a fresh one, and the dead session counted against the quota for 6 hours."""
    import shutil
    base = _upload_session_dir(op.id, token)
    if not base.is_dir():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "upload session not found")
    services.remove_parts(base)        # left by a file cut off when its worker stopped
    problem = _flat_sample_problem(base) or _bam_problem(base)
    if problem:
        shutil.rmtree(base, ignore_errors=True)
        return JSONResponse({"ok": False, "error": problem}, status_code=400)
    if not _present_fastq_dirs(base):
        shutil.rmtree(base, ignore_errors=True)
        return JSONResponse({"ok": False, "error": "no FASTQ reads were uploaded"},
                            status_code=400)
    sheet = base / "sample_sheet.csv"
    ref_problems: list[str] = []
    rs = _session_reference_set(db, base, op.id,
                                f"{(name or '').strip() or 'Run'} designs", ref_problems,
                                reuse=True)
    try:
        run, n = services.register_run(
            db, name=name, raw_path=str(base),
            sample_sheet=str(sheet) if sheet.exists() else None, owner=op, ref_set=rs,
        )
    except (FileNotFoundError, ValueError) as exc:
        if rs is not None and not getattr(rs, "pv_reused", False):
            references_mod.delete_set(db, rs.id)
        # The reads are there: a sheet that names none of the barcodes, or a bad cell, is
        # fixed by replacing the sheet, so the upload is kept (it goes with the 6-hour sweep
        # of unfinished uploads if it's abandoned) and the page offers to.
        return JSONResponse({"ok": False, "error": str(exc), "keep": True}, status_code=400)
    log.info("registered uploaded run %s (%s) with %d sample(s)", run.id, run.name, n)
    if ref_problems:
        (base / ".reference_problem").write_text(ref_problems[0], encoding="utf-8")
    return JSONResponse({"ok": True, "run_id": run.id})


@app.post("/runs/example")
def create_example_run(op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Generate a run from the bundled example data (one real ONT plasmid barcode). The
    example is COPIED into a fresh upload session, so it behaves exactly like a normal
    upload - draft → configure → submit, raw removed after the run - and the bundled copy
    is never touched."""
    import shutil
    src = _HERE / "example_data" / "fastq_pass"
    if not src.is_dir():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "example data isn't bundled with this install")
    settings.ensure_user_dirs(op.id)
    base = settings.user_uploads_dir(op.id) / f"session-{uuid.uuid4().hex}"
    (base / "fastq_pass").mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, base / "fastq_pass", dirs_exist_ok=True)
    try:
        run, _n = services.register_run(db, name="Example plasmid run", raw_path=str(base),
                                        sample_sheet=None, owner=op)
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status.HTTP_400_BAD_REQUEST, str(exc))
    log.info("example run %s created for uid %s", run.id, op.id)
    return RedirectResponse(f"/runs/{run.id}", status_code=302)


@app.get("/runs/{run_id}", response_class=HTMLResponse)
def run_detail(run_id: int, request: Request, op=Depends(auth.current_user), db: Session = Depends(get_session)):
    run = _owned_run(db, run_id, op)
    return templates.TemplateResponse(
        request, "run_detail.html", _run_detail_context(op, db, run))


def _compare_pair(db: Session, run_id: int, a: int, b: int, op, fixed: int):
    """The two samples of one run to compare (#25), A first: the better verdict, unless the
    page's Swap fixed the order. 404 unless both are samples of a run *op* may see."""
    run = _owned_run(db, run_id, op)
    if a == b or len(set(_scope_to_run(run, [a, b]))) != 2:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return _ordered(db.get(models.Sample, a), db.get(models.Sample, b), fixed)


def _compare_any(db: Session, a: int, b: int, op, fixed: int):
    """Any two samples *op* may see, of one run or of two: each sample's own run is checked
    (_owned_sample), so a comparison never shows a sample of a run they can't open."""
    if a == b:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return _ordered(_owned_sample(db, a, op), _owned_sample(db, b, op), fixed)


def _ordered(sa, sb, fixed: int):
    return (sa, sb) if fixed else compare_mod.order(sa, sb)


def _compare_view(request: Request, op, sa, sb, *, public: bool = False):
    """The Compare page; *public* for its share link (#41): no run links, and its downloads
    through the same link."""
    result, error = None, None
    try:
        result = compare_mod.compare(sa, sb)
    except compare_mod.NotComparable as exc:
        error = str(exc)
    maps = ([compare_mod.svg(result["map_a"], result["a"]["name"]),
             compare_mod.svg(result["map_b"], result["b"]["name"])]
            if result and result["same_plasmid"] else [])
    runs = [] if public else ([sa.run] if sa.run_id == sb.run_id else [sa.run, sb.run])
    shared = f"/r/compare/{sa.public_id}/{sb.public_id}" if sa.public_id and sb.public_id else None
    query = f"a={sa.id}&b={sb.id}&fixed=1"
    return templates.TemplateResponse(request, "compare.html", {
        "user": op, "runs": runs, "sa": sa, "sb": sb, "result": result, "error": error,
        "maps": maps, "public": public,
        "legend": (compare_mod.legend(result["map_a"], result["map_b"]) if maps else []),
        "tsv_url": f"{shared}/differences.tsv" if public else f"/compare.tsv?{query}",
        "fasta_url": f"{shared}/sequences.fasta" if public else f"/compare.fasta?{query}",
        "share": None if public else shared,
        "swap": (f"/r/compare/{sb.public_id}/{sa.public_id}" if public
                 else f"/compare?a={sb.id}&b={sa.id}&fixed=1")})


@app.get("/runs/{run_id}/compare", response_class=HTMLResponse)
def compare_page(run_id: int, request: Request, a: int, b: int, fixed: int = 0,
                 op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Two clones of the run side by side (compare.py)."""
    sa, sb = _compare_pair(db, run_id, a, b, op, fixed)
    return _compare_view(request, op, sa, sb)


@app.get("/compare", response_class=HTMLResponse)
def compare_any_page(request: Request, a: int, b: int, fixed: int = 0,
                     op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Two clones side by side, of one run or of two (the Compare banner)."""
    sa, sb = _compare_any(db, a, b, op, fixed)
    return _compare_view(request, op, sa, sb)


def _compare_tsv(sa, sb):
    try:
        result = compare_mod.compare(sa, sb)
    except compare_mod.NotComparable as exc:
        raise HTTPException(status.HTTP_404_NOT_FOUND, str(exc))
    name = _safe_filename(f"{result['a']['name']}_vs_{result['b']['name']}")
    return Response(compare_mod.tsv(result), media_type="text/tab-separated-values",
                    headers={"Content-Disposition": _attachment(f"{name}.differences.tsv")})


def _compare_fasta(sa, sb):
    out = []
    for s in (sa, sb):
        asm = references_mod.assembly_path(s)
        seq = references_mod.load_seq(asm).upper() if asm else ""
        if not seq:
            raise HTTPException(status.HTTP_404_NOT_FOUND, "no delivered sequence")
        name = re.sub(r"\s+", "_", s.alias or s.barcode)
        out.append(f">{name}\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)))
    fname = _safe_filename(f"{sa.alias or sa.barcode}_and_{sb.alias or sb.barcode}")
    return Response("\n".join(out) + "\n", media_type="text/plain",
                    headers={"Content-Disposition": _attachment(f"{fname}.fasta")})


@app.get("/runs/{run_id}/design-clones", response_class=HTMLResponse)
def design_clones_page(run_id: int, request: Request, design: str,
                       op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Every clone of the run checked against one design, side by side (compare.py)."""
    run = _owned_run(db, run_id, op)
    m = compare_mod.design_clones(list(run.samples), design)
    if not m["clones"] and not m["skipped"]:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "no finished sample of this run was "
                            "checked against that design")
    return templates.TemplateResponse(request, "design_clones.html", {
        "user": op, "run": run, "m": m, "design": design})


@app.get("/runs/{run_id}/design-clones.tsv")
def design_clones_tsv(run_id: int, design: str, op=Depends(auth.current_user),
                      db: Session = Depends(get_session)):
    run = _owned_run(db, run_id, op)
    m = compare_mod.design_clones(list(run.samples), design)
    if not m["clones"]:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return Response(compare_mod.design_tsv(m), media_type="text/tab-separated-values",
                    headers={"Content-Disposition": _attachment(
                        f"{_safe_filename(run.name)}_{_safe_filename(design)}_clones.tsv")})


def _lineup_or_404(db: Session, run_id: int, op, kind: str, set_name: str):
    run = _owned_run(db, run_id, op)
    if kind not in lineups_mod.KINDS:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return run, lineups_mod.lineup(run, kind, set_name if kind == "insert" else "",
                                   _deliverables_dir)


def _lineup_group(m: dict, group: int) -> dict:
    if not 1 <= group <= len(m["groups"]):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "no such group")
    return m["groups"][group - 1]


@app.get("/runs/{run_id}/lineup", response_class=HTMLResponse)
def lineup_page(run_id: int, request: Request, kind: str = "insert", set: str = "",
                group: int = 1, op=Depends(auth.current_user),
                db: Session = Depends(get_session)):
    """Samples of the run that are versions of one sequence, with no design: where they
    differ (lineups.py)."""
    run, m = _lineup_or_404(db, run_id, op, kind, set)
    g = m["groups"][group - 1] if 1 <= group <= len(m["groups"]) else None
    if m["groups"] and g is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "no such group")
    return templates.TemplateResponse(request, "lineup.html", {
        "user": op, "run": run, "m": m, "g": g, "group": group, "kind": kind,
        "set": m["set"]})


@app.get("/runs/{run_id}/lineup.fasta")
def lineup_fasta(run_id: int, kind: str = "insert", set: str = "", group: int = 1,
                 op=Depends(auth.current_user), db: Session = Depends(get_session)):
    run, m = _lineup_or_404(db, run_id, op, kind, set)
    g = _lineup_group(m, group)
    name = _safe_filename(f"{run.name}_{kind}{'_' + m['set'] if m['set'] else ''}_{group}")
    return Response(lineups_mod.fasta(g), media_type="text/plain",
                    headers={"Content-Disposition": _attachment(f"{name}.msa.fasta")})


@app.get("/runs/{run_id}/lineup.tsv")
def lineup_tsv(run_id: int, kind: str = "insert", set: str = "",
               op=Depends(auth.current_user), db: Session = Depends(get_session)):
    run, m = _lineup_or_404(db, run_id, op, kind, set)
    name = _safe_filename(f"{run.name}_{kind}{'_' + m['set'] if m['set'] else ''}_lineup")
    return Response(lineups_mod.tsv(m), media_type="text/tab-separated-values",
                    headers={"Content-Disposition": _attachment(f"{name}.tsv")})


@app.get("/runs/{run_id}/compare.tsv")
def compare_tsv(run_id: int, a: int, b: int, fixed: int = 0,
                op=Depends(auth.current_user), db: Session = Depends(get_session)):
    return _compare_tsv(*_compare_pair(db, run_id, a, b, op, fixed))


@app.get("/runs/{run_id}/compare.fasta")
def compare_fasta(run_id: int, a: int, b: int, fixed: int = 0,
                  op=Depends(auth.current_user), db: Session = Depends(get_session)):
    return _compare_fasta(*_compare_pair(db, run_id, a, b, op, fixed))


@app.get("/compare.tsv")
def compare_any_tsv(a: int, b: int, fixed: int = 0,
                    op=Depends(auth.current_user), db: Session = Depends(get_session)):
    return _compare_tsv(*_compare_any(db, a, b, op, fixed))


@app.get("/compare.fasta")
def compare_any_fasta(a: int, b: int, fixed: int = 0,
                      op=Depends(auth.current_user), db: Session = Depends(get_session)):
    return _compare_fasta(*_compare_any(db, a, b, op, fixed))


@app.post("/runs/{run_id}/submit")
def submit_run_route(run_id: int, request: Request, op=Depends(auth.current_user),
                     return_to: str = Form(""), crosscheck: str = Form(""),
                     auto_validate: str = Form(""), notify: str = Form(""),
                     keep_results: str = Form(""), reads_asap: str = Form(""),
                     db: Session = Depends(get_session)):
    """Submit a draft run from the configure screen: mark submitted + queue all samples."""
    run = _owned_run(db, run_id, op)
    if run.submitted:
        return RedirectResponse(f"/runs/{run_id}", status_code=302)
    if keep_results.strip() or reads_asap:            # the configure screen's retention choice
        try:
            services.set_retention(db, run, results_days=_keep_value(keep_results),
                                   reads_asap=bool(reads_asap), actor=op)
        except ValueError as exc:
            return _run_detail_error(request, op, db, run_id, str(exc))
    run.crosscheck = bool(crosscheck)     # the configure screen's checkbox (unticked: not sent)
    run.auto_validate = bool(auto_validate)   # likewise, shown when the run has references
    run.notify_email = op.email if (notify and mail.enabled()) else None    # "Email me"
    db.commit()
    try:
        n = services.submit_run(db, run_id)
    except ValueError as exc:
        return _run_detail_error(request, op, db, run_id, str(exc))
    log.info("run %s submitted - queued %d sample(s)", run_id, n)
    return RedirectResponse(f"/runs/{run_id}", status_code=302)


@app.post("/runs/{run_id}/notify")
def run_notify_route(run_id: int, on: str = Form(""), op=Depends(auth.current_user),
                     db: Session = Depends(get_session)):
    """Email me (this user) when the run finishes and before its results are deleted, or
    stop (mail.py)."""
    run = _owned_run(db, run_id, op)
    run.notify_email = op.email if (on and mail.enabled()) else None
    db.commit()
    return RedirectResponse(f"/runs/{run_id}", status_code=303)


@app.post("/runs/{run_id}/discard")
def discard_run_route(run_id: int, op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Discard a draft run (operator left the configure screen). Deletes the run + its raw
    upload. A submitted run is never discarded this way. Called via sendBeacon on unload, so
    it returns 204 and never redirects."""
    run = db.get(models.Run, run_id)
    if run is not None and not run.is_archived and not run.submitted \
            and (op.is_superuser or run.owner_id == op.id):
        services.delete_run(db, run_id)
        log.info("discarded draft run %s", run_id)
    return Response(status_code=204)


@app.get("/api/jobs")
def api_jobs(runs: str = "", op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """The console poll. ``runs`` (comma-separated ids: the runs on the page) limits the rows
    to those runs; without it every run is sent. The summary line always covers every
    submitted run the user can see, from the jobs alone (it used to need a full row for
    every sample the user had ever run, every 1.5 s)."""
    wanted = [int(x) for x in runs.split(",")[:200] if x.strip().isdigit()] if runs else None
    q = (select(models.Sample).join(models.Run).where(models.Run.is_archived.is_(False))
         # eager-load what every row reads: otherwise each sample costs 2-3 more queries
         .options(selectinload(models.Sample.job), joinedload(models.Sample.client),
                  joinedload(models.Sample.run).selectinload(models.Run.samples)
                  .selectinload(models.Sample.job)))
    if not op.is_superuser:          # a user's console: their own samples and their labs'
        q = q.where(labs_mod.visible(models.Run.owner_id, models.Run.lab_id, db, op))
    if wanted is not None:
        q = q.where(models.Run.id.in_(wanted))
    samples = db.scalars(q).unique().all()
    positions = jobs.queue_positions()
    expiry: dict[int, tuple] = {}
    for s in samples:                                   # once per RUN, not once per sample
        if s.run_id not in expiry:
            expiry[s.run_id] = (_run_expiry_iso(s.run), _input_expiry_iso(s.run))
    rows = [_job_row(s, positions, expiry.get(s.run_id), full_error=op.is_superuser)
            for s in samples]
    # the summary: status and timings of every submitted run's samples, one query
    jq = (select(models.Job.status, models.Job.started_at, models.Job.finished_at)
          .select_from(models.Sample).join(models.Run)
          .outerjoin(models.Job, models.Job.sample_id == models.Sample.id)
          .where(models.Run.is_archived.is_(False), models.Run.submitted.is_(True)))
    if not op.is_superuser:
        jq = jq.where(labs_mod.visible(models.Run.owner_id, models.Run.lab_id, db, op))
    every = []
    for st, started, finished in db.execute(jq).all():
        st = st or models.JOB_PENDING
        elapsed = (_elapsed(started, None) if st == models.JOB_RUNNING else
                   _elapsed(started, finished) if st == models.JOB_DONE else None)
        every.append({"status": st, "elapsed": elapsed})
    eta = _augment_eta(every, settings.resources.pipeline_workers, fill=rows)
    summary = {
        "total": len(every),
        "running": sum(1 for r in every if r["status"] == models.JOB_RUNNING),
        "pending": sum(1 for r in every if r["status"] in (models.JOB_PENDING, models.JOB_QUEUED)),
        "done": sum(1 for r in every if r["status"] in (models.JOB_DONE, models.JOB_ERROR)),
        "pipeline_workers": settings.resources.pipeline_workers,
        **eta,
    }
    return JSONResponse({"rows": rows, "summary": summary})


def _system_usage() -> dict:
    """Best-effort host CPU / RAM / storage usage - no extra deps (Linux ``/proc`` +
    ``os.getloadavg`` + ``shutil.disk_usage``). Any field the platform can't provide is
    returned as None so the UI just shows a dash."""
    import shutil
    out: dict = {"cpu": None, "ram": None, "storage": None}
    try:
        load1, load5, load15 = os.getloadavg()
        cores = os.cpu_count() or 1
        out["cpu"] = {"load1": round(load1, 2), "load5": round(load5, 2),
                      "load15": round(load15, 2), "cores": cores,
                      "pct": max(0, min(100, round(load1 / cores * 100)))}
    except (OSError, AttributeError):
        pass
    try:
        info: dict = {}
        with open("/proc/meminfo", encoding="utf-8") as fh:
            for line in fh:
                k, _, v = line.partition(":")
                info[k.strip()] = int(v.strip().split()[0]) * 1024   # kB → bytes
        total = info.get("MemTotal", 0)
        avail = info.get("MemAvailable", info.get("MemFree", 0))
        if total:
            out["ram"] = {"total": total, "used": total - avail, "avail": avail,
                          "pct": round((total - avail) / total * 100)}
    except (OSError, ValueError, IndexError):
        pass
    try:
        du = shutil.disk_usage(settings.data_dir)
        out["storage"] = {"total": du.total, "used": du.used, "free": du.free,
                          "pct": round(du.used / du.total * 100) if du.total else 0}
    except OSError:
        pass
    return out


def _fmt_bytes(n) -> str:
    n = float(n or 0)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} PB"


def _user_stats(db: Session) -> list[dict]:
    """Per-user usage + activity for the admin Workers page (storage used, runs, stored
    samples, last login/IP). Infrequent admin view, so per-user queries are fine."""
    # Counts come from two grouped queries rather than loading every run and sample of every
    # user (which was ~1.7 s at 20 users before any storage walk).
    run_counts = dict(db.execute(
        select(models.Run.owner_id, func.count())
        .where(models.Run.submitted.is_(True), models.Run.is_archived.is_(False))
        .group_by(models.Run.owner_id)).all())
    sample_counts: dict = {}
    stored_counts: dict = {}
    for owner_id, status, n in db.execute(
            select(models.Run.owner_id, models.Job.status, func.count())
            .select_from(models.Sample)
            .join(models.Run, models.Run.id == models.Sample.run_id)
            .outerjoin(models.Job, models.Job.sample_id == models.Sample.id)
            .group_by(models.Run.owner_id, models.Job.status)).all():
        sample_counts[owner_id] = sample_counts.get(owner_id, 0) + n
        if status == models.JOB_DONE:
            stored_counts[owner_id] = stored_counts.get(owner_id, 0) + n

    out: list[dict] = []
    for u in db.scalars(select(models.User).order_by(models.User.email)).all():
        out.append({
            "id": u.id, "email": u.email, "is_superuser": u.is_superuser, "banned": u.banned,
            "api_enabled": bool(u.api_enabled),
            "last_login": u.last_login, "last_ip": u.last_ip, "created_at": u.created_at,
            "runs": run_counts.get(u.id, 0),
            "samples": sample_counts.get(u.id, 0),
            "stored": stored_counts.get(u.id, 0),
            "storage": _fmt_bytes(settings.user_usage_bytes(u.id)),
        })
    return out


@app.get("/logs", response_class=HTMLResponse)
def logs_page(request: Request, op=Depends(auth.require_superuser),
              db: Session = Depends(get_session)):
    return templates.TemplateResponse(
        request, "logs.html",
        {"user": op, "resources": settings.resources, "users": _user_stats(db),
         "throttles": auth.list_login_throttles(),
         "my_ip": _anon_client_key(_client_ip(request)),
         "deploy": redeploy.status(), "version": __version__,
         "error_counts": errorlog.counts(db)},
    )


@app.get("/admin/errors", response_class=HTMLResponse)
def admin_errors(request: Request, show: str = "all", op=Depends(auth.require_superuser),
                 db: Session = Depends(get_session)):
    """The error log: ERRORs the website and the workers logged (errorlog.py), and the
    samples whose pipeline job failed, newest first, over the last errorlog.KEEP_DAYS."""
    if show not in ("all", "app", "samples"):
        show = "all"
    rows = []
    if show in ("all", "app"):
        rows += errorlog.app_errors(db)
    if show in ("all", "samples"):
        rows += errorlog.failed_samples(db)
    epoch = dt.datetime.min.replace(tzinfo=dt.timezone.utc)
    rows.sort(key=lambda r: r["at"] or epoch, reverse=True)
    return templates.TemplateResponse(
        request, "admin_errors.html",
        {"user": op, "rows": rows, "show": show, "keep_days": errorlog.KEEP_DAYS,
         "day": errorlog.counts(db)})


@app.post("/admin/redeploy")
def admin_redeploy(op=Depends(auth.require_superuser)):
    """Ask the server to run scripts/redeploy.sh (redeploy.py): the website only leaves a
    request; a root-owned systemd unit runs the redeploy."""
    if redeploy.request(op.email):
        log.warning("admin %s asked for a redeploy from the Workers page", op.email)
    return RedirectResponse("/logs#deploy", status_code=302)


@app.post("/admin/redeploy/cancel")
def admin_redeploy_cancel(op=Depends(auth.require_superuser)):
    if redeploy.cancel():
        log.warning("admin %s withdrew the redeploy request", op.email)
    return RedirectResponse("/logs#deploy", status_code=302)


@app.get("/api/redeploy")
def api_redeploy(op=Depends(auth.require_superuser)):
    return JSONResponse(redeploy.api_view(redeploy.status()))


def _usage_period(since: str, until: str) -> tuple[str | None, str | None]:
    try:
        return usage.check_day(since), usage.check_day(until)
    except ValueError:
        raise HTTPException(status.HTTP_400_BAD_REQUEST, "dates are YYYY-MM-DD")


@app.get("/admin/usage", response_class=HTMLResponse)
def admin_usage(request: Request, since: str = "", until: str = "",
                op=Depends(auth.require_superuser), db: Session = Depends(get_session)):
    """What the portal has done, per day, from the usage events (usage.py), which outlast
    the runs."""
    first, last = _usage_period(since, until)
    return templates.TemplateResponse(
        request, "admin_usage.html",
        {"user": op, "since": first or "", "until": last or "", "columns": usage.COLUMNS,
         "rows": list(reversed(usage.daily(db, first, last))),
         "summary": usage.summary(db, first, last)},
    )


@app.get("/admin/usage.csv")
def admin_usage_csv(since: str = "", until: str = "", op=Depends(auth.require_superuser),
                    db: Session = Depends(get_session)):
    first, last = _usage_period(since, until)
    name = f"plasvalidate_usage_{first or 'start'}_{last or 'today'}.csv"
    return Response(usage.daily_csv(usage.daily(db, first, last)), media_type="text/csv",
                    headers={"Content-Disposition": f'attachment; filename="{name}"'})


@app.post("/admin/login-throttles/reset")
def admin_reset_login_throttle(op=Depends(auth.require_superuser),
                               kind: str = Form(""), value: str = Form("")):
    """Clear a login lockout (failed-attempt throttle): one IP/account, or all of them.
    Lets an admin let a locked-out user (or themselves) back into the sign-in page."""
    if kind == "all":
        n = auth.clear_all_login_throttles()
        log.info("admin %s cleared ALL login lockouts (%d)", op.email, n)
    elif auth.clear_login_throttle(kind, value):
        log.info("admin %s reset login lockout %s:%s", op.email, kind, value)
    return RedirectResponse("/logs", status_code=302)


@app.post("/admin/users/{uid}/ban")
def admin_ban_user(uid: int, op=Depends(auth.require_superuser),
                   ban: str = Form(""), db: Session = Depends(get_session)):
    """Reversibly suspend (or restore) a user. Banned users can't sign in and their live
    session is dropped on their next request (see auth.current_user). Data is kept."""
    u = db.get(models.User, uid)
    if u is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "user not found")
    if u.id == op.id:
        raise HTTPException(status.HTTP_400_BAD_REQUEST, "you can't suspend your own account")
    u.banned = (ban == "1")
    if u.banned:
        auth.end_all_sessions(u)            # and every session it has ends now
    db.commit()
    log.info("admin %s %s user %s", op.email, "suspended" if u.banned else "restored", u.email)
    return RedirectResponse("/logs", status_code=302)


@app.get("/api/logs")
def api_logs(op=Depends(auth.require_superuser), db: Session = Depends(get_session)):
    # Resolve only the sample ids the queue actually mentions (typically < 100) instead of
    # loading every sample in the database on each 2 s poll.
    samples: dict[int, models.Sample] = {}

    def resolve(sid):
        if sid is None:
            return None
        if sid not in samples:
            samples[sid] = db.get(models.Sample, sid)
        s = samples.get(sid)
        return {
            "sample_id": sid,
            "alias": s.alias if s else None,
            "barcode": s.barcode if s else None,
            "run_id": s.run_id if s else None,
        }

    data = jobs.system_status(resolve)
    data["resources"] = settings.resources.as_dict()
    data["usage"] = _system_usage()
    return JSONResponse(data)


@app.post("/purge-queue")
def purge_queue(op=Depends(auth.require_superuser)):
    removed = jobs.purge_queue()
    log.info("purged queue: %s", removed)
    return RedirectResponse("/logs", status_code=302)


def _clients_for(db: Session, op) -> list:
    """The lab/client labels to offer this user. The client table is global (names are
    unique across the install), so listing all of it showed every other user's customer
    names in the datalist; scope it to the ones this user's own samples already use."""
    q = select(models.Client).order_by(models.Client.name)
    if not op.is_superuser:
        q = (q.join(models.Sample, models.Sample.client_id == models.Client.id)
              .join(models.Run, models.Run.id == models.Sample.run_id)
              .where(labs_mod.visible(models.Run.owner_id, models.Run.lab_id, db, op))
              .distinct())
    return db.scalars(q).all()


def _configs_for(db: Session, op) -> list:
    """The built-in configurations (Fast), then this user's configurations and their labs',
    seeding any starting presets on first sight and retiring the ones the portal no longer
    offers. Default is offered on its own, as no configuration."""
    configs_mod.ensure_builtin_configs(db, op.id)
    return configs_mod.builtin_configs(db) + configs_mod.list_configs(
        db, op.id, all_users=op.is_superuser, lab_ids=list(labs_mod.memberships(db, op.id)))


def _upload_reference_problem(run: models.Run) -> list[str]:
    """Why the references uploaded with a draft couldn't be kept (finalize writes it), while
    the draft has none: the configure screen says so instead of quietly dropping them."""
    if run.submitted or run.ref_set_id is not None:
        return []
    try:
        root = Path(run.raw_path)
        for folder in (root, root.parent):
            note = folder / ".reference_problem"
            if note.is_file():
                return [note.read_text(encoding="utf-8").strip()[:300]]
    except OSError:
        pass
    return []


def _run_detail_context(op, db: Session, run: models.Run, error: str | None = None) -> dict:
    """Full template context for run_detail.html, shared by the run view and the inline
    error render so the two can never drift. A key missing here renders as a 500 -- which is
    exactly how the raw-expiry error used to surface: the friendly error page itself failed to
    build (it was missing ``proc``), so the operator got an internal server error instead of
    the 'raw input has expired, upload again' message."""
    clients = _clients_for(db, op)
    return {
        "user": op, "run": run, "clients": clients,
        # a draft (unsubmitted) run renders as the configure screen: set sizes/configs,
        # apply-to-all, then Submit; leaving without submitting discards it.
        "configure": (not run.submitted and not run.is_archived),
        "configs": _configs_for(db, op),
        "proc": {run.id: _fmt_dur(_run_processing_seconds(run))},
        "expiry": {run.id: _run_expiry_iso(run)},
        "input_expiry": {run.id: _input_expiry_iso(run)},
        "error": error,
        # the run's designs: the saved sets it can use instead, and any sample sheet cell
        # naming a design the set doesn't hold
        "ref_sets": _sets_for(db, op, every=False),
        "ref_problems": (_upload_reference_problem(run) + services.sheet_reference_problems(run)
                         + services.sheet_column_notes(run)),
        # labs.py: where it is saved (its owner moves it), and whether this user may delete
        "my_labs": labs_mod.user_labs(db, op.id),
        "is_owner": op.is_superuser or run.owner_id == op.id,
        "can_manage": auth.owns_run(run, op, manage=True),
        "retention": _retention_box(db, run),
    }


def _run_detail_error(request: Request, op, db: Session, run_id: int, msg: str):
    run = db.get(models.Run, run_id)
    if run is None:
        return RedirectResponse("/dashboard", status_code=303)
    return templates.TemplateResponse(
        request, "run_detail.html", _run_detail_context(op, db, run, error=msg),
        status_code=status.HTTP_400_BAD_REQUEST,
    )


@app.post("/runs/{run_id}/run")
def run_batch(
    run_id: int,
    request: Request,
    op=Depends(auth.current_user),
    sample_ids: list[int] = Form(default=[]),
    run_all: str = Form(""),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    run = _owned_run(db, run_id, op)
    if run.is_archived:
        return _run_detail_error(request, op, db, run_id, "This run is archived (read-only).")
    if not services.run_has_raw(run):
        return _run_detail_error(request, op, db, run_id, _reads_gone_message(run))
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
    op=Depends(auth.current_user),
    sample_ids: list[int] = Form(default=[]),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    run = _owned_run(db, run_id, op)
    if not services.run_has_raw(run):
        return _run_detail_error(request, op, db, run_id, _reads_gone_message(run))
    try:
        n = services.requeue_samples(db, run_id, sample_ids)
    except ValueError as exc:
        return _run_detail_error(request, op, db, run_id, str(exc))
    log.info("run %s: requeued %d job(s)", run_id, n)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/clear")
def clear_batch(
    run_id: int,
    request: Request,
    op=Depends(auth.current_user),
    sample_ids: list[int] = Form(default=[]),
    return_to: str = Form(""),
    confirm: str = Form(""),
    db: Session = Depends(get_session),
):
    run = _owned_run(db, run_id, op, manage=True)
    # "Clear" resets the selected samples' RESULTS but keeps the samples (re-runnable from the
    # retained raw). Actual removal is handled by the input-expiry + spent-run reaper.
    ids = _scope_to_run(run, sample_ids)
    page = _confirmed(request, op, "clear", run, ids, confirm=confirm, return_to=return_to)
    if page is not None:
        return page
    n = services.clear_samples(db, run_id, ids, actor=op, audited=True)
    log.info("run %s: cleared results for %d sample(s)", run_id, n)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/delete-samples")
def delete_samples_batch(
    run_id: int,
    request: Request,
    op=Depends(auth.current_user),
    sample_ids: list[int] = Form(default=[]),
    return_to: str = Form(""),
    confirm: str = Form(""),
    db: Session = Depends(get_session),
):
    run = _owned_run(db, run_id, op, manage=True)
    ids = _scope_to_run(run, sample_ids)
    page = _confirmed(request, op, "samples", run, ids, confirm=confirm, return_to=return_to)
    if page is not None:
        return page
    n = services.delete_samples(db, run_id, ids, actor=op, audited=True)
    log.info("run %s: deleted %d sample(s)", run_id, n)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/delete")
def delete_run(run_id: int, request: Request, op=Depends(auth.current_user),
               confirm: str = Form(""), typed: str = Form(""),
               db: Session = Depends(get_session)):
    run = _owned_run(db, run_id, op, manage=True)
    page = _confirmed(request, op, "run", run, [], confirm=confirm, typed=typed)
    if page is not None:
        return page
    services.delete_run(db, run_id, actor=op, audited=True)
    log.info("deleted run %s", run_id)
    return RedirectResponse("/dashboard", status_code=302)




@app.post("/samples/{sample_id}/force-kill")
def force_kill_sample_route(sample_id: int, op=Depends(auth.current_user),
                            db: Session = Depends(get_session)):
    """Force-kill one sample's pipeline run (per barcode). AJAX - the console poll picks
    up the new status."""
    _owned_sample(db, sample_id, op)
    try:
        outcome = services.force_kill_sample(db, sample_id)
    except ValueError as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)
    log.info("sample %s: force-kill -> %s", sample_id, outcome)
    return JSONResponse({"ok": True, "outcome": outcome})


@app.post("/runs/{run_id}/bulk-assign")
def bulk_assign_route(
    run_id: int,
    op=Depends(auth.current_user),
    sample_ids: list[int] = Form(default=[]),
    client: str = Form(""),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    run = _owned_run(db, run_id, op)
    sample_ids = _scope_to_run(run, sample_ids)   # never act on samples outside this run (IDOR guard)
    services.bulk_assign(db, sample_ids, client)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/bulk-size")
def bulk_size_route(
    run_id: int,
    request: Request,
    op=Depends(auth.current_user),
    sample_ids: list[int] = Form(default=[]),
    approx_size: str = Form(""),
    all: str = Form(""),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    run = _owned_run(db, run_id, op)
    if all.strip():                       # "Apply to all" - every sample in the run
        sample_ids = [s.id for s in run.samples]
    sample_ids = _scope_to_run(run, sample_ids)   # never act on samples outside this run (IDOR guard)
    try:
        # empty clears it -> the engine predicts the size
        size = services.parse_approx_size(approx_size, "Approx size")
    except ValueError as exc:
        return _run_detail_error(request, op, db, run_id, str(exc))
    services.bulk_set_size(db, sample_ids, size)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/runs/{run_id}/bulk-config")
def bulk_config_route(
    run_id: int,
    op=Depends(auth.current_user),
    sample_ids: list[int] = Form(default=[]),
    configuration_id: str = Form(""),
    all: str = Form(""),
    return_to: str = Form(""),
    db: Session = Depends(get_session),
):
    run = _owned_run(db, run_id, op)
    if all.strip():                       # "Apply to all" - every sample in the run
        sample_ids = [s.id for s in run.samples]
    sample_ids = _scope_to_run(run, sample_ids)   # never act on samples outside this run (IDOR guard)
    cid = int(configuration_id) if configuration_id.strip() else None
    if cid is not None and not configs_mod.owns_config(db, cid, op):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "configuration not found")
    configs_mod.bulk_set_config(db, sample_ids, cid)
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


async def _read_form_texts(form, field: str, budget: list, cap: int, quota_left: int) -> list[str]:
    """Every file uploaded under *field*, read as text in chunks against a byte budget
    shared by the caller's fields (``budget[0]``; 413 past it), one text per file."""
    texts = []
    for f in form.getlist(field):
        if isinstance(f, str) or not getattr(f, "filename", ""):
            continue
        chunks = []
        while True:
            chunk = await f.read(_UPLOAD_CHUNK)
            if not chunk:
                break
            budget[0] -= len(chunk)
            if budget[0] < 0:
                raise _UploadRejected(
                    status.HTTP_413_REQUEST_ENTITY_TOO_LARGE,
                    f"reference upload exceeds the {cap // 1024**2} MB limit"
                    if quota_left >= cap else "your storage quota is used up")
            chunks.append(chunk)
        if chunks:
            texts.append(b"".join(chunks).decode("utf-8", "replace"))
    return texts


def _draft_run(db: Session, run_id: int, op) -> models.Run:
    """The caller's run, while it is still on the configure screen: its references and each
    sample's choice of design are set before it is submitted (the samples read them as they
    start)."""
    run = _owned_run(db, run_id, op)
    if run.submitted or run.is_archived:
        raise HTTPException(status.HTTP_409_CONFLICT,
                            "this run has been submitted; validate a finished sample against "
                            "a design from its Validate link instead")
    return run


@app.post("/runs/{run_id}/references/upload")
async def run_references_upload(run_id: int, request: Request, op=Depends(auth.current_user),
                                db: Session = Depends(get_session)):
    """Designs uploaded on the configure screen: a new reference set for this run."""
    run = _draft_run(db, run_id, op)
    if _storage_full():
        return _run_detail_error(request, op, db, run_id, "The server is nearly full, so "
                                 "uploads are paused. Try again later.")
    form = await request.form()
    cap = references_mod.MAX_REF_SET_BYTES
    quota_left = settings.user_quota_remaining(op.id)
    try:
        texts = await _read_form_texts(form, "designs", [min(cap, quota_left)], cap, quota_left)
        if not texts:
            return _run_detail_error(request, op, db, run_id,
                                     "Choose one or more design files (FASTA or GenBank).")
        # the same designs as a set the account already keeps: that set, not a copy
        rs = references_mod.identical_set(db, op.id, texts)
        if rs is None:
            if (db.query(models.ReferenceSet).filter(models.ReferenceSet.owner_id == op.id)
                    .count() >= references_mod.MAX_REF_SETS_PER_USER):
                return _run_detail_error(
                    request, op, db, run_id, "You have the most reference sets one account "
                    "can keep. Delete one on the References page, or use a saved set.")
            rs = references_mod.create_set(
                db, op.id, references_mod.unique_set_name(db, op.id, f"{run.name} designs"),
                "uploaded with a run", texts)
    except _UploadRejected as exc:
        return _run_detail_error(request, op, db, run_id, exc.detail)
    except ValueError as exc:
        return _run_detail_error(request, op, db, run_id,
                                 f"Those files couldn't be read as designs: {exc}")
    references_mod.use_set(db, run, rs)
    return RedirectResponse(f"/runs/{run_id}#references", status_code=303)


@app.post("/runs/{run_id}/samplesheet")
async def run_samplesheet_replace(run_id: int, request: Request, sheet: UploadFile = File(...),
                                  op=Depends(auth.current_user),
                                  db: Session = Depends(get_session)):
    """A new sample sheet on the configure screen: the samples take it as if the run had been
    registered with it (a forgotten or mistaken sheet no longer means uploading again)."""
    run = _draft_run(db, run_id, op)
    data = await sheet.read(_MAX_SHEET_BYTES + 1)
    if len(data) > _MAX_SHEET_BYTES:
        return _run_detail_error(request, op, db, run_id, "That sample sheet is too large.")
    if not (sheet.filename or "").lower().endswith(".csv"):
        return _run_detail_error(request, op, db, run_id, "A sample sheet must be a .csv file.")
    settings.ensure_user_dirs(run.owner_id)
    dest = settings.user_samplesheets_dir(run.owner_id) / f"{run.token}.csv"
    part = dest.with_name(dest.name + ".new")
    part.write_bytes(data)
    try:
        notes = services.apply_sheet(db, run, part)
    except (ValueError, OSError) as exc:
        db.rollback()
        part.unlink(missing_ok=True)
        return _run_detail_error(request, op, db, run_id, f"The sample sheet wasn't applied: {exc}")
    os.replace(part, dest)
    run.sample_sheet_path = str(dest)
    db.commit()
    if notes:
        return _run_detail_error(request, op, db, run_id,
                                 "The sample sheet was applied. " + "; ".join(notes) + ".")
    return RedirectResponse(f"/runs/{run_id}", status_code=303)


@app.post("/runs/{run_id}/references/add")
async def run_references_add(run_id: int, request: Request, op=Depends(auth.current_user),
                             db: Session = Depends(get_session)):
    """More designs for the set this draft is checked against (Add to this set): the set grows
    instead of being replaced."""
    run = _draft_run(db, run_id, op)
    rs = run.ref_set
    if rs is None or not _may_use_set(db, op, rs):
        return _run_detail_error(request, op, db, run_id, "This run has no reference set to add to.")
    if _storage_full():
        return _run_detail_error(request, op, db, run_id, "The server is nearly full, so "
                                 "uploads are paused. Try again later.")
    form = await request.form()
    cap = references_mod.MAX_REF_SET_BYTES
    quota_left = settings.user_quota_remaining(op.id)
    try:
        texts = await _read_form_texts(form, "designs", [min(cap, quota_left)], cap, quota_left)
        if not texts:
            return _run_detail_error(request, op, db, run_id,
                                     "Choose one or more design files (FASTA or GenBank).")
        references_mod.add_records(db, rs, texts)
    except _UploadRejected as exc:
        return _run_detail_error(request, op, db, run_id, exc.detail)
    except ValueError as exc:
        db.rollback()
        return _run_detail_error(request, op, db, run_id,
                                 f"Those designs couldn't be added: {exc}")
    references_mod.use_set(db, run, rs)          # the sheet may name the new ones
    return RedirectResponse(f"/runs/{run_id}#references", status_code=303)


def _account_view(request: Request, op, db: Session, *, error: str | None = None,
                  notice: str | None = None, status_code: int = 200, **extra):
    runs = db.scalar(select(func.count()).select_from(models.Run)
                     .where(models.Run.owner_id == op.id)) or 0
    return templates.TemplateResponse(request, "account.html", {
        **extra, **_account_extra(db, op),
        "user": op, "error": error, "notice": notice, "runs": runs,
        "has_password": bool(op.password_hash) and op.password_hash != "x",
        "storage": _fmt_bytes(settings.user_usage_bytes(op.id)),
        "quota": _fmt_bytes(USER_QUOTA_BYTES)}, status_code=status_code)


def _labs_view(request: Request, op, db: Session, *, error: str | None = None,
               status_code: int = 200):
    return templates.TemplateResponse(request, "labs.html", {
        "user": op, "error": error, "labs": labs_mod.user_labs(db, op.id),
        "roles": labs_mod.memberships(db, op.id)}, status_code=status_code)


@app.get("/account/labs", response_class=HTMLResponse)
def labs_page(request: Request, op=Depends(auth.current_user),
              db: Session = Depends(get_session)):
    """The user's labs (labs.py): members, roles, and making or leaving one."""
    return _labs_view(request, op, db)


def _lab_of(db: Session, lab_id: int, op, *, manage: bool = True) -> models.Lab:
    """The lab, if *op* is in it (a manager, with *manage*); 404 otherwise."""
    lab = db.get(models.Lab, lab_id)
    r = labs_mod.role(db, op.id, lab_id) if lab is not None else None
    if r is None or (manage and r != models.LAB_MANAGER):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return lab


def _lab_action(request: Request, op, db: Session, fn):
    try:
        fn()
    except ValueError as exc:
        db.rollback()
        return _labs_view(request, op, db, error=str(exc), status_code=400)
    return RedirectResponse("/account/labs", status_code=303)


@app.post("/labs")
def lab_create(request: Request, name: str = Form(""), op=Depends(auth.current_user),
               db: Session = Depends(get_session)):
    return _lab_action(request, op, db, lambda: labs_mod.create_lab(db, op, name))


@app.post("/labs/{lab_id}/rename")
def lab_rename(lab_id: int, request: Request, name: str = Form(""),
               op=Depends(auth.current_user), db: Session = Depends(get_session)):
    lab = _lab_of(db, lab_id, op)
    return _lab_action(request, op, db, lambda: labs_mod.rename_lab(db, lab, name))


@app.post("/labs/{lab_id}/members")
def lab_add_member(lab_id: int, request: Request, email: str = Form(""),
                   role: str = Form(models.LAB_MEMBER), op=Depends(auth.current_user),
                   db: Session = Depends(get_session)):
    lab = _lab_of(db, lab_id, op)
    return _lab_action(request, op, db, lambda: labs_mod.add_member(db, lab, email, role))


@app.post("/labs/{lab_id}/members/{uid}/role")
def lab_member_role(lab_id: int, uid: int, request: Request, role: str = Form(""),
                    op=Depends(auth.current_user), db: Session = Depends(get_session)):
    lab = _lab_of(db, lab_id, op)
    return _lab_action(request, op, db, lambda: labs_mod.set_role(db, lab, uid, role))


@app.post("/labs/{lab_id}/members/{uid}/remove")
def lab_member_remove(lab_id: int, uid: int, request: Request,
                      op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """A manager removes a member; anyone removes themselves (leaving)."""
    lab = _lab_of(db, lab_id, op, manage=uid != op.id)
    return _lab_action(request, op, db, lambda: labs_mod.remove_member(db, lab, uid))


@app.post("/labs/{lab_id}/delete")
def lab_delete(lab_id: int, request: Request, op=Depends(auth.current_user),
               db: Session = Depends(get_session)):
    lab = _lab_of(db, lab_id, op)
    return _lab_action(request, op, db, lambda: labs_mod.delete_lab(db, lab))


@app.get("/account", response_class=HTMLResponse)
def account_page(request: Request, op=Depends(auth.current_user),
                 db: Session = Depends(get_session)):
    """The account: change the password, sign out everywhere, or delete it with all its data."""
    return _account_view(request, op, db)


@app.post("/account/password", response_class=HTMLResponse)
def account_password(request: Request, current: str = Form(""), password: str = Form(""),
                     confirm: str = Form(""), op=Depends(auth.current_user),
                     db: Session = Depends(get_session)):
    """Change the password (an account with one). Every other session ends; this one stays."""
    if not _same_origin(request):
        raise HTTPException(status.HTTP_403_FORBIDDEN, "cross-site request refused")
    if not (op.password_hash and auth.verify_password(current, op.password_hash)):
        return _account_view(request, op, db, error="That isn't your current password.",
                             status_code=400)
    if len(password) < 8:
        return _account_view(request, op, db, error="The new password must be at least 8 "
                             "characters.", status_code=400)
    if password != confirm:
        return _account_view(request, op, db, error="The two new passwords don't match.",
                             status_code=400)
    op.password_hash = auth.hash_password(password)
    auth.end_all_sessions(op)
    db.commit()
    auth.login_session(request, op)          # this session carries on
    return _account_view(request, op, db, notice="Your password is changed. Any other "
                         "device signed in to this account is signed out.")


@app.post("/account/delete", response_class=HTMLResponse)
def account_delete(request: Request, email: str = Form(""), password: str = Form(""),
                   op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Delete this account and all its data, after the email (and the password, for an
    account with one) is typed again."""
    if not _same_origin(request):
        raise HTTPException(status.HTTP_403_FORBIDDEN, "cross-site request refused")
    if email.strip().lower() != op.email.strip().lower():
        return _account_view(request, op, db, error="Type your email address exactly to "
                             "confirm.", status_code=400)
    if op.password_hash and op.password_hash != "x" and not auth.verify_password(
            password, op.password_hash):
        return _account_view(request, op, db, error="That isn't your password.", status_code=400)
    try:
        services.delete_user(db, op.id)
    except ValueError as exc:
        return _account_view(request, op, db, error=str(exc), status_code=400)
    auth.logout_session(request)
    return RedirectResponse("/?account=deleted", status_code=303)


@app.post("/admin/users/{uid}/delete")
def admin_delete_user(uid: int, op=Depends(auth.require_superuser),
                      db: Session = Depends(get_session)):
    """Delete a user and all their data (a removal request, as the privacy page offers)."""
    if uid == op.id:
        raise HTTPException(status.HTTP_400_BAD_REQUEST, "delete your own account from Account")
    u = db.get(models.User, uid)
    if u is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "user not found")
    try:
        counts = services.delete_user(db, uid, actor=op)
    except ValueError as exc:
        raise HTTPException(status.HTTP_400_BAD_REQUEST, str(exc))
    log.info("admin %s deleted account %s (%d runs)", op.id, uid, counts["runs"])
    return RedirectResponse("/logs#users", status_code=303)


@app.post("/account/signout-everywhere")
def signout_everywhere(request: Request, op=Depends(auth.current_user),
                       db: Session = Depends(get_session)):
    """End every session of this account, on every device (this one too): for a lost laptop,
    or a shared computer left signed in."""
    auth.end_all_sessions(op)
    db.commit()
    auth.logout_session(request)
    return RedirectResponse("/login?signed_out=everywhere", status_code=303)


# --------------------------------------------------------------------------- #
# 1.3.1 (D1): retention choices, "Delete raw reads now", confirmed deletes, the audit trail
#
# Deleting a whole run, removing or clearing samples and deleting raw reads are confirmed by
# the server, not a browser dialog: the first POST renders confirm_delete.html and deletes
# nothing; the second carries a short-lived signed token bound to the user, their session
# generation ("Sign out everywhere" voids it), the action, the run and the samples, and for a
# whole run the run's name typed again. A draft (never submitted) skips it: nothing was made
# from it yet, and its page keeps the browser's confirm. A no-login run is never deleted from
# its link: it goes only when its time is up.
# --------------------------------------------------------------------------- #
from itsdangerous import BadSignature, URLSafeTimedSerializer  # noqa: E402

_CONFIRM_SALT = "pv-confirm-v1"
CONFIRM_SECONDS = 15 * 60
_CONFIRM_EXPIRED = "This confirmation has expired. Start again from the run page."
_CONFIRM_TYPE_NAME = "Type the run name exactly as shown to confirm."


def _confirm_serializer() -> URLSafeTimedSerializer:
    return URLSafeTimedSerializer(settings.secret_key, salt=_CONFIRM_SALT)


def _ids_digest(ids) -> str:
    import hashlib
    return hashlib.sha256(",".join(str(i) for i in sorted(set(ids))).encode()).hexdigest()


def _confirm_claims(op, action: str, run: models.Run, ids) -> dict:
    return {"a": action, "u": op.id, "g": op.session_gen or 0, "r": run.id, "i": _ids_digest(ids)}


def _confirm_token(op, action: str, run: models.Run, ids) -> str:
    return _confirm_serializer().dumps(_confirm_claims(op, action, run, ids))


def _confirm_valid(token: str, op, action: str, run: models.Run, ids) -> bool:
    """The token was made for this user, session generation, action, run and samples, within
    CONFIRM_SECONDS. No nonce is kept: a replay acts on rows already gone."""
    try:
        claims = _confirm_serializer().loads(token, max_age=CONFIRM_SECONDS)
    except BadSignature:                    # SignatureExpired is one too
        return False
    return claims == _confirm_claims(op, action, run, ids)


def _date(iso: str | None) -> str | None:
    if not iso:
        return None
    try:
        d = dt.datetime.fromisoformat(iso)
    except ValueError:
        return None
    return f"{d.day} {d.strftime('%b %Y')}"


def _confirm_page(request: Request, op, action: str, run: models.Run, ids, *, return_to: str = "",
                  error: str | None = None, expired: bool = False, status_code: int = 200):
    """The confirmation page for *action* on *run* (and the samples *ids*)."""
    chosen = [s for s in run.samples if s.id in set(ids)] if ids else []
    whole = action in ("run", "reads")
    scope = run.samples if whole else chosen
    reports = sum(1 for s in scope if s.job is not None and s.job.is_viewable)
    sess = object_session(run)
    n_val = 0
    if sess is not None and scope:
        n_val = sess.scalar(select(func.count()).select_from(models.RefValidation).where(
            models.RefValidation.sample_id.in_([s.id for s in scope]))) or 0
    owner = run.owner if (run.owner_id != op.id) else None
    raw = services.raw_reads_bytes(run) if action in ("reads", "clear", "run") else None
    n = len(scope)
    plural = "" if n == 1 else "s"
    what = {"run": "Delete this run?", "samples": f"Remove {n} sample{plural} from this run?",
            "clear": f"Clear the results of {n} sample{plural}?",
            "reads": "Delete the raw reads now?"}[action]
    return templates.TemplateResponse(request, "confirm_delete.html", {
        "what": what, "user": op, "action": action, "run": run, "samples": chosen, "n": len(scope),
        "reports": reports, "validations": n_val,
        "reads": _fmt_bytes(raw) if raw else None,
        "results_until": _date(_run_expiry_iso(run)),
        "reads_until": _date(_input_expiry_iso(run)),
        "keeps_forever": services.result_retention_days(run) is None,
        "owner_email": owner.email if owner is not None else None,
        "by_admin": owner is not None and op.is_superuser,
        "token": None if expired else _confirm_token(op, action, run, ids),
        "ids": ids, "return_to": _safe_next(return_to, f"/runs/{run.id}"),
        "error": error, "expired": expired}, status_code=status_code)


def _confirmed(request: Request, op, action: str, run: models.Run, ids, *, confirm: str,
               typed: str | None = None, return_to: str = ""):
    """None when the delete may go ahead; otherwise the response to send instead (the
    confirmation page, or back to the run when nothing was chosen)."""
    if not run.submitted and not run.is_archived:
        return None                        # a draft: nothing made from it yet
    if action in ("clear", "samples") and not ids:
        return RedirectResponse(_safe_next(return_to, f"/runs/{run.id}"), status_code=303)
    if not confirm:
        return _confirm_page(request, op, action, run, ids, return_to=return_to)
    if not _confirm_valid(confirm, op, action, run, ids):
        return _confirm_page(request, op, action, run, ids, return_to=return_to,
                             error=_CONFIRM_EXPIRED, expired=True, status_code=400)
    if action == "run" and (typed or "").strip() != (run.name or "").strip():
        return _confirm_page(request, op, action, run, ids, return_to=return_to,
                             error=_CONFIRM_TYPE_NAME, status_code=400)
    return None


def _reads_gone_message(run: models.Run) -> str:
    """Why a run can't be re-run: its raw reads were deleted on request, or expired."""
    if run.reads_deleted_at is not None:
        when = run.reads_deleted_at
        return (f"The raw reads for this run were deleted on {when.day} {when.strftime('%b %Y')}. "
                "Upload them again to re-run, or add reads to a sample (under ⋯).")
    return (f"The raw reads for this run have expired and been removed (kept "
            f"{_fmt_hours(services.input_retention_hours(run))} after a run). Upload them again "
            "to re-run, or add reads to a sample (under ⋯).")


def _keep_value(raw: str) -> int | None:
    """The retention select's value: days, 0 for "until I delete them", None when blank."""
    raw = (raw or "").strip()
    if not raw:
        return None
    if raw == "until":
        return 0
    try:
        return int(raw)
    except ValueError:
        raise ValueError("Choose one of the times offered.") from None


def _retention_box(db: Session, run: models.Run) -> dict:
    """What the run page's "Keep the results" box shows."""
    pol = portal_settings.current()
    days = services.result_retention_days(run, pol)
    offered = services.results_choices(pol)
    current = 0 if days is None else days
    if current not in {v for v, _l in offered}:
        offered = offered + [(current, f"{current} days")]
    root = services._upload_session_root(run.raw_path, run.owner_id)
    has_raw = services.run_has_raw(run)
    return {
        "anon": services.is_anonymous_run(run),
        "choices": offered, "current": current,
        "results_until": _date(_run_expiry_iso(run)), "forever": days is None,
        "reads_asap": run.keep_reads_hours == 0,
        "reads_on_server": root is None,
        "has_reads": has_raw and root is not None,
        "reads_until": _date(_input_expiry_iso(run)) if has_raw else None,
        "reads_deleted": _date(run.reads_deleted_at.isoformat()) if run.reads_deleted_at else None,
        "busy": has_raw and root is not None and services.reads_busy(db, run),
    }


def _run_page_error(request: Request, op, db: Session, run_id: int, msg: str, code: int):
    page = _run_detail_error(request, op, db, run_id, msg)
    page.status_code = code
    return page


@app.post("/runs/{run_id}/retention")
def run_retention_route(run_id: int, request: Request, keep_results: str = Form(""),
                        op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """The owner's "Keep the results" choice for a run (services.set_retention)."""
    run = _owned_run(db, run_id, op)
    _owner_only(op, run.owner_id)
    if run.is_archived:
        return _run_page_error(request, op, db, run_id, "This run is archived (read-only).", 409)
    if services.is_anonymous_run(run):
        return _run_page_error(request, op, db, run_id, "A run without an account keeps the "
                               "times set for runs without an account.", 409)
    try:
        services.set_retention(db, run, results_days=_keep_value(keep_results), actor=op)
    except ValueError as exc:
        db.rollback()
        return _run_detail_error(request, op, db, run_id, str(exc))
    return RedirectResponse(f"/runs/{run_id}#run-retention", status_code=303)


@app.post("/runs/{run_id}/reads/delete")
def run_reads_delete_route(run_id: int, request: Request, confirm: str = Form(""),
                           op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """"Delete raw reads now": the run's uploaded reads go at once; its results stay."""
    run = _owned_run(db, run_id, op, manage=True)
    if run.is_archived:
        return _run_page_error(request, op, db, run_id, "This run is archived (read-only).", 409)
    if not run.submitted:
        return _run_page_error(request, op, db, run_id, "This upload isn't submitted yet: "
                               "Discard & leave removes it with its reads.", 409)
    if services._upload_session_root(run.raw_path, run.owner_id) is None:
        return _run_page_error(request, op, db, run_id, services.READS_ON_SERVER, 409)
    if not services.run_has_raw(run):
        return _run_page_error(request, op, db, run_id, services.READS_GONE, 409)
    if services.reads_busy(db, run):
        return _run_page_error(request, op, db, run_id, services.READS_BUSY, 409)
    page = _confirmed(request, op, "reads", run, [], confirm=confirm)
    if page is not None:
        return page
    try:
        services.delete_raw_reads(db, run, actor=op)
    except ValueError as exc:
        db.rollback()
        return _run_page_error(request, op, db, run_id, str(exc), 409)
    return RedirectResponse(f"/runs/{run_id}#run-retention", status_code=303)


def _page_count(total: int) -> int:
    return max(1, math.ceil(total / audit.PER_PAGE))


# the configure screen's "Keep results" choices
templates.env.globals["retention_choices"] = lambda: services.results_choices()
# a sample run with the Fast preset says so on the run page, with the checks it did not run
templates.env.globals["preset_note"] = configs_mod.preset_note


def _account_extra(db: Session, op) -> dict:
    """What the Account page's 1.3.1 cards need: the Activity card's period, and the API
    tokens (P1b, below)."""
    return {"audit_days": portal_settings.current().audit_days, **_api_card(db, op)}


@app.get("/account/activity", response_class=HTMLResponse)
def account_activity(request: Request, page: int = 1, op=Depends(auth.current_user),
                     db: Session = Depends(get_session)):
    """What was deleted or changed in this account's runs, by it or anyone else."""
    page = max(1, min(page, 100_000))
    events, total = audit.for_user(db, op.id, page)
    return templates.TemplateResponse(request, "activity.html", {
        "user": op, "rows": audit.describe(db, events, op), "page": page,
        "pages": _page_count(total), "total": total, "admin": False})


@app.get("/admin/audit", response_class=HTMLResponse)
def admin_audit(request: Request, page: int = 1, account: str = "", action: str = "",
                op=Depends(auth.require_superuser), db: Session = Depends(get_session)):
    """Every account's deletion and change records (superuser), by account and action."""
    page = max(1, min(page, 100_000))
    account = account.strip().lower()
    action = action if action in audit.LABELS else ""
    uid = None
    if account:
        uid = db.scalar(select(models.User.id).where(models.User.email == account)) or -1
    events, total = audit.for_admin(db, account_id=uid, action=action or None, page=page)
    from urllib.parse import urlencode
    return templates.TemplateResponse(request, "activity.html", {
        "user": op, "rows": audit.describe(db, events, op, admin_view=True), "page": page,
        "pages": _page_count(total), "total": total, "admin": True,
        "account": account, "action": action, "actions": audit.LABELS,
        "query": "&" + urlencode({"account": account, "action": action})})


def _settings_view(request: Request, op, db: Session, *, values: dict | None = None,
                   error: str | None = None, warn: tuple[int, int] | None = None,
                   reset: str = "", notice: str | None = None, status_code: int = 200):
    pol = portal_settings.load(db)
    shown = values or pol.as_dict()
    return templates.TemplateResponse(request, "admin_settings.html", {
        "user": op, "values": shown, "defaults": portal_settings.DEFAULTS.as_dict(),
        "set": {k for k in portal_settings.KEYS if portal_settings.is_set(db, k)},
        "labels": portal_settings.LABELS, "error": error, "warn": warn, "reset": reset,
        "notice": notice, "fmt_hours": _fmt_hours}, status_code=status_code)


@app.get("/admin/settings", response_class=HTMLResponse)
def admin_settings(request: Request, saved: int = 0, op=Depends(auth.require_superuser),
                   db: Session = Depends(get_session)):
    """The retention limits (portal_settings): the environment's defaults until changed here."""
    return _settings_view(request, op, db,
                          notice="Saved. Every part of the site uses it within a minute."
                          if saved else None)


@app.post("/admin/settings", response_class=HTMLResponse)
async def admin_settings_save(request: Request, op=Depends(auth.require_superuser),
                              db: Session = Depends(get_session)):
    """Save the Settings page, or reset one value to its default. A change that would delete
    runs or raw reads at the next clean-up is shown first, and saved once "I understand" is
    ticked."""
    form = await request.form()
    reset = str(form.get("reset") or "")
    current = portal_settings.load(db)
    if reset:
        if reset not in portal_settings.KEYS:
            raise HTTPException(status.HTTP_400_BAD_REQUEST, "no such setting")
        raw = {**current.as_dict(), reset: portal_settings.DEFAULTS.as_dict()[reset]}
    else:
        raw = {k: form.get(k, "") for k in portal_settings.KEYS}
        raw["keep_until_deleted"] = "1" if form.get("keep_until_deleted") else "0"
    try:
        new = {k: portal_settings.parse(k, raw[k]) for k in portal_settings.KEYS}
    except ValueError as exc:
        return _settings_view(request, op, db, values=raw, error=str(exc), status_code=400)
    proposed = portal_settings._with_default_choice(portal_settings.Retention(**new))
    runs, reads = portal_settings.preview(db, proposed)
    if (runs or reads) and not form.get("understood"):
        return _settings_view(request, op, db, values=raw, warn=(runs, reads), reset=reset)
    if reset:
        portal_settings.reset(db, reset, op)
    else:
        for key in portal_settings.KEYS:
            portal_settings.save(db, key, new[key], op)
    db.commit()
    portal_settings.clear_cache()
    log.info("settings changed by %s", op.id)
    return RedirectResponse("/admin/settings?saved=1", status_code=303)


# --------------------------------------------------------------------------- #
# 1.3.1 (P1b): API tokens on the Account page, and a superuser's per-account API switch.
# The API itself is api_v1.py, mounted at /api/v1 at the end of this file.
# --------------------------------------------------------------------------- #
templates.env.globals["api_mode"] = api_tokens.mode


def _api_card(db: Session, op) -> dict:
    """The Account page's "API tokens" card: hidden while the API is off."""
    mode = api_tokens.mode()
    if mode == "off":
        return {"api": None}
    rows = []
    for t in api_tokens.active(db, op.id):
        rows.append({"id": t.id, "name": t.name, "prefix": t.prefix,
                     "access": api_tokens.SCOPES.get(t.scopes, t.scopes),
                     "made": t.created_at.strftime("%Y-%m-%d") if t.created_at else "",
                     "used": t.last_used_at.strftime("%Y-%m-%d %H:%M") if t.last_used_at else "never",
                     "expires": t.expires_at.strftime("%Y-%m-%d") if t.expires_at else "never"})
    return {"api": {"mode": mode, "allowed": api_tokens.allowed(op), "tokens": rows,
                    "scopes": api_tokens.SCOPES, "expiry": api_tokens.expiry_choices(),
                    "max": api_tokens.max_tokens()}}


@app.post("/account/tokens", response_class=HTMLResponse)
def account_token_make(request: Request, name: str = Form(""), scopes: str = Form("read"),
                       expires: str = Form("90"), op=Depends(auth.current_user),
                       db: Session = Depends(get_session)):
    """Make an API token. The page that answers shows it once; it is never stored or logged.
    No password is asked again: the session and the cross-site check guard it, and an account
    that signs in with GitHub has none."""
    if not _same_origin(request):
        raise HTTPException(status.HTTP_403_FORBIDDEN, "cross-site request refused")
    if api_tokens.mode() == "off":
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    try:
        row, text = api_tokens.make(db, op, name=name, scopes=scopes, expires=expires)
    except ValueError as exc:
        db.rollback()
        return _account_view(request, op, db, error=str(exc), status_code=400)
    return _account_view(request, op, db, new_token=text, new_token_name=row.name)


@app.post("/account/tokens/{token_id}/revoke")
def account_token_revoke(token_id: int, op=Depends(auth.current_user),
                         db: Session = Depends(get_session)):
    """Revoke one of this account's tokens: it stops working at once."""
    if not api_tokens.revoke(db, op, token_id):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return RedirectResponse("/account#api", status_code=303)


@app.post("/admin/users/{uid}/api")
def admin_user_api(uid: int, on: str = Form(""), op=Depends(auth.require_superuser),
                   db: Session = Depends(get_session)):
    """Turn the API on or off for one account (PLASVALIDATE_API=approved). Off also revokes
    its tokens, so a token can't outlive the approval."""
    u = db.get(models.User, uid)
    if u is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "user not found")
    u.api_enabled = bool(on.strip())
    if not u.api_enabled:
        api_tokens.forget_user(db, uid)
    db.commit()
    log.info("admin %s turned the API %s for account %s", op.id,
             "on" if u.api_enabled else "off", uid)
    return RedirectResponse("/logs#users", status_code=303)


@app.post("/runs/{run_id}/share/reset")
def run_share_reset(run_id: int, op=Depends(auth.current_user),
                    db: Session = Depends(get_session)):
    """New links for the run's page and each of its reports: the old ones stop working (a
    link sent to the wrong person, or one that should no longer open)."""
    run = _owned_run(db, run_id, op, manage=True)
    run.share_id = models._public_id()
    for s in run.samples:
        s.public_id = models._public_id()
    db.commit()
    return RedirectResponse(f"/runs/{run_id}#run-share", status_code=303)


@app.post("/runs/{run_id}/share-validations")
def run_share_validations(run_id: int, on: str = Form(""), op=Depends(auth.current_user),
                          db: Session = Depends(get_session)):
    """The owner's switch: this run's share links open its validation reports too."""
    run = _owned_run(db, run_id, op, manage=True)
    run.share_validations = bool(on.strip())
    db.commit()
    return RedirectResponse(f"/runs/{run_id}#run-share", status_code=303)


@app.post("/runs/{run_id}/primers")
async def run_primers_upload(run_id: int, request: Request, primers: UploadFile = File(...),
                             op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """The primer pairs each sample's insert is found by (configure screen, optional)."""
    from validation_engine.inserts import PrimerFileError
    run = _draft_run(db, run_id, op)
    data = await primers.read(primers_mod.MAX_BYTES + 1)
    try:
        primers_mod.save(run, data)
    except PrimerFileError as exc:
        db.rollback()
        return _run_detail_error(request, op, db, run_id,
                                 f"That primers file wasn't used: {exc}")
    db.commit()
    return RedirectResponse(f"/runs/{run_id}#references", status_code=303)


@app.post("/runs/{run_id}/primers/clear")
def run_primers_clear(run_id: int, op=Depends(auth.current_user),
                      db: Session = Depends(get_session)):
    run = _draft_run(db, run_id, op)
    primers_mod.clear(run)
    db.commit()
    return RedirectResponse(f"/runs/{run_id}#references", status_code=303)


@app.get("/runs/{run_id}/inserts.tsv")
def run_inserts_tsv(run_id: int, op=Depends(auth.current_user),
                    db: Session = Depends(get_session)):
    """Every finished sample's insert, one row per primer pair (or per insert)."""
    run = _owned_run(db, run_id, op)
    body = primers_mod.run_table(run, _deliverables_dir)
    if body is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "no sample of this run has an insert table")
    return Response(body, media_type="text/tab-separated-values",
                    headers={"Content-Disposition": _attachment(
                        f"{_safe_filename(run.name)}_inserts.tsv")})


@app.post("/runs/{run_id}/references/use")
def run_references_use(run_id: int, set_id: str = Form(""), op=Depends(auth.current_user),
                       db: Session = Depends(get_session)):
    """Check this run against one of the caller's saved reference sets, or (blank) none."""
    run = _draft_run(db, run_id, op)
    rs = None
    if set_id.strip():
        try:
            rs = db.get(models.ReferenceSet, int(set_id))
        except ValueError:
            rs = None
        if rs is None or not _may_use_set(db, op, rs):
            raise HTTPException(status.HTTP_404_NOT_FOUND, "reference set not found")
    references_mod.use_set(db, run, rs)
    return RedirectResponse(f"/runs/{run_id}#references", status_code=303)


@app.post("/references/{ref_id}/insert")
def reference_insert_route(ref_id: int, on: str = Form(""), op=Depends(auth.current_user),
                           db: Session = Depends(get_session)):
    """Mark one design as an insert (checked as a region of the plasmid), or not."""
    ref = db.get(models.Reference, ref_id)
    if ref is None or not _may_use_set(db, op, ref.ref_set, manage=True):
        return JSONResponse({"ok": False, "error": "reference not found"}, status_code=404)
    ref.is_insert = bool(on.strip()) and on.strip() != "0"
    db.commit()
    return JSONResponse({"ok": True, "insert": ref.is_insert})


@app.get("/references/{ref_id}/map")
def reference_map_route(ref_id: int, op=Depends(auth.current_user),
                        db: Session = Depends(get_session)):
    """A design's map for the References page (#33): drawn from its features when they are
    made, else its annotation is queued ("queued"; the page asks again)."""
    ref = db.get(models.Reference, ref_id)
    if ref is None or not _may_use_set(db, op, ref.ref_set):
        return JSONResponse({"state": "missing"}, status_code=404)
    state = jobs.request_design_map(ref)
    if state != "ready":
        return JSONResponse({"state": state})
    m = jobs.design_map(ref) or {}
    seq = references_mod.load_seq(ref.full_path)
    drawn = compare_mod._map(seq, [tuple(f) for f in m.get("features") or ()], [])
    return JSONResponse({
        "state": "ready", "svg": compare_mod.svg(drawn, ref.name),
        "legend": [{"colour": c, "words": w} for c, w in compare_mod.legend(drawn)],
        "n": len(m.get("features") or ()), "source": m.get("source") or ""})


def _reference_choice(run: models.Run, value: str) -> tuple[str, "int | None"]:
    """A reference choice from the configure screen: 'closest', 'none' or a design's id in
    the run's set, as (Sample.reference_mode, Sample.reference_id)."""
    value = (value or "").strip()
    if value in ("", models.REF_CLOSEST):
        return models.REF_CLOSEST, None
    if value == models.REF_NONE:
        return models.REF_NONE, None
    ids = {r.id for r in run.ref_set.references} if run.ref_set is not None else set()
    try:
        rid = int(value)
    except ValueError:
        rid = None
    if rid not in ids:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "that design isn't in this run's references")
    return models.REF_CHOSEN, rid


@app.post("/samples/{sample_id}/set-reference")
def set_sample_reference(sample_id: int, reference: str = Form(""),
                         op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Inline per-sample choice of design (the configure screen's Reference column)."""
    sample = _owned_sample(db, sample_id, op)
    run = _draft_run(db, sample.run_id, op)
    sample.reference_mode, sample.reference_id = _reference_choice(run, reference)
    db.commit()
    return JSONResponse({"ok": True})


@app.post("/samples/{sample_id}/set-role")
def set_sample_role(sample_id: int, blank: str = Form(""),
                    op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """The configure screen's "blank well" box: a blank is matched against the run's
    plasmids, not assembled (Sample.role)."""
    sample = _owned_sample(db, sample_id, op)
    _draft_run(db, sample.run_id, op)
    sample.role = models.ROLE_NEGATIVE if blank.strip() else ""
    db.commit()
    return JSONResponse({"ok": True, "blank": bool(sample.role)})


@app.post("/runs/{run_id}/bulk-reference")
def bulk_reference_route(run_id: int, op=Depends(auth.current_user),
                         sample_ids: list[int] = Form(default=[]), reference: str = Form(""),
                         all: str = Form(""), return_to: str = Form(""),
                         db: Session = Depends(get_session)):
    run = _draft_run(db, run_id, op)
    if all.strip():
        sample_ids = [s.id for s in run.samples]
    wanted = set(_scope_to_run(run, sample_ids))
    mode, rid = _reference_choice(run, reference)
    for s in run.samples:
        if s.id in wanted:
            s.reference_mode, s.reference_id = mode, rid
    db.commit()
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=302)


@app.post("/samples/{sample_id}/set-config")
def set_sample_config(
    sample_id: int,
    op=Depends(auth.current_user),
    configuration_id: str = Form(""),
    rerun: str = Form(""),
    db: Session = Depends(get_session),
):
    """Inline per-sample config assignment (from the row dropdown; AJAX, no redirect).

    ``rerun`` (set when the sample already produced/started a report and the operator
    confirmed) re-queues it under the new config. The queue is checked BEFORE saving so
    a failed rerun doesn't silently leave the sample on a config it hasn't run with.
    """
    _owned_sample(db, sample_id, op)
    cid = int(configuration_id) if configuration_id.strip() else None
    if cid is not None and not configs_mod.owns_config(db, cid, op):
        return JSONResponse({"ok": False, "error": "configuration not found"}, status_code=404)
    if rerun.strip():
        sample = db.get(models.Sample, sample_id)
        if sample is None:
            return JSONResponse({"ok": False, "error": "sample not found"}, status_code=404)
        configs_mod.bulk_set_config(db, [sample_id], cid)
        # Guarded re-run: queue-check + raw-expiry check (shared with the alias/size edits), so
        # a config change can't re-run a sample whose 24h raw window has passed.
        err = _rerun_after_edit(db, sample)
        if err is not None:
            return err
        return JSONResponse({"ok": True, "rerun": True})
    configs_mod.bulk_set_config(db, [sample_id], cid)
    return JSONResponse({"ok": True})


def _rerun_after_edit(db: Session, sample: models.Sample) -> JSONResponse | None:
    """Shared rerun handling for an inline edit: queue-check then requeue this sample.
    Returns an error JSONResponse, or None on success."""
    if not jobs.queue_available():
        return JSONResponse({"ok": False, "error": "job queue (Redis) not reachable"}, status_code=400)
    # Raw reads are deleted once a run finishes, so an in-place re-run has nothing to work
    # from - the operator must upload again to re-run at a new size/config.
    raw = Path(sample.run.raw_path) / sample.barcode
    if not (raw.is_dir() and any(raw.iterdir())):
        return JSONResponse(
            {"ok": False, "error": "The raw reads for this sample have expired and been removed "
             f"(kept {_fmt_hours(services.input_retention_hours(sample.run))} after a run). Add "
             "them again (Add reads, under ⋯) to re-run at a new size or configuration."},
            status_code=400)
    try:
        # inline edit: discard the old result, don't archive it
        services.requeue_samples(db, sample.run_id, [sample.id], archive=False)
    except ValueError as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)
    return None


@app.post("/samples/{sample_id}/set-alias")
def set_sample_alias_route(
    sample_id: int, op=Depends(auth.current_user),
    alias: str = Form(""), rerun: str = Form(""), db: Session = Depends(get_session),
):
    """Inline alias (label) edit. Always saved; if the sample has already run and the
    operator confirmed, it's also re-queued so the alias-named deliverables regenerate."""
    sample = _owned_sample(db, sample_id, op)
    if sample.run.is_archived:
        return JSONResponse({"ok": False, "error": "run is archived (read-only)"}, status_code=400)
    services.set_sample_alias(db, sample_id, alias)
    if rerun.strip():
        err = _rerun_after_edit(db, sample)
        if err is not None:
            return err
        return JSONResponse({"ok": True, "rerun": True, "alias": sample.alias})
    return JSONResponse({"ok": True, "alias": sample.alias})


@app.post("/samples/{sample_id}/set-approx")
def set_sample_approx_route(
    sample_id: int, op=Depends(auth.current_user),
    approx_size: str = Form(""), rerun: str = Form(""), db: Session = Depends(get_session),
):
    """Inline expected-size edit. The client only sends this for a not-yet-run sample, or
    for an already-run one when the operator confirmed a rerun (so a declined prompt never
    reaches here - the size is left unchanged, as asked)."""
    sample = _owned_sample(db, sample_id, op)
    if sample.run.is_archived:
        return JSONResponse({"ok": False, "error": "run is archived (read-only)"}, status_code=400)
    try:
        size = services.parse_approx_size(approx_size)
    except ValueError as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)
    services.set_sample_approx(db, sample_id, size)
    if rerun.strip():
        err = _rerun_after_edit(db, sample)
        if err is not None:
            return err
        return JSONResponse({"ok": True, "rerun": True, "approx_size": size})
    return JSONResponse({"ok": True, "approx_size": size})


@app.post("/samples/{sample_id}/rerun-size/{size}")
def rerun_sample_at_size(sample_id: int, size: int, op=Depends(auth.current_user),
                         db: Session = Depends(get_session)):
    """Re-queue a sample at a corrected expected size - used by the tandem-repeat 'Re-run at
    ~N bp' button, which sets the monomer (unit) size so the re-run recovers the single copy."""
    sample = _owned_sample(db, sample_id, op)
    if sample.run.is_archived:
        return JSONResponse({"ok": False, "error": "run is archived (read-only)"}, status_code=400)
    try:
        services.check_approx_size(int(size))
    except ValueError as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)
    services.set_sample_approx(db, sample_id, int(size))
    err = _rerun_after_edit(db, sample)
    if err is not None:
        return err
    return JSONResponse({"ok": True, "approx_size": int(size)})


@app.get("/runs/{run_id}/samplesheet")
def download_run_samplesheet(run_id: int, op=Depends(auth.current_user),
                             db: Session = Depends(get_session)):
    """Download this run's sample sheet, reflecting current aliases/sizes/clients/configs."""
    run = _owned_run(db, run_id, op)
    fn = f"{_safe_filename(run.name)}_samplesheet.csv"
    return Response(
        services.samplesheet_csv(run), media_type="text/csv",
        headers={"Content-Disposition": _attachment(fn)},
    )


@app.get("/runs/{run_id}/reference-summary.csv")
def download_reference_summary(run_id: int, op=Depends(auth.current_user),
                               db: Session = Depends(get_session)):
    """Every sample's check against its design, as a CSV (the batch summary)."""
    run = _owned_run(db, run_id, op)
    return Response(services.reference_summary_csv(run), media_type="text/csv",
                    headers={"Content-Disposition":
                             _attachment(f"{_safe_filename(run.name)}_reference_summary.csv")})


RESULTS_COLUMNS = [
    "barcode", "alias", "client", "status", "qc_verdict", "reason", "plasmid_bp",
    "plasmid_bp_range", "other_plasmids", "same_as", "reference", "identity_pct",
    "differences", "what_differs", "reference_check", "error", "validation",
    "validation_reason",
]


def _run_results_csv(run: models.Run, *, public: bool = False) -> str:
    """Every sample of the run, one row each: its verdict and why, the plasmid's size, other
    plasmids in its reads, a sample delivering the same plasmid, and its check against its
    reference. From the console's own rows, so the two can't disagree. Through a share link
    the client column is left blank (it names the owner's customers)."""
    import csv
    import io
    from validation_engine.reference_validation import validation_text, what_differs
    safe = services._sheet_safe
    buf = io.StringIO()
    w = csv.writer(buf)
    # how much of each sample was cut at its cut site, only for a run with one measured, so
    # the file is as before for every other run
    measured = any(s.job and s.job.linearisation for s in run.samples)
    w.writerow(RESULTS_COLUMNS + (LINEARISATION_COLUMNS if measured else []))
    expiry = (_run_expiry_iso(run), _input_expiry_iso(run))
    for s in sorted(run.samples, key=lambda x: x.barcode):
        r = _job_row(s, None, expiry)
        ref = r["ref"] or {}
        extra = _linearisation_cells(s.job) if measured else []
        w.writerow([
            s.barcode, safe(r["alias"] or s.barcode), "" if public else safe(r["client"] or ""),
            r["status"], r["verdict"] or "", safe(r["reason"] or ""), r["length"] or "",
            r["length_range"] or "", safe(r["mix_summary"] or ""), safe(r["same_as"] or ""),
            safe(ref.get("name", "")),
            "" if ref.get("identity") is None else f"{ref['identity']:.3f}",
            "" if ref.get("n_differences") is None else ref["n_differences"],
            safe(what_differs(ref)), ref.get("verdict", ""), safe(r["error"] or ""),
            # 1.3.5: how the plasmid compares with its design, apart from qc_verdict
            (r["validation"] or {}).get("state", ""),
            safe(validation_text(r["validation"])),
        ] + extra)
    return buf.getvalue()


# The results CSV's linearisation columns (information only): the cut site as given, the
# share and its 95% interval in percent, and why there is none.
LINEARISATION_COLUMNS = ["cut_site", "linearised_pct", "linearised_ci_low_pct",
                         "linearised_ci_high_pct", "linearisation"]


def _linearisation_cells(job) -> list:
    """A sample's LINEARISATION_COLUMNS cells; blank without a cut site."""
    try:
        rec = json.loads(job.linearisation) if job and job.linearisation else None
    except (TypeError, ValueError):
        rec = None
    if not rec:
        return [""] * len(LINEARISATION_COLUMNS)
    from validation_engine import linearisation as lin
    pct = ["" if rec.get(k) is None else f"{rec[k] * 100:.1f}"
           for k in ("linearised", "ci_low", "ci_high")]
    words = lin.STATUS_WORDS.get(rec.get("status"), rec.get("status") or "")
    return [services._sheet_safe(rec.get("cut_site") or ""), *pct, words]


@app.get("/runs/{run_id}/results.csv")
def download_run_results(run_id: int, op=Depends(auth.current_user),
                         db: Session = Depends(get_session)):
    """Every sample's results as a CSV, for any run (the reference summary only comes with
    references)."""
    run = _owned_run(db, run_id, op)
    return Response(_run_results_csv(run), media_type="text/csv",
                    headers={"Content-Disposition":
                             _attachment(f"{_safe_filename(run.name)}_results.csv")})


@app.get("/r/run/{share_id}/results.csv")
def public_run_results(share_id: str, request: Request, db: Session = Depends(get_session)):
    """The run share page's results as a CSV."""
    run = _public_run_or_404(db, share_id, request)
    return Response(_run_results_csv(run, public=True), media_type="text/csv",
                    headers={"Content-Disposition":
                             _attachment(f"{_safe_filename(run.name)}_results.csv")})


@app.get("/r/run/{share_id}/reference-summary.csv")
def public_reference_summary(share_id: str, request: Request,
                             db: Session = Depends(get_session)):
    """The run share page's batch summary: what its sample rows already show, as a CSV."""
    run = _public_run_or_404(db, share_id, request)
    return Response(services.reference_summary_csv(run), media_type="text/csv",
                    headers={"Content-Disposition":
                             _attachment(f"{_safe_filename(run.name)}_reference_summary.csv")})


@app.get("/samplesheet/example")
def download_example_samplesheet(op=Depends(auth.current_user)):
    """Download a documented example sample sheet."""
    return Response(
        services.example_samplesheet_csv(), media_type="text/csv",
        headers={"Content-Disposition": 'attachment; filename="example_samplesheet.csv"'},
    )


# --------------------------------------------------------------------------- #
# configurations (operator) - named pipeline settings assignable to samples
# --------------------------------------------------------------------------- #
def _config_form_values(form) -> tuple[dict, int | None]:
    """Parse the config form: {field_key: value} overrides + default_approx_size.

    Raises ValueError (with a friendly, field-named message) on unparseable numeric
    input so the caller can re-render the form as a 400 instead of a 500.
    """
    overrides: dict = {}
    for f in configs_mod.FIELDS:
        if f.kind == "bool":
            overrides[f.key] = f.key in form            # checkbox present = enabled
        else:
            raw = (form.get(f.key) or "").strip()
            if raw != "":
                try:
                    overrides[f.key] = configs_mod.coerce(f, raw)
                except ValueError:
                    raise                                   # coerce names the field and says why
                except TypeError:
                    raise ValueError(f"{getattr(f, 'label', f.key)}: expected a number, got '{raw}'.")
    # A max subsamples below the subsamples per batch is honoured as asked: the assembly loop
    # draws a pool of max_subsamples and its first batch is the smaller of the two.
    approx_raw = (form.get("default_approx_size") or "").strip()
    if not approx_raw:
        return overrides, None
    try:
        approx = float(approx_raw)
        if not math.isfinite(approx):                # int(float('inf')) OverflowErrors -> 500
            raise ValueError
    except (ValueError, OverflowError):
        raise ValueError(f"Default approx size must be a whole number of bp, got '{approx_raw}'.")
    if not services.APPROX_SIZE_MIN <= approx <= services.APPROX_SIZE_MAX:
        raise ValueError(f"Default approx size must be {services.APPROX_SIZE_RANGE} (leave it "
                         "blank to predict the size from the reads).")
    return overrides, int(approx)


def _form_prefill(form) -> dict:
    """Prefill dict for re-rendering the config form after a validation error.

    dict(form) alone omits UNCHECKED checkboxes (an absent checkbox isn't submitted), so
    the template's default-on Report toggles would flip back on. Seed every bool field with
    its actual checked state first, then let the raw submitted values win for the rest.
    """
    bools = {f.key: (f.key in form) for f in configs_mod.FIELDS if f.kind == "bool"}
    return {**bools, **dict(form)}


def _configs_view(request: Request, op, db: Session, *, selected=None, is_new: bool = False,
                  prefill: dict | None = None, prefill_approx: int | None = None,
                  error: str | None = None, status_code: int = 200):
    return templates.TemplateResponse(
        request, "configurations.html",
        {"user": op, "configs": _configs_for(db, op),
         "fields": configs_mod.FIELDS, "sections": configs_mod.SECTIONS,
         "overrides_of": configs_mod.overrides_of,
         "available_choices": configs_mod.available_choices, "help_text": configs_mod.help_text,
         # the built-in default is rendered read-only from the engine's hardcoded values
         "default_values": configs_mod.engine_defaults(), "default_name": configs_mod.DEFAULT_NAME,
         # a built-in (Fast) is read-only too: its values over the default's, what it changes,
         # and what it gives up
         "builtin_values": ({**configs_mod.engine_defaults(),
                             **configs_mod.builtin_settings(selected.builtin)}
                            if selected is not None and selected.builtin else {}),
         "builtin_changed": (configs_mod.builtin_settings(selected.builtin)
                             if selected is not None and selected.builtin else {}),
         "builtin_notes": configs_mod.builtin_notes,
         "selected": selected, "is_new": is_new, "show_default": (not is_new and selected is None),
         # labs.py: a lab's configuration is its managers' and owner's to change
         "can_edit": selected is None or configs_mod.owns_config(db, selected.id, op, manage=True),
         "my_labs": labs_mod.user_labs(db, op.id),
         "prefill": prefill or {}, "prefill_approx": prefill_approx, "error": error},
        status_code=status_code,
    )


def _owned_config(db: Session, config_id: int, user: models.User) -> models.Configuration:
    """Fetch a config and 404 unless *user* may edit it: its owner, a superuser, or a
    manager of the lab it is saved to."""
    cfg = db.get(models.Configuration, config_id)
    if cfg is None or not configs_mod.owns_config(db, config_id, user, manage=True):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "configuration not found")
    return cfg


def _lab_form_value(db: Session, op, lab_id: str) -> int | None:
    try:
        return labs_mod.check_lab_choice(db, op, int(lab_id) if lab_id.strip() else None)
    except ValueError as exc:
        raise HTTPException(status.HTTP_400_BAD_REQUEST, str(exc))


def _owner_only(op, owner_id) -> None:
    """Moving a thing in or out of a lab is its owner's (or a superuser's) call."""
    if not (op.is_superuser or owner_id == op.id):
        raise HTTPException(status.HTTP_403_FORBIDDEN, "only its owner can move it")


@app.post("/runs/{run_id}/lab")
def run_lab_route(run_id: int, lab_id: str = Form(""), return_to: str = Form(""),
                  op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Save a run to one of the owner's labs, or back to the owner alone (with its archived
    copies)."""
    run = _owned_run(db, run_id, op)
    _owner_only(op, run.owner_id)
    lab = _lab_form_value(db, op, lab_id)
    run.lab_id = lab
    for copy in db.scalars(select(models.Run).where(models.Run.archived_of == run.id)).all():
        copy.lab_id = lab
    db.commit()
    return RedirectResponse(_safe_next(return_to, f"/runs/{run_id}"), status_code=303)


@app.post("/references/{set_id}/lab")
def reference_set_lab_route(set_id: int, lab_id: str = Form(""), return_to: str = Form(""),
                            op=Depends(auth.current_user), db: Session = Depends(get_session)):
    rs = db.get(models.ReferenceSet, set_id)
    if not _may_use_set(db, op, rs):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    _owner_only(op, rs.owner_id)
    rs.lab_id = _lab_form_value(db, op, lab_id)
    db.commit()
    return RedirectResponse(_safe_next(return_to, "/references"), status_code=303)


@app.post("/configurations/{config_id}/lab")
def configuration_lab_route(config_id: int, lab_id: str = Form(""), return_to: str = Form(""),
                            op=Depends(auth.current_user), db: Session = Depends(get_session)):
    if not configs_mod.owns_config(db, config_id, op):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "configuration not found")
    cfg = db.get(models.Configuration, config_id)
    if cfg.builtin:                               # the built-in Fast is everyone's
        raise HTTPException(status.HTTP_403_FORBIDDEN, "a built-in configuration has no lab")
    _owner_only(op, cfg.owner_id)
    cfg.lab_id = _lab_form_value(db, op, lab_id)
    db.commit()
    return RedirectResponse(_safe_next(return_to, f"/configurations/{config_id}"),
                            status_code=303)


@app.post("/runs/{run_id}/transfer")
def run_transfer_route(run_id: int, request: Request, email: str = Form(""),
                       op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Give a run to another account (services.transfer_run): its owner or a superuser."""
    run = _owned_run(db, run_id, op)
    _owner_only(op, run.owner_id)
    target = db.scalar(select(models.User).where(
        models.User.email == (email or "").strip().lower()))
    try:
        if target is None or target.banned:
            raise ValueError(f"there is no account {(email or '').strip() or '(blank)'}")
        services.transfer_run(db, run, target, actor=op)
    except ValueError as exc:
        return _run_detail_error(request, op, db, run_id, f"Not transferred: {exc}")
    log.info("run %s transferred by %s", run_id, op.email)
    # a superuser still sees it; the old owner does only if it stayed in a lab of theirs
    return RedirectResponse(f"/runs/{run_id}" if auth.owns_run(run, op) else "/dashboard",
                            status_code=303)


@app.get("/configurations", response_class=HTMLResponse)
def configurations_page(request: Request, op=Depends(auth.current_user), db: Session = Depends(get_session)):
    return _configs_view(request, op, db)          # selected=None → shows the read-only default


@app.get("/configurations/new", response_class=HTMLResponse)
def configurations_new(request: Request, op=Depends(auth.current_user), db: Session = Depends(get_session)):
    prefill, approx = configs_mod.default_prefill(db)     # new config clones the built-in default
    return _configs_view(request, op, db, is_new=True, prefill=prefill, prefill_approx=approx)


@app.get("/configurations/{config_id}", response_class=HTMLResponse)
def configurations_view(config_id: int, request: Request,
                        op=Depends(auth.current_user), db: Session = Depends(get_session)):
    if not configs_mod.owns_config(db, config_id, op):      # a lab member may look
        raise HTTPException(status.HTTP_404_NOT_FOUND, "configuration not found")
    sel = db.get(models.Configuration, config_id)
    return _configs_view(request, op, db, selected=sel)


@app.post("/configurations")
async def create_configuration(request: Request, op=Depends(auth.current_user), db: Session = Depends(get_session)):
    form = await request.form()
    try:
        overrides, approx = _config_form_values(form)     # inside the try: a parse error is a 400, not a 500
        cfg = configs_mod.create_config(db, op.id, form.get("name", ""), overrides, approx, form.get("notes"))
    except ValueError as exc:
        # Prefill from the RAW form (overrides may be unbound if the parse itself raised).
        return _configs_view(request, op, db, is_new=True, prefill=_form_prefill(form),
                             prefill_approx=form.get("default_approx_size"),
                             error=str(exc), status_code=400)
    return RedirectResponse(f"/configurations/{cfg.id}", status_code=302)


@app.post("/configurations/{config_id}")
async def update_configuration(config_id: int, request: Request,
                               op=Depends(auth.current_user), db: Session = Depends(get_session)):
    _owned_config(db, config_id, op)
    form = await request.form()
    try:
        overrides, approx = _config_form_values(form)     # inside the try: a parse error is a 400, not a 500
        configs_mod.update_config(db, config_id, name=form.get("name"), overrides=overrides,
                                  default_approx_size=approx, notes=form.get("notes"))
    except ValueError as exc:
        return _configs_view(request, op, db, selected=db.get(models.Configuration, config_id),
                             prefill=_form_prefill(form), prefill_approx=form.get("default_approx_size"),
                             error=str(exc), status_code=400)
    return RedirectResponse(f"/configurations/{config_id}", status_code=302)


@app.post("/configurations/{config_id}/delete")
def delete_configuration(config_id: int, request: Request,
                         op=Depends(auth.current_user), db: Session = Depends(get_session)):
    _owned_config(db, config_id, op)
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
        {"user": op, "sets": _sets_for(db, op), "my_labs": labs_mod.user_labs(db, op.id),
         "error": error},
        status_code=status_code,
    )


@app.get("/references", response_class=HTMLResponse)
def references_page(request: Request, op=Depends(auth.current_user), db: Session = Depends(get_session)):
    return _refs_page(request, op, db)


@app.post("/references")
async def upload_reference_set(request: Request, op=Depends(auth.current_user),
                               db: Session = Depends(get_session)):
    # The same storage guards as a FASTQ upload: nothing is written while the server is full,
    # and a set counts against the user's quota. Without them one account could fill the
    # volume with 32 MB sets.
    if _storage_full():
        return _refs_page(request, op, db, "The server is nearly full, so uploads are paused. "
                          "Try again later.", status_code=status.HTTP_507_INSUFFICIENT_STORAGE)
    n_sets = db.query(models.ReferenceSet).filter(models.ReferenceSet.owner_id == op.id).count()
    if n_sets >= references_mod.MAX_REF_SETS_PER_USER:
        return _refs_page(request, op, db,
                          f"You have {n_sets} reference sets, the most one account can keep. "
                          "Delete one you no longer need first.", status_code=400)
    form = await request.form()
    cap = references_mod.MAX_REF_SET_BYTES
    quota_left = settings.user_quota_remaining(op.id)
    # bytes left across the whole set (shared by its files): the per-set cap or the user's quota
    budget = min(cap, quota_left)

    # every file under a field is read on its own (a GenBank and a FASTA file together used
    # to be joined into one text and refused), in chunks against a byte budget the fields share
    shared = [budget]

    async def _texts(field):
        return await _read_form_texts(form, field, shared, cap, quota_left)

    try:
        full_texts = await _texts("full_fasta")
        if not full_texts:
            return _refs_page(request, op, db, "At least one full-reference FASTA file is required.", status_code=400)
        primers = await _texts("primers_tsv")
        references_mod.create_set(db, op.id, form.get("name", ""), form.get("notes"),
                                  full_texts, await _texts("insert_fasta"),
                                  "\n".join(primers) if primers else None)
    except _UploadRejected as exc:
        return _refs_page(request, op, db, exc.detail, status_code=exc.status_code)
    except ValueError as exc:
        return _refs_page(request, op, db, str(exc), status_code=400)
    return RedirectResponse("/references", status_code=302)


@app.post("/references/{set_id}/delete")
def delete_reference_set(set_id: int, op=Depends(auth.current_user),
                         db: Session = Depends(get_session)):
    rs = db.get(models.ReferenceSet, set_id)
    if rs is not None and not _may_use_set(db, op, rs, manage=True):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")   # not yours
    references_mod.delete_set(db, set_id)
    return RedirectResponse("/references", status_code=302)


@app.get("/samples/{sample_id}/validate", response_class=HTMLResponse)
def validate_pick(sample_id: int, request: Request, op=Depends(auth.current_user),
                  db: Session = Depends(get_session)):
    sample = _owned_sample(db, sample_id, op)
    return templates.TemplateResponse(
        request, "validate_pick.html",
        {"user": op, "sample": sample,
         "sets": _sets_for(db, op), "error": None},
    )


@app.post("/samples/{sample_id}/validate")
def validate_run(sample_id: int, request: Request, op=Depends(auth.current_user),
                 set_id: str = Form(""), reference_id: str = Form(""),
                 db: Session = Depends(get_session)):
    """Validate a finished sample against a whole set (the best match) or one design."""
    sample = _owned_sample(db, sample_id, op)

    def _err(msg):
        return templates.TemplateResponse(
            request, "validate_pick.html",
            {"user": op, "sample": sample,
             "sets": _sets_for(db, op), "error": msg},
            status_code=400)

    if reference_id.strip():
        ref = (db.get(models.Reference, int(reference_id)) if reference_id.strip().isdigit()
               else None)
        if ref is None or not _may_use_set(db, op, ref.ref_set):
            return _err("Design not found.")
        try:
            references_mod.start_reference_validation(db, sample_id, ref.id)
        except ValueError as exc:
            return _err(str(exc))
        return RedirectResponse(f"/samples/{sample_id}/reference-validation", status_code=302)
    if not set_id.strip() or not set_id.strip().isdigit():
        return _err("Pick a reference set, or one design, to validate against.")
    rs = db.get(models.ReferenceSet, int(set_id))
    if rs is None or not _may_use_set(db, op, rs):
        return _err("Reference set not found.")          # not yours / doesn't exist
    try:
        references_mod.start_set_validation(db, sample_id, int(set_id))
    except ValueError as exc:
        return _err(str(exc))
    return RedirectResponse(f"/samples/{sample_id}/reference-validation", status_code=302)


@app.get("/samples/{sample_id}/reference-validation", response_class=HTMLResponse)
def ref_validation_list(sample_id: int, request: Request, op=Depends(auth.current_user),
                        db: Session = Depends(get_session)):
    sample = _owned_sample(db, sample_id, op)
    vals = (db.query(models.RefValidation).filter_by(sample_id=sample_id)
            .order_by(models.RefValidation.created_at.desc()).all())
    return templates.TemplateResponse(
        request, "ref_validation.html", {"user": op, "sample": sample, "validations": vals},
    )


def _ref_base(sample_id: int, share: str | None) -> str:
    """Where a sample's reference validations live: the owner's routes, or a no-login
    sample's share-link routes (``share`` = its public_id)."""
    return f"/r/{share}/reference-validation" if share else f"/samples/{sample_id}/reference-validation"


def _ref_report_nav(sample_id: int, alias: str, validation_id: int | None = None,
                    share: str | None = None) -> str:
    base = _ref_base(sample_id, share)
    back = f"/r/{share}/validate" if share else base
    save = (f'<a href="{base}/{validation_id}/report.html">Save HTML</a>'
            if validation_id is not None else '')
    assembly = f"/r/{share}" if share else f"/samples/{sample_id}/report"
    return (
        '<div class="pv-rnav">'
        f'<a class="pv-back" href="{back}">&larr; Validations</a>'
        f'<span class="pv-name">{escape(alias)}</span>'
        '<span class="pv-sp"></span>'
        f'<a href="{assembly}">Open the assembly report</a>'
        '<button type="button" onclick="window.print()">Print / PDF</button>'
        f'{save}</div>'
        '<style>.pv-rnav{position:sticky;top:0;z-index:9999;display:flex;align-items:center;gap:12px;'
        'padding:9px 18px;background:#0B6E64;color:#fff;font:600 13px system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}'
        '.pv-rnav .pv-sp{flex:1}.pv-rnav .pv-name{opacity:.9;font-weight:500}'
        '.pv-rnav a,.pv-rnav button{color:#fff;text-decoration:none;background:#ffffff26;border:1px solid #ffffff40;'
        'padding:5px 12px;border-radius:7px;font:inherit;font-size:12px;cursor:pointer}'
        '.pv-rnav .pv-back{background:none;border:none;padding:5px 0}'
        '@media print{.pv-rnav{display:none!important}}</style>'
    )


_REF_STEPS = ["Locate assembly", "Align to references", "Score & pick best match",
              "What each difference does", "Build report"]


def _ref_live_shell(sample_id: int, validation_id: int, alias: str, barcode: str,
                    status_: str, error: str | None, share: str | None = None) -> str:
    """A live-updating shell shown while a validation runs - a stepper (like the main
    report) that polls status and loads the finished report when it's done."""
    data_url = f"{_ref_base(sample_id, share)}/{validation_id}/report-data"
    steps = "".join(f'<div class="rs-step" data-i="{i}"><i class="rs-node"></i>'
                    f'<span class="rs-lbl">{escape(s)}</span></div>'
                    for i, s in enumerate(_REF_STEPS))
    errbox = (f'<div class="rs-err">Validation failed: '
              f'{escape(jobs.public_error(error) or "unknown error")}</div>'
              if status_ == models.JOB_ERROR else "")
    # values inside the script below are JS string literals, not HTML
    st_js, url_js = reporting.js_literal(status_), reporting.js_literal(data_url)
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>PlasValidate · Validating · {escape(alias)}</title>
<style>body{{margin:0;background:#F5F8F7;font-family:system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;color:#12201E}}
.wrap{{max-width:640px;margin:0 auto;padding:40px 24px}}
.card{{background:#fff;border:1px solid #DBE6E3;border-radius:14px;padding:28px 30px;box-shadow:0 18px 44px -28px #0b201c26}}
.eyebrow{{font-size:11px;letter-spacing:.16em;text-transform:uppercase;color:#0A544C;font-weight:600}}
h1{{font-size:22px;margin:8px 0 4px}}.sub{{color:#5C6E6B;font-size:13.5px;margin:0 0 20px}}
.rs-step{{display:flex;align-items:center;gap:12px;padding:7px 0}}
.rs-node{{width:12px;height:12px;border-radius:50%;background:#C7D6D2;flex-shrink:0}}
.rs-step.active .rs-node{{background:#0B6E64;box-shadow:0 0 0 4px #E4EEEC;animation:pulse 1.1s infinite}}
.rs-step.done .rs-node{{background:#1E8A5A}}
.rs-lbl{{font-size:13.5px;color:#5C6E6B}}.rs-step.active .rs-lbl,.rs-step.done .rs-lbl{{color:#12201E;font-weight:500}}
@keyframes pulse{{0%,100%{{box-shadow:0 0 0 4px #E4EEEC}}50%{{box-shadow:0 0 0 7px #e4eeec80}}}}
.rs-err{{margin-top:16px;background:#F7E7E4;color:#C0392B;border-radius:9px;padding:11px 14px;font-size:13px}}
.rs-spin{{display:inline-block;width:14px;height:14px;border:2px solid #C7D6D2;border-top-color:#0B6E64;border-radius:50%;animation:spin .8s linear infinite;vertical-align:middle;margin-right:8px}}
@keyframes spin{{to{{transform:rotate(360deg)}}}}</style></head><body>
{_ref_report_nav(sample_id, alias, share=share)}
<div class="wrap"><div class="card">
<div class="eyebrow">Reference validation</div><h1>{escape(alias)}</h1>
<p class="sub"><span class="rs-spin" id="rs-spin"></span><span id="rs-status">{escape(status_)}</span> · {escape(barcode)}</p>
<div id="rs-steps">{steps}</div>{errbox}
</div></div>
<script>
var STATUS_STEP={{queued:0,running:2,done:5,error:0}};
function paint(st){{
  var done=STATUS_STEP[st]!=null?STATUS_STEP[st]:1;
  document.querySelectorAll('.rs-step').forEach(function(el){{
    var i=+el.getAttribute('data-i');el.className='rs-step'+(i<done?' done':(i===done&&st==='running'?' active':''));
  }});
  document.getElementById('rs-status').textContent=st;
  if(st==='done'||st==='error')document.getElementById('rs-spin').style.display='none';
}}
paint({st_js});
function poll(){{fetch({url_js},{{cache:'no-store'}}).then(function(r){{return r.json();}}).then(function(d){{
  paint(d.status);
  if(d.status==='done'){{window.location.reload();return;}}
  if(d.status==='error'){{return;}}
  setTimeout(poll,1500);
}}).catch(function(){{setTimeout(poll,2500);}});}}
if({st_js}!=='done'&&{st_js}!=='error')poll();
</script></body></html>"""


@app.get("/samples/{sample_id}/reference-validation/{validation_id}/report", response_class=HTMLResponse)
def ref_validation_report(sample_id: int, validation_id: int, op=Depends(auth.current_user),
                          db: Session = Depends(get_session)):
    """The reference-validation report - a live stepper while it runs, the baked
    self-contained report once done (rebuilt from stored metrics if the file is missing)."""
    sample = _owned_sample(db, sample_id, op)
    v = db.get(models.RefValidation, validation_id)
    if v is None or v.sample_id != sample_id:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "validation not found")

    if v.status != models.JOB_DONE:
        return HTMLResponse(_ref_live_shell(
            sample_id, validation_id, sample.alias or sample.barcode, sample.barcode,
            v.status, v.error))

    html = _ref_report_html(sample, v)
    nav = _ref_report_nav(sample_id, sample.alias or sample.barcode, validation_id)
    html = html.replace("<body>", "<body>" + nav, 1) if "<body>" in html else nav + html
    return HTMLResponse(html)


def _ref_report_html(sample: models.Sample, v: "models.RefValidation") -> str:
    """The self-contained reference-validation report HTML (the baked file if present, else
    rebuilt from the stored metrics). No portal nav - safe to download and open offline."""
    if v.report_path and Path(v.report_path).exists():
        return Path(v.report_path).read_text(encoding="utf-8")
    from . import refreport
    check = None
    if v.details:
        try:
            check = json.loads(v.details)
        except ValueError:
            check = None
    anonymous = services.is_anonymous_run(sample.run)
    return refreport.build_ref_report({
        "check": check,
        "sample_alias": sample.alias, "sample_barcode": sample.barcode,
        "reference_name": v.ref_name or "-", "verdict": v.verdict,
        "set_name": None if anonymous else v.ref_set_name,
        "identity": v.identity, "assembly_len": None,
        "reference_len": v.ref_length,
        "snps": v.n_snp, "indel_bp": v.indel_bp,
        "created_at": v.created_at.strftime("%Y-%m-%d %H:%M UTC") if v.created_at else "",
        "candidates": [{"name": c.reference.name if c.reference else "-",
                        "identity": c.identity, "chosen": c.is_best, "kind": "",
                        "differences": None, "more": None, "ref_covered": None,
                        "length": c.reference.full_length if c.reference else None}
                       for c in v.candidates],
    })


@app.get("/samples/{sample_id}/reference-validation/{validation_id}/report.html",
         response_class=HTMLResponse)
def ref_validation_report_html(sample_id: int, validation_id: int,
                               op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Download the finished reference-validation report as a self-contained HTML file."""
    sample = _owned_sample(db, sample_id, op)
    v = db.get(models.RefValidation, validation_id)
    if v is None or v.sample_id != sample_id:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "validation not found")
    if v.status != models.JOB_DONE:
        raise HTTPException(status.HTTP_409_CONFLICT, "validation not finished")
    fn = f"{_safe_filename(sample.alias or sample.barcode)}.reference_validation.html"
    return HTMLResponse(
        _ref_report_html(sample, v),
        headers={"Content-Disposition": _attachment(fn)},
    )


# A validation's downloads, written beside its report (jobs._bake_validation):
# route name -> (file suffix, download suffix, media type).
_REF_DOWNLOADS = {
    "differences.csv": (".differences.csv", "differences.csv", "text/csv"),
    "variants.vcf": (".vcf", "variants.vcf", "text/plain"),
    "marked.gbk": (".gbk", "differences.gbk", "text/plain"),
    "design.gbk": (".design.gbk", "design.gbk", "text/plain"),   # a GenBank design's own
}


def _ref_download(sample: models.Sample, v: "models.RefValidation", name: str) -> Response:
    if name not in _REF_DOWNLOADS or v.status != models.JOB_DONE:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    # only a file this validation wrote and listed (a file under a reused id is not its own)
    try:
        listed = (json.loads(v.details or "{}") or {}).get("downloads") or []
    except ValueError:
        listed = []
    if name not in listed:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    suffix, out, media = _REF_DOWNLOADS[name]
    path = settings.user_refval_dir(sample.run.owner_id) / f"{v.id}{suffix}"
    if not path.is_file():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    ref = _safe_filename(v.ref_name) if v.ref_name else "reference"
    fn = f"{_safe_filename(sample.alias or sample.barcode)}.{ref}.{out}"
    return Response(path.read_text(encoding="utf-8"), media_type=media,
                    headers={"Content-Disposition": _attachment(fn)})


@app.get("/samples/{sample_id}/reference-validation/{validation_id}/download/{name}")
def ref_validation_download(sample_id: int, validation_id: int, name: str,
                            op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """A validation's differences as a CSV, its VCF, or the clone's GenBank with them marked."""
    if name not in _REF_DOWNLOADS:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    sample = _owned_sample(db, sample_id, op)
    v = db.get(models.RefValidation, validation_id)
    if v is None or v.sample_id != sample_id:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "validation not found")
    return _ref_download(sample, v, name)


@app.get("/samples/{sample_id}/reference-validation/{validation_id}/report-data")
def ref_validation_report_data(sample_id: int, validation_id: int,
                               op=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Live status for the validation report shell."""
    _owned_sample(db, sample_id, op)
    v = db.get(models.RefValidation, validation_id)
    if v is None or v.sample_id != sample_id:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "validation not found")
    return JSONResponse({
        "status": v.status, "done": v.status == models.JOB_DONE,
        "error": jobs.public_error(v.error),
        "verdict": v.verdict, "identity": v.identity,
        "reference": v.ref_name,
    })


@app.post("/samples/{sample_id}/assign")
def assign(
    sample_id: int,
    op=Depends(auth.current_user),
    client: str = Form(""),
    db: Session = Depends(get_session),
):
    _owned_sample(db, sample_id, op)
    sample = services.assign_client(db, sample_id, client)
    return RedirectResponse(f"/runs/{sample.run_id}", status_code=302)


# --------------------------------------------------------------------------- #
# client
# --------------------------------------------------------------------------- #
@app.get("/portal", response_class=HTMLResponse)
def portal(request: Request, user=Depends(auth.current_user)):
    # Single flat role now - the dashboard IS everyone's view (scoped to their own runs).
    return RedirectResponse("/dashboard", status_code=302)


# --------------------------------------------------------------------------- #
# shared: report + downloads (access-checked)
# --------------------------------------------------------------------------- #
def _safe_filename(name: str) -> str:
    return "".join(c if (c.isalnum() or c in "._-") else "_" for c in (name or "sample"))


def _attachment(filename: str) -> str:
    """A Content-Disposition value for *filename* that every client can parse.

    Header values go out as latin-1, so a plasmid name such as "pUC19-ΔlacZ" written straight
    into ``filename="..."`` made the response fail, and a quote or CR/LF would break the header.
    The plain ``filename`` is an ASCII-only fallback; the exact name rides in RFC 5987
    ``filename*``, which browsers prefer when present."""
    fallback = "".join(c if (c.isascii() and (c.isalnum() or c in "._-")) else "_"
                       for c in filename) or "download"
    value = f'attachment; filename="{fallback}"'
    if fallback != filename:
        value += f"; filename*=UTF-8''{quote(filename, safe='')}"
    return value


def _deliverables_dir(sample: models.Sample) -> Path | None:
    """Resolve a sample's persistent deliverables dir defensively.

    Prefer the job's recorded ``deliverables_path``, but fall back to the deterministic
    ``deliverables/run<id>/<barcode>`` location. The DB column can be empty (a job that
    wasn't re-committed after a requeue, or an older row) while the FASTA/GBK are sitting
    on disk - without this fallback the export silently ships a report-only zip.

    The recorded path is used only if it lies inside the run owner's deliverables tree (where
    every deliverable is written, archived re-runs included): downloads, the NGINX redirect
    and exports all read from here, and an export zips every file in the directory.
    """
    root = settings.user_deliverables_dir(sample.run.owner_id)
    job = sample.job
    if job and job.deliverables_path:
        p = Path(job.deliverables_path)
        if p.is_dir() and _is_within(p, root):
            return p
    p = root / f"run{sample.run_id}" / sample.barcode
    return p if p.is_dir() else None


def _is_within(path: Path, root: Path) -> bool:
    """True if *path* resolves to *root* or somewhere below it (symlinks followed)."""
    try:
        path.resolve().relative_to(root.resolve())
        return True
    except (ValueError, OSError):
        return False


def _sample_link_base(sample_id: int, public_id: str | None) -> str:
    """The URL prefix for a sample's report/download routes: the owner-gated ``/samples/<id>``
    for a logged-in view, or the per-report token root ``/r/<public_id>`` for a share link.
    The share token addresses one sample directly, so there is no ``/s/<id>`` segment."""
    return f"/r/{public_id}" if public_id else f"/samples/{sample_id}"


def _publicise_html(html: str, sample_id: int, public_id: str | None) -> str:
    """Rewrite a baked report's own in-page links to the token routes for a share view.

    A finished ``report.html`` is baked with ``/samples/<id>/...`` links (download +
    size-candidate). On a share link there's no session, so those owner-gated URLs would
    404; rewriting the exact ``/samples/<id>/`` prefix to ``/r/<public_id>/`` points them at
    the read/download-only per-report token routes instead. Scoped to this one sample id, so
    it never rewrites another sample's links (and the token exposes only this sample anyway).
    No-op for the owner view (``public_id is None``)."""
    if not public_id:
        return html
    return html.replace(f"/samples/{sample_id}/", f"/r/{public_id}/")


def _inject_report_nav(html: str, sample: models.Sample, size: int | None = None,
                       public_id: str | None = None) -> str:
    """Prepend a portal nav bar (with export actions) to a self-contained report.

    The report is its own HTML document, so we inject a sticky bar + styles right
    after <body>. Hidden when printing. When ``size`` is given the report is one
    candidate size from the multi-size fan-out, so the export actions scope to THAT
    size (its own report) rather than the sample's chosen-plasmid bundle.

    ``public_id`` renders the login-free SHARE variant: actions point at the per-report token
    routes, the owner's dashboard back-link is dropped (a share link exposes ONE report - it
    has no parent listing to return to), and a ``noindex`` meta is injected so the shared page
    is never search-indexed (belt-and-braces over the ``X-Robots-Tag`` header the ``/r/``
    middleware sets)."""
    sid = sample.id
    base = _sample_link_base(sid, public_id)
    name = escape(sample.alias or sample.barcode) + (f" · {size:,} bp" if size is not None else "")
    if size is not None:
        # Export just THIS candidate size - its own deliverables bundle, not the sample's
        # chosen-plasmid bundle.
        actions = f'<a href="{base}/size/{size}/export">Export</a>'
    else:
        actions = (f'<a href="{base}/report.html">Save HTML</a>'
                   f'<a href="{base}/export">Export all</a>')
        if (public_id and sample.job and sample.job.status == models.JOB_DONE
                and services.is_anonymous_run(sample.run)):
            actions = f'<a href="/r/{public_id}/validate">Validate against a design</a>' + actions
    # Share view: a per-report token has no run listing to go "back" to, so drop the back-link
    # entirely. Owner view keeps the dashboard back-link.
    back = '' if public_id else '<a class="pv-back" href="/dashboard">&larr; Back</a>'
    nav = (
        '<div class="pv-rnav">'
        f'{back}'
        f'<span class="pv-name">{name}</span>'
        '<span class="pv-sp"></span>'
        '<button type="button" onclick="window.print()">Print / PDF</button>'
        f'{actions}'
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
    if public_id:
        meta = '<meta name="robots" content="noindex, nofollow">'
        if "</head>" in html:
            html = html.replace("</head>", meta + "</head>", 1)
        else:
            nav = meta + nav
    return html.replace("<body>", "<body>" + nav, 1) if "<body>" in html else nav + html


def _static_report_html(sample: models.Sample) -> str:
    """A self-contained, data-baked report (finished bake if present, else a live snapshot)."""
    job = sample.job
    ddir = _deliverables_dir(sample)
    if job and job.status == models.JOB_DONE and ddir:
        baked = ddir / "report.html"
        if baked.exists():
            html = reporting.with_crosscheck(baked.read_text(encoding="utf-8"),
                                             _crosscheck_json(sample))
            # a comparison made since the bake (its links are hidden in a saved file)
            return reporting.with_validation(html, _validation_info(sample, None))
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


def _run_reference_validation(sample: models.Sample) -> "models.RefValidation | None":
    """The sample's latest validation against the design the run checked it against (the
    run's set, for the closest; the chosen design), done first, else one still on its way."""
    run = sample.run
    if run is None or run.ref_set_id is None or sample.reference_mode == models.REF_NONE:
        return None
    db = object_session(sample)
    q = db.query(models.RefValidation).filter(models.RefValidation.sample_id == sample.id)
    if sample.reference_mode == models.REF_CHOSEN and sample.reference_id:
        q = q.filter(models.RefValidation.reference_id == sample.reference_id,
                     models.RefValidation.set_id.is_(None))
    else:
        q = q.filter(models.RefValidation.set_id == run.ref_set_id)
    vals = q.order_by(models.RefValidation.created_at.desc()).all()
    # one made before the sample's latest run validated the assembly that run replaced
    started = sample.job.started_at if sample.job else None
    if started is not None:
        def _aware(t):
            return t if t is None or t.tzinfo else t.replace(tzinfo=dt.timezone.utc)
        vals = [x for x in vals if x.created_at is None or _aware(x.created_at) >= _aware(started)]
    live = (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING)
    return (next((v for v in vals if v.status == models.JOB_DONE), None)
            or next((v for v in vals if v.status in live), None))


def _validation_info(sample: models.Sample, public_id: str | None) -> dict | None:
    """What the report's reference summary links to (reporting.with_validation): the
    sample's validation report against the run's design, or a one-click one. The owner's
    view and a no-login run's share link only: a signed-in run's share link is read-only
    and its validation reports are the owner's."""
    run = sample.run
    if run is None:
        return None
    anonymous = services.is_anonymous_run(run)
    # a signed-in run's share links see its validation reports only when the owner shares
    # them, and never offer to make one
    read_only = bool(public_id) and not anonymous
    if read_only and not run.share_validations:
        return None
    if run.ref_set_id is None or sample.reference_mode == models.REF_NONE:
        info = _no_reference_info(sample, public_id)
        return None if read_only and info and info["state"] == "compare" else info
    v = _run_reference_validation(sample)
    if v is not None:
        url = (f"/r/{public_id}/reference-validation/{v.id}" if public_id
               else f"/samples/{sample.id}/reference-validation/{v.id}/report")
        return {"state": "done" if v.status == models.JOB_DONE else "running", "url": url}
    if read_only or not (sample.job and sample.job.status == models.JOB_DONE):
        return None
    return {"state": "none",
            "make_url": (f"/demo/validate/{public_id}" if public_id
                         else f"/samples/{sample.id}/validate-run-reference")}


def _no_reference_info(sample: models.Sample, public_id: str | None) -> dict | None:
    """For a finished sample checked against no reference: its newest comparison made since
    (the report draws it, so it doesn't go on saying nothing was compared), else a link to
    make one."""
    if not (sample.job and sample.job.status == models.JOB_DONE):
        return None
    db = object_session(sample)
    v = None
    if db is not None:
        def _aware(t):
            return t if t is None or t.tzinfo else t.replace(tzinfo=dt.timezone.utc)
        started = _aware(sample.job.started_at)
        # not one made before the sample's latest run (it compared the assembly replaced)
        for cand in db.scalars(select(models.RefValidation).where(
                models.RefValidation.sample_id == sample.id,
                models.RefValidation.status == models.JOB_DONE)
                .order_by(models.RefValidation.id.desc())):
            if started is None or cand.created_at is None or _aware(cand.created_at) >= started:
                v = cand
                break
    if v is None:
        return {"state": "compare", "url": (f"/r/{public_id}/validate" if public_id
                                            else f"/samples/{sample.id}/validate")}
    try:
        details = json.loads(v.details or "{}") or {}
    except ValueError:
        details = {}
    n_diff = len(details.get("differences") or []) if details else None
    return {"state": "later", "name": v.ref_name, "identity": v.identity,
            "n_differences": n_diff, "verdict": v.verdict,
            # 1.3.5: the report shows its Validation, not the old verdict
            "validation": _refval_validation(v),
            "when": v.created_at.strftime("%d %b %Y") if v.created_at else "",
            "url": (f"/r/{public_id}/reference-validation/{v.id}" if public_id
                    else f"/samples/{sample.id}/reference-validation/{v.id}/report")}


def _start_run_validation(db: Session, sample: models.Sample) -> "models.RefValidation":
    """Validate a finished sample against the design its run checked it against: the run's
    set (the closest) or the chosen design. Raises ValueError (fixed text) when it can't."""
    run = sample.run
    if not (sample.job and sample.job.status == models.JOB_DONE
            and references_mod.assembly_path(sample) is not None):
        raise ValueError("This sample hasn't finished, so there is no sequence to validate yet.")
    low = services.is_anonymous_run(run)
    if (sample.reference_mode == models.REF_CHOSEN and sample.reference is not None
            and sample.reference.set_id == run.ref_set_id):
        return references_mod.start_reference_validation(db, sample.id, sample.reference_id,
                                                         low_priority=low)
    return references_mod.start_set_validation(db, sample.id, run.ref_set_id, low_priority=low)


@app.post("/samples/{sample_id}/validate-run-reference")
def validate_run_reference(sample_id: int, request: Request, op=Depends(auth.current_user),
                           db: Session = Depends(get_session)):
    """One click from the report's reference summary: the validation report against the
    run's design, or the one already made (never a second copy)."""
    sample = _owned_sample(db, sample_id, op)
    if sample.run.ref_set_id is None or sample.reference_mode == models.REF_NONE:
        return RedirectResponse(f"/samples/{sample_id}/validate", status_code=303)
    v = _run_reference_validation(sample)
    if v is None:
        try:
            v = _start_run_validation(db, sample)
        except ValueError as exc:
            raise HTTPException(status.HTTP_409_CONFLICT, str(exc))
    return RedirectResponse(f"/samples/{sample_id}/reference-validation/{v.id}/report",
                            status_code=303)


def _render_report(sample: models.Sample, *, public_id: str | None = None) -> HTMLResponse:
    """Serve a sample's report - baked file if finished, else a live-polling shell. Shared by
    the owner route and the ``/r/`` share route; ``public_id`` scopes every link + the live
    poll URL to the token routes and switches on the un-indexable share chrome."""
    job = sample.job
    if job is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "report not found")
    ddir = _deliverables_dir(sample)
    if job.status in (models.JOB_DONE, models.JOB_ERROR) and ddir and (ddir / "report.html").exists():
        html = (ddir / "report.html").read_text(encoding="utf-8")
        html = reporting.with_crosscheck(html, _crosscheck_json(sample))
        html = _publicise_html(html, sample.id, public_id)
        html = reporting.with_validation(html, _validation_info(sample, public_id))
        html = reporting.with_goto(html)
    else:
        # Queued or running (or a finished job whose bake is missing): serve the live-polling
        # shell, which shows progress and swaps itself to the full report the moment it is
        # ready. A freshly queued sample run lands here, so the visitor sees a progress page
        # rather than a raw "report not ready" error.
        live_url = (f"/r/{public_id}/report-data" if public_id
                    else f"/api/samples/{sample.id}/report-data")
        html = reporting.build_live_shell(live_url)
    return HTMLResponse(_inject_report_nav(html, sample, public_id=public_id))


def _render_size_report(sample: models.Sample, size: int, *,
                        public_id: str | None = None) -> HTMLResponse:
    """One candidate size's own baked report (from the multi-size fan-out). Owner-keyed
    storage: the file is read from the run owner's deliverables tree regardless of path."""
    path = (settings.user_deliverables_dir(sample.run.owner_id) / f"run{sample.run_id}"
            / sample.barcode / f"size_{size}" / "report.html")
    if not path.exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "size report not found")
    html = _publicise_html(path.read_text(encoding="utf-8"), sample.id, public_id)
    return HTMLResponse(_inject_report_nav(html, sample, size=size, public_id=public_id))


@app.get("/samples/{sample_id}/report", response_class=HTMLResponse)
def report(sample_id: int, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    return _render_report(sample)


@app.get("/samples/{sample_id}/size/{size}/report", response_class=HTMLResponse)
def size_candidate_report(sample_id: int, size: int, user=Depends(auth.current_user),
                          db: Session = Depends(get_session)):
    """One candidate size's own baked report (from the multi-size fan-out)."""
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    return _render_size_report(sample, size)


def _zip_download(zs: ZipStream, filename: str) -> StreamingResponse:
    """Stream a ZipStream to the client as it is produced - first byte goes out fast and
    server RAM stays bounded no matter how big the archive is - with the same attachment
    headers and application/zip media type the old in-memory zips used."""
    return StreamingResponse(
        zs, media_type="application/zip",
        headers={"Content-Disposition": _attachment(filename)},
    )


def _add_sample_bundle(zs: ZipStream, sample: models.Sample, folder: str, *,
                       with_validations: bool = True) -> None:
    """Add one sample's baked report + its other deliverables under `folder/` in the stream.
    Members are registered lazily (files are read during streaming, not now), mirroring the
    old writestr(report.html)+write(deliverables) pairing exactly."""
    ddir = _deliverables_dir(sample)
    # marked as a bundle: opened from the unpacked folder, it links to the files beside it.
    # (Read into memory per sample; a run export streams one sample's report at a time.)
    zs.add(reporting.as_bundle(_static_report_html(sample)).encode("utf-8"),
           f"{folder}/report.html")
    if ddir:
        for f in sorted(ddir.iterdir()):
            if f.is_file() and f.name != "report.html":
                zs.add_path(f, f"{folder}/{f.name}")
        # the one summary of support/ that is a deliverable: the second version's (1.3.4)
        version = ddir / "support" / "second_version_summary.tsv"
        if version.is_file():
            zs.add_path(version, f"{folder}/support/{version.name}")
    if with_validations:
        _add_validations(zs, sample, folder)


def _add_validations(zs: ZipStream, sample: models.Sample, folder: str) -> None:
    """The sample's finished validation reports, with their downloads, under
    ``folder/validation/`` (one per design checked, in its own folder when there are
    several)."""
    db = object_session(sample)
    if db is None:
        return
    done = db.scalars(select(models.RefValidation).where(
        models.RefValidation.sample_id == sample.id,
        models.RefValidation.status == models.JOB_DONE).order_by(models.RefValidation.id)).all()
    for i, v in enumerate(done, 1):
        sub = (f"{folder}/validation" if len(done) == 1 else
               f"{folder}/validation_{i}_{_safe_filename(v.ref_name or 'reference')}")
        zs.add(_ref_report_html(sample, v).encode("utf-8"), f"{sub}/report.html")
        try:
            listed = (json.loads(v.details or "{}") or {}).get("downloads") or []
        except ValueError:
            listed = []
        for name in listed:
            if name not in _REF_DOWNLOADS:
                continue
            suffix, out, _media = _REF_DOWNLOADS[name]
            path = settings.user_refval_dir(sample.run.owner_id) / f"{v.id}{suffix}"
            if path.is_file():
                zs.add_path(path, f"{sub}/{out}")


def _export_size(sample: models.Sample, size: int) -> StreamingResponse:
    """Zip ONE candidate size's report + deliverables. Owner-keyed storage."""
    sdir = (settings.user_deliverables_dir(sample.run.owner_id) / f"run{sample.run_id}"
            / sample.barcode / f"size_{size}")
    if not sdir.is_dir() or not any(sdir.iterdir()):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "size export not found")
    stem = f"{_safe_filename(sample.alias or sample.barcode)}.{size}bp"
    zs = ZipStream(compress_type=ZIP_DEFLATED)
    for f in sorted(sdir.iterdir()):
        if f.is_file():
            zs.add_path(f, f"{stem}/{f.name}")
    return _zip_download(zs, f"{stem}_validation.zip")


def _download_report_html(sample: models.Sample) -> HTMLResponse:
    """The self-contained, interactive report as an attachment (data baked in, works offline)."""
    fn = f"{_safe_filename(sample.alias or sample.barcode)}.report.html"
    return HTMLResponse(
        _static_report_html(sample),
        headers={"Content-Disposition": _attachment(fn)},
    )


def _shares_validations(run: models.Run) -> bool:
    """A run's share links may carry its validation reports: a no-login run's, or the
    owner has said so."""
    return services.is_anonymous_run(run) or bool(run.share_validations)


def _export_sample(sample: models.Sample, *, shared: bool = False) -> StreamingResponse:
    """Zip a sample's report + all deliverables (FASTA, annotations, VCF, QC). Through a
    share link (*shared*) the validation reports come only when the run shares them."""
    stem = _safe_filename(sample.alias or sample.barcode)
    zs = ZipStream(compress_type=ZIP_DEFLATED)
    _add_sample_bundle(zs, sample, stem,
                       with_validations=not shared or _shares_validations(sample.run))
    return _zip_download(zs, f"{stem}_validation.zip")


def _export_run(run: models.Run, *, shared: bool = False) -> StreamingResponse:
    """Zip every finished sample in a run - each sample's report + deliverables, one folder
    per sample."""
    zs = ZipStream(compress_type=ZIP_DEFLATED)
    n = 0
    folders = []
    for sample in sorted(run.samples, key=lambda x: x.barcode):
        job = sample.job
        if job is None or not job.is_viewable:
            continue
        alias = _safe_filename(sample.alias) if sample.alias else ""
        folder = f"{sample.barcode}_{alias}" if alias else sample.barcode
        try:
            _add_sample_bundle(zs, sample, folder,
                               with_validations=not shared or _shares_validations(run))
            folders.append((sample, folder))
            n += 1
        except Exception:
            log.warning("run export: skipped sample %s", sample.id)
    if n == 0:
        raise HTTPException(status.HTTP_409_CONFLICT, "no finished samples to export")
    zs.add(_run_results_csv(run, public=shared).encode("utf-8"), "results.csv")
    zs.add(_export_index_html(run, folders).encode("utf-8"), "index.html")
    rname = _safe_filename(run.name or f"run{run.id}")
    return _zip_download(zs, f"{rname}_all_validations.zip")


def _export_index_html(run: models.Run, folders: list[tuple]) -> str:
    """A page at the top of a run's export linking each sample's report (works offline)."""
    rows = "".join(
        f'<tr><td><a href="{quote(folder)}/report.html">{escape(s.barcode)}</a></td>'
        f"<td>{escape(s.alias or '')}</td><td>{escape((s.job.verdict if s.job else '') or '')}</td>"
        f"<td>{escape((s.job.verdict_reason if s.job else '') or '')}</td></tr>"
        for s, folder in folders)
    title = "PlasValidate · " + escape(run.name or f"run {run.id}")
    return ("<!doctype html><html><head><meta charset='utf-8'><title>" + title + "</title>"
            "<style>body{font:14px system-ui,sans-serif;margin:24px}table{border-collapse:"
            "collapse}td,th{border-bottom:1px solid #ddd;padding:6px 10px;text-align:left}"
            "</style></head><body><h1>" + title + "</h1><p>Each sample's report, and "
            "<a href='results.csv'>results.csv</a> with every sample in one table.</p>"
            "<table><thead><tr><th>Sample</th><th>Alias</th><th>Verdict</th><th>Why</th></tr>"
            "</thead><tbody>" + rows + "</tbody></table></body></html>")


def _publicise_data_urls(data: dict, sample_id: int, public_id: str) -> None:
    """Rewrite the report-data deliverable links for a share view (see :func:`_publicise_html`).

    Points the deliverable download + size-candidate report URLs at the token routes, and
    DROPS the tandem-repeat ``rerun_url`` entirely - a re-run is a mutation and must never be
    reachable from a share link."""
    old, new = f"/samples/{sample_id}/", f"/r/{public_id}/"
    d = data.get("deliverables")
    if d:
        for f in d.get("files", []):
            u = f.get("url")
            if isinstance(u, str) and u.startswith(old):
                f["url"] = new + u[len(old):]
    for c in data.get("size_candidates", []):
        u = c.get("url")
        if isinstance(u, str) and u.startswith(old):
            c["url"] = new + u[len(old):]
    t = data.get("tandem")
    if isinstance(t, dict):
        t.pop("rerun_url", None)


def _report_data_payload(db: Session, sample: models.Sample, *,
                         public_id: str | None = None) -> JSONResponse:
    """Live report DATA for the polling shell. Shared by the owner ``/api`` route and the
    ``/r/`` share route; ``public_id`` rewrites deliverable links onto the token routes."""
    job = sample.job
    sheet = Path(sample.run.sample_sheet_path) if sample.run.sample_sheet_path else None
    subtree = Path(job.subtree_path) if (job and job.subtree_path) else None
    if subtree and subtree.exists():
        try:
            data = reporting.extract(subtree, sample.barcode, sheet)
            reporting.add_download_urls(data, sample.id)
            if public_id:
                _publicise_data_urls(data, sample.id, public_id)
            # Multi-size fan-out in progress: tell the live report so it shows "validating N
            # sizes - still running" instead of the baseline subtree's frozen spinner.
            ms = subtree / "_multisize.json"
            if job and job.status == models.JOB_RUNNING and ms.exists():
                try:
                    n_ms = int(json.loads(ms.read_text(encoding="utf-8")).get("n") or 0)
                except Exception:
                    n_ms = 0
                data["multisize_running"] = {"n": n_ms}
            # Override the report's self-contained ETA guess with the SAME method the
            # dashboard uses (avg finished-job duration − time elapsed), so the live
            # report and the dashboard always show the same number. No finished job to
            # learn from yet -> no ETA (matches the dashboard hiding it).
            if job and job.status == models.JOB_RUNNING:
                avg = _run_avg_duration(db, sample.run_id)
                elapsed = _elapsed(job.started_at, None) or 0.0
                data["eta"] = round(max(0.0, avg - elapsed), 1) if avg is not None else None
            else:
                data["eta"] = None
            if job and job.status == models.JOB_ERROR:      # stop polling + show the error
                data["error"] = jobs.public_error(job.error)
                data["_done"] = True
            return JSONResponse(data)
        except Exception as exc:
            log.warning("report-data extract failed: %s", exc)
    errored = bool(job and job.status == models.JOB_ERROR)
    return JSONResponse({"sample": {"barcode": sample.barcode, "alias": sample.alias},
                         "progress": [], "error": jobs.public_error(job.error) if errored else None,
                         "_done": bool(job and job.status in (models.JOB_DONE, models.JOB_ERROR))})


@app.get("/samples/{sample_id}/size/{size}/export")
def size_candidate_export(sample_id: int, size: int, user=Depends(auth.current_user),
                          db: Session = Depends(get_session)):
    """Export ONE candidate size on its own - its report + that size's deliverables
    (FASTA, GenBank, map, CSV, VCF) as a zip. Not the sample's chosen-plasmid bundle."""
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    return _export_size(sample, size)


@app.get("/samples/{sample_id}/report.html", response_class=HTMLResponse)
def report_html_download(sample_id: int, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Download the self-contained, interactive report (data baked in, works offline)."""
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    return _download_report_html(sample)


@app.get("/samples/{sample_id}/export")
def export_bundle(sample_id: int, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    """Export the report + all deliverables (FASTA, annotations, VCF, QC) as one zip."""
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    return _export_sample(sample)


@app.get("/runs/{run_id}/export")
def export_run_bundle(run_id: int, op=Depends(auth.current_user),
                      db: Session = Depends(get_session)):
    """Export every finished sample in a run - each sample's report + deliverables - as one zip,
    one folder per sample."""
    run = _owned_run(db, run_id, op)
    return _export_run(run)


@app.get("/api/samples/{sample_id}/report-data")
def report_data(sample_id: int, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    return _report_data_payload(db, sample)


def _alias_stem(s: models.Sample) -> str:
    """Deliverable filename stem - MUST match the engine's ``sanitize_alias`` (spaces →
    underscores, path separators / '..' neutralised), which is how the files were written;
    otherwise edited aliases 404. The separator stripping also stops a crafted alias from
    traversing out of the deliverables dir when building a download path."""
    stem = (s.alias or s.barcode or "sample").strip().replace(" ", "_")
    for bad in ("/", "\\", "\x00"):
        stem = stem.replace(bad, "_")
    return stem.replace("..", "_")


# Downloadable deliverables: key -> filename builder.
_ARTIFACTS = {
    "report": lambda s: "report.html",
    "fasta": lambda s: f"{_alias_stem(s)}.final.fasta",
    # the same bases with their read-support quality (validation_engine.support_quality)
    "fastq": lambda s: f"{_alias_stem(s)}.final.fastq",
    "gbk": lambda s: f"{_alias_stem(s)}.annotations.gbk",
    "csv": lambda s: f"{_alias_stem(s)}.annotations.csv",
    "map": lambda s: f"{_alias_stem(s)}.plasmid_map.html",
    "vcf": lambda s: f"{_alias_stem(s)}.variants.vcf",
    "qc": lambda s: "qc_summary.tsv",
    # with a reference: the one it was checked against, and each difference from it
    "design": lambda s: f"{_alias_stem(s)}.design.fasta",
    "differences": lambda s: f"{_alias_stem(s)}.differences.tsv",
    # the plasmid the reads the delivered one leaves assemble into (a two-plasmid sample)
    "second": lambda s: f"{_alias_stem(s)}{jobs.SECOND_SUFFIX}",
    # the other version of a sample holding two versions of its plasmid (1.3.4)
    "second_version": lambda s: f"{_alias_stem(s)}{jobs.VERSION_SUFFIX}",
    # what produced it: versions and settings, no server path or account (pipeline)
    "provenance": lambda s: f"{_alias_stem(s)}.provenance.json",
    # the insert between the run's primers (primers.py)
    "insert": lambda s: f"{_alias_stem(s)}.insert.fasta",
    # the report's dot plot as a file (validation_engine.export.write_dotplot)
    "dotplot": lambda s: f"{_alias_stem(s)}.dotplot.svg",
}


# The same deliverables turned round (validation_engine.revcomp), made as they are downloaded:
# key -> (the file it is made from, its download name, how).
_REVCOMP = {
    "fasta_rc": ("fasta", lambda s: f"{_alias_stem(s)}.final.revcomp.fasta"),
    "gbk_rc": ("gbk", lambda s: f"{_alias_stem(s)}.annotations.revcomp.gbk"),
    "csv_rc": ("csv", lambda s: f"{_alias_stem(s)}.annotations.revcomp.csv"),
}


def _serve_revcomp(sample: models.Sample, artifact: str) -> Response:
    """A deliverable as its reverse complement (free SnapGene can't flip a sequence)."""
    from validation_engine import revcomp
    ddir = _deliverables_dir(sample)
    if ddir is None:
        raise HTTPException(status.HTTP_409_CONFLICT, "deliverables not ready")
    source, name = _REVCOMP[artifact]
    path = ddir / _ARTIFACTS[source](sample)
    if not path.exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "artifact not found")
    text = path.read_text(encoding="utf-8", errors="replace")
    try:
        if source == "fasta":
            body = revcomp.fasta(text)
        elif source == "gbk":
            body = revcomp.genbank(text)
        else:
            fa = ddir / _ARTIFACTS["fasta"](sample)
            length = revcomp.sequence_length(fa.read_text(encoding="utf-8")) if fa.exists() else 0
            if not length:
                raise HTTPException(status.HTTP_404_NOT_FOUND, "artifact not found")
            body = revcomp.plannotate_csv(text, length)
    except ValueError:
        raise HTTPException(status.HTTP_409_CONFLICT, "that file couldn't be turned round")
    media = "text/csv" if source == "csv" else "text/plain"
    return Response(body, media_type=media,
                    headers={"Content-Disposition": _attachment(name(sample))})


def _serve_artifact(sample: models.Sample, artifact: str) -> Response:
    """Serve one deliverable file for a sample. Shared by the owner route and the ``/r/``
    share route; storage stays owner-keyed (files are read from the run owner's tree and the
    X-Accel internal path is the same owner-keyed location)."""
    if artifact in _REVCOMP:
        return _serve_revcomp(sample, artifact)
    if artifact not in _ARTIFACTS:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "unknown artifact")
    ddir = _deliverables_dir(sample)
    if ddir is None:
        raise HTTPException(status.HTTP_409_CONFLICT, "deliverables not ready")
    filename = _ARTIFACTS[artifact](sample)
    path = ddir / filename
    if not path.exists():
        raise HTTPException(status.HTTP_404_NOT_FOUND, "artifact not found")

    # In production, let NGINX stream the (auth-checked) file via X-Accel-Redirect. The
    # internal alias maps the prefix onto data_dir, so the URI is the file's path RELATIVE to
    # data_dir - derived from the resolved location so it always tracks the owner-keyed store
    # (user/<owner_id>/deliverables/run<id>/<barcode>/...) rather than a hand-built tail that
    # can drift from where the file actually lives.
    xaccel = os.environ.get("PLASVALIDATE_XACCEL_PREFIX")
    if xaccel:
        try:
            rel = path.resolve().relative_to(settings.data_dir)
        except ValueError:
            # File isn't under data_dir (unexpected): stream it directly rather than emit an
            # internal URI NGINX can't resolve.
            return FileResponse(path, filename=filename)
        # Percent-encode the path: NGINX decodes it before mapping onto the file, and a raw
        # '?', '#' or non-ASCII byte in an alias would otherwise end or garble the URI.
        internal = f"{xaccel.rstrip('/')}/{quote(rel.as_posix(), safe='/')}"
        headers = {"X-Accel-Redirect": internal, "Content-Disposition": _attachment(filename)}
        return Response(headers=headers)
    return FileResponse(path, filename=filename)


@app.get("/samples/{sample_id}/download/{artifact}")
def download(sample_id: int, artifact: str, user=Depends(auth.current_user), db: Session = Depends(get_session)):
    sample = _sample_or_404(db, sample_id)
    auth.authorize_sample(sample, user)
    return _serve_artifact(sample, artifact)


# --------------------------------------------------------------------------- #
# login-free sharing: the PER-REPORT token-addressed READ/DOWNLOAD-ONLY family (no session)
#
# The share unit is ONE report. Every route resolves the sample directly by its own
# unguessable ``public_id`` (auth.resolve_sample_public), so a token exposes exactly that one
# sample - never a sibling in the same run, and never a run-wide listing (there is none). The
# integer sample_id no longer appears in these URLs at all. These reuse the exact same handler
# bodies as the owner-gated routes above - only the resolver differs. Storage stays
# owner-keyed: the sample's run owner_id still keys the deliverables path. NO mutation route
# (submit/requeue/delete/set-config/admin/rerun) is ever exposed here.
# --------------------------------------------------------------------------- #
def _throttle_share(request: Request) -> None:
    """Per-IP rate-limit on share-link lookups (defence in depth over the 128-bit token, so
    the space can't be swept). Fails open if Redis is down - a broker outage must never break
    a shared link."""
    ip = _client_ip(request)
    if auth.share_lookup_blocked(ip):
        raise HTTPException(status.HTTP_429_TOO_MANY_REQUESTS, "too many requests")
    auth.record_share_lookup(ip)


def _public_sample_or_404(db: Session, public_id: str, request: Request) -> models.Sample:
    """Resolve the one sample a share link addresses. Validates the token shape, then looks
    the sample up by its OWN unique ``public_id`` - so nothing but that sample is reachable."""
    _throttle_share(request)
    return auth.resolve_sample_public(db, public_id)


def _run_share_rows(run: models.Run) -> list[dict]:
    """One row per sample for the run page: status, verdict, size, and its OWN per-report
    link. Nothing beyond what each report link already exposes."""
    rows = []
    anonymous = services.is_anonymous_run(run)       # only a no-login run can add a comparison
    positions = jobs.queue_positions()
    for s in sorted(run.samples, key=lambda x: x.barcode):
        j = s.job
        st = j.status if j else models.JOB_PENDING
        done = st == models.JOB_DONE
        elapsed = (_elapsed(j.started_at, None) if j and st == models.JOB_RUNNING else
                   _elapsed(j.started_at, j.finished_at) if j and done else None)
        rows.append({
            # what the owner's table shows too: the configuration, sizes, time, the reason
            # for a verdict, the place in the queue and an error in plain words
            "config": s.configuration.name if s.configuration else "Default",
            "approx_size": s.approx_size,
            "elapsed": round(elapsed) if elapsed is not None else None,
            "reason": (j.verdict_reason or "") if j and done else "",
            "preset": (j.preset or "") if j and done else "",
            "preset_note": configs_mod.preset_note(j.preset) if j and done else "",
            "queue_pos": (positions.get(j.rq_id)
                          if (positions and j and st == models.JOB_QUEUED) else None),
            "error": jobs.public_error(j.error) if j and st == models.JOB_ERROR else None,
            "error_help": jobs.explain_error(j.error) if j and st == models.JOB_ERROR else None,
            "fasta_url": f"/r/{s.public_id}/download/fasta" if done else None,
            "gbk_url": f"/r/{s.public_id}/download/gbk" if done else None,
            "export_url": f"/r/{s.public_id}/export" if done else None,
            "barcode": s.barcode, "alias": s.alias, "status": st,
            "stage": (j.stage or "") if j and st == models.JOB_RUNNING else "",
            "verdict": (j.verdict or "") if j and st == models.JOB_DONE else "",
            "length": j.length if j and st == models.JOB_DONE else None,
            "length_range": j.length_range if j and st == models.JOB_DONE else None,
            "report_url": f"/r/{s.public_id}",
            "compare_url": (f"/r/{s.public_id}/validate"
                            if anonymous and st == models.JOB_DONE else None),
            "second_plasmid": _second_plasmid(s),
            "mix_tip": _mix_tip(s),
            "mix_summary": _mix_summary(s),
            "same_as": _same_as(s),
            "same_group": _same_group(s),
            "control": s.role == models.ROLE_NEGATIVE,
            "control_text": _crosscheck_label(s).get("control_text"),
            "second_text": _crosscheck_label(s).get("second_text"),
            "second_url": (f"/r/{s.public_id}/download/second"
                           if (_crosscheck_label(s).get("second") or {}).get("url") else None),
            "second_version_url": (_second_version_url(s, s.public_id) if s.public_id
                                   else None),
            # the check against the run's designs, and (a no-login run) its validation report
            "ref": _ref_result(j) if st == models.JOB_DONE else None,
            "validation": _validation(j) if st == models.JOB_DONE else None,
            "qc_steps": _qc_steps(j) if st == models.JOB_DONE else None,
            "ref_mode": s.reference_mode if run.ref_set_id else None,
            "ref_class": (services.reference_class(_ref_result(j) if st == models.JOB_DONE
                                                   else None, j)
                          if run.ref_set_id and s.reference_mode != models.REF_NONE else None),
            "validation_url": (_share_validation_url(s)
                               if anonymous or run.share_validations else None),
        })
    return rows


def _validations_pending(run: models.Run) -> bool:
    """A validation report against the run's designs is still on its way for one of its
    samples (the run page keeps polling until its link can be shown)."""
    if run.ref_set_id is None:
        return False
    live = (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING)
    ids = [s.id for s in run.samples]
    return bool(ids) and object_session(run).query(models.RefValidation.id).filter(
        models.RefValidation.sample_id.in_(ids),
        models.RefValidation.status.in_(live)).first() is not None


def _share_validation_url(sample: models.Sample) -> str | None:
    """A sample's finished validation report against the run's designs, for the share page
    (a no-login run's, or a run whose owner shares its validation reports)."""
    v = _run_reference_validation(sample)
    if v is None or v.status != models.JOB_DONE:
        return None
    return f"/r/{sample.public_id}/reference-validation/{v.id}"


def _public_run_or_404(db: Session, share_id: str, request: Request) -> models.Run:
    _throttle_share(request)
    return auth.resolve_run_share(db, share_id)


# A comparison's share link (#41) is the two reports' own links put together: it shows only
# what holding both report links already does, and stops when either report's link is reset.
def _public_pair(db: Session, pa: str, pb: str, request: Request):
    if pa == pb:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return _public_sample_or_404(db, pa, request), _public_sample_or_404(db, pb, request)


@app.get("/r/compare/{pa}/{pb}", response_class=HTMLResponse)
def public_compare(pa: str, pb: str, request: Request, db: Session = Depends(get_session)):
    """Two shared clones side by side, read-only, in the order the link gives them."""
    sa, sb = _public_pair(db, pa, pb, request)
    return _compare_view(request, None, sa, sb, public=True)


@app.get("/r/compare/{pa}/{pb}/differences.tsv")
def public_compare_tsv(pa: str, pb: str, request: Request, db: Session = Depends(get_session)):
    return _compare_tsv(*_public_pair(db, pa, pb, request))


@app.get("/r/compare/{pa}/{pb}/sequences.fasta")
def public_compare_fasta(pa: str, pb: str, request: Request, db: Session = Depends(get_session)):
    return _compare_fasta(*_public_pair(db, pa, pb, request))


@app.get("/r/run/{share_id}", response_class=HTMLResponse)
def public_run(share_id: str, request: Request, db: Session = Depends(get_session),
               user=Depends(auth.optional_user)):
    """The read-only run page: every barcode of one run with live status, each linking to its
    own report. Reachable only by its unguessable link (shown after upload, or shared by the
    owner); no management controls."""
    run = _public_run_or_404(db, share_id, request)
    rows = _run_share_rows(run)
    return templates.TemplateResponse(request, "run_share.html", {
        "user": user, "run": run, "rows": rows, "share_id": share_id,
        "anonymous": services.is_anonymous_run(run),
        "active": any(r["status"] in (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING)
                      for r in rows),
        "waiting": _crosscheck_pending(run) or _validations_pending(run),
    })


@app.get("/r/run/{share_id}/status")
def public_run_status(share_id: str, request: Request, db: Session = Depends(get_session)):
    """JSON for the run page's live poll."""
    run = _public_run_or_404(db, share_id, request)
    return JSONResponse({"samples": _run_share_rows(run), "waiting": _crosscheck_pending(run) or _validations_pending(run)})


@app.get("/r/run/{share_id}/export")
def public_run_export(share_id: str, request: Request, db: Session = Depends(get_session)):
    """Export all, through the run's share link: every finished sample's report and files,
    as the owner's export (the client column blank; validation reports only when shared)."""
    run = _public_run_or_404(db, share_id, request)
    return _export_run(run, shared=True)


@app.get("/r/{public_id}", response_class=HTMLResponse)
def public_report(public_id: str, request: Request, db: Session = Depends(get_session)):
    """The login-free view of ONE shared report - its own report only, no siblings, no run
    listing, and stripped of every management control (read/download-only)."""
    sample = _public_sample_or_404(db, public_id, request)
    return _render_report(sample, public_id=public_id)


@app.get("/r/{public_id}/report.html", response_class=HTMLResponse)
def public_report_html(public_id: str, request: Request, db: Session = Depends(get_session)):
    sample = _public_sample_or_404(db, public_id, request)
    return _download_report_html(sample)


@app.get("/r/{public_id}/report-data")
def public_report_data(public_id: str, request: Request, db: Session = Depends(get_session)):
    sample = _public_sample_or_404(db, public_id, request)
    return _report_data_payload(db, sample, public_id=public_id)


@app.get("/r/{public_id}/export")
def public_export_sample(public_id: str, request: Request, db: Session = Depends(get_session)):
    sample = _public_sample_or_404(db, public_id, request)
    return _export_sample(sample, shared=True)


@app.get("/r/{public_id}/size/{size}/report", response_class=HTMLResponse)
def public_size_report(public_id: str, size: int, request: Request,
                       db: Session = Depends(get_session)):
    sample = _public_sample_or_404(db, public_id, request)
    return _render_size_report(sample, size, public_id=public_id)


@app.get("/r/{public_id}/size/{size}/export")
def public_size_export(public_id: str, size: int, request: Request,
                       db: Session = Depends(get_session)):
    sample = _public_sample_or_404(db, public_id, request)
    return _export_size(sample, size)


@app.get("/r/{public_id}/download/{artifact}")
def public_download(public_id: str, artifact: str, request: Request,
                    db: Session = Depends(get_session)):
    """Serve one deliverable via a share link. Read/download-only, reusing the owner handler
    body; added so the shared report's own baked download links (rewritten by
    :func:`_publicise_html`) resolve - the report + export routes alone would leave them 404."""
    sample = _public_sample_or_404(db, public_id, request)
    return _serve_artifact(sample, artifact)


# --------------------------------------------------------------------------- #
# no-login design comparison
#
# Comparing a sample against its design needed an account (a saved reference set and the
# owner-gated /samples/<id>/validate routes). A NO-LOGIN run's link now offers it: the
# visitor uploads a design (POST /demo/compare/<public_id>), and the same queued check an
# account gets runs on the no-login lane; the form and the report are GET routes under /r/. The design is stored as a one-off reference set owned by the no-login account and is
# deleted with the run (services._purge_refvalidations_for_sample). A signed-in owner's
# shared report stays read-only: every route here 404s unless the run is a no-login one.
# --------------------------------------------------------------------------- #
_ANON_DESIGN_MAX_BYTES = 1 << 20      # a plasmid FASTA is a few kB; GenBank with features ~100 kB
_ANON_DESIGNS_PER_SAMPLE = 10
# Every record of a design is scored against the sample, so a design file of thousands of short
# records is thousands of alignments: a plasmid design is one record, a few variants a handful.
# The same limit as a signed-in reference set (references.MAX_REF_RECORDS).
_ANON_DESIGN_MAX_RECORDS = references_mod.MAX_REF_RECORDS


def _anon_comparison_running(db: Session, key: str) -> bool:
    """Whether this visitor has a no-login design comparison queued or running, on any sample:
    the visitor's key (the one every no-login limit uses) is kept beside the design, as a
    no-login upload keeps it beside its reads."""
    su = db.scalar(select(models.User).where(models.User.email == _SAMPLE_USER_EMAIL))
    if su is None:
        return False
    live = (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING)
    set_ids = db.scalars(
        select(models.RefValidation.set_id)
        .join(models.ReferenceSet, models.ReferenceSet.id == models.RefValidation.set_id)
        .where(models.ReferenceSet.owner_id == su.id,
               models.RefValidation.status.in_(live))).all()
    root = settings.user_references_dir(su.id)
    return any(_session_client_key(root / str(sid)) == key for sid in set_ids if sid)


def _anon_sample_or_404(db: Session, public_id: str, request: Request) -> models.Sample:
    sample = _public_sample_or_404(db, public_id, request)
    if not services.is_anonymous_run(sample.run):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return sample


def _shared_sample_or_404(db: Session, public_id: str, request: Request) -> models.Sample:
    """A share link's sample whose validation reports the link may open: a no-login run's,
    or one whose owner shares them (Run.share_validations)."""
    sample = _public_sample_or_404(db, public_id, request)
    if not (services.is_anonymous_run(sample.run) or sample.run.share_validations):
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return sample


def _anon_validation_or_404(db: Session, sample: models.Sample,
                            validation_id: int) -> models.RefValidation:
    v = db.get(models.RefValidation, validation_id)
    if v is None or v.sample_id != sample.id:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    return v


def _design_page(request: Request, db: Session, sample: models.Sample, public_id: str,
                 error: str | None = None, status_code: int = 200):
    vals = (db.query(models.RefValidation).filter_by(sample_id=sample.id)
            .order_by(models.RefValidation.created_at.desc()).all())
    return templates.TemplateResponse(request, "validate_design.html", {
        "user": None, "sample": sample, "public_id": public_id, "error": error,
        "done": bool(sample.job and sample.job.status == models.JOB_DONE),
        "validations": vals, "max_mb": _ANON_DESIGN_MAX_BYTES // 1024**2,
        "max_records": _ANON_DESIGN_MAX_RECORDS,
    }, status_code=status_code)


@app.get("/r/{public_id}/validate", response_class=HTMLResponse)
def public_design_form(public_id: str, request: Request, db: Session = Depends(get_session)):
    sample = _anon_sample_or_404(db, public_id, request)
    return _design_page(request, db, sample, public_id)


# The upload lives with the other no-login uploads (/demo/...), not under /r/: the share
# family stays GET-only (tests_web.test_share_links), so no mutation is addressable there.
@app.post("/demo/compare/{public_id}")
async def public_design_run(public_id: str, request: Request,
                            db: Session = Depends(get_session)):
    sample = _anon_sample_or_404(db, public_id, request)

    def _err(msg: str, code: int):
        return _design_page(request, db, sample, public_id, msg, code)

    if not (sample.job and sample.job.status == models.JOB_DONE
            and references_mod.assembly_path(sample) is not None):
        return _err("This sample hasn't finished, so there is no sequence to compare yet.",
                    status.HTTP_409_CONFLICT)
    if _storage_full():
        return _err("The server is nearly full, so uploads are paused. Try again later.",
                    status.HTTP_507_INSUFFICIENT_STORAGE)
    vals = db.query(models.RefValidation).filter_by(sample_id=sample.id).all()
    if any(v.status in (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING) for v in vals):
        return _err("A comparison for this sample is still running. Wait for it to finish, "
                    "then compare again.", status.HTTP_429_TOO_MANY_REQUESTS)
    if len(vals) >= _ANON_DESIGNS_PER_SAMPLE:
        return _err(f"This sample has had {len(vals)} comparisons, the most a run without an "
                    "account can make for one sample.", status.HTTP_429_TOO_MANY_REQUESTS)
    key = _anon_client_key(_client_ip(request))
    busy = ("A comparison you started is still running. Wait for it to finish, then compare "
            "again: without an account, one comparison runs at a time.")
    if _anon_comparison_running(db, key):
        return _err(busy, status.HTTP_429_TOO_MANY_REQUESTS)
    if not jobs.queue_available():
        return _err("The job queue is temporarily unavailable. Please try again shortly.",
                    status.HTTP_503_SERVICE_UNAVAILABLE)

    form = await request.form()
    f = form.get("full_fasta")
    if f is None or isinstance(f, str) or not getattr(f, "filename", ""):
        return _err("Choose a design file (FASTA or GenBank).", status.HTTP_400_BAD_REQUEST)
    chunks, size = [], 0
    while True:
        chunk = await f.read(_UPLOAD_CHUNK)
        if not chunk:
            break
        size += len(chunk)
        if size > _ANON_DESIGN_MAX_BYTES:
            return _err(f"The design file is over {_ANON_DESIGN_MAX_BYTES // 1024**2} MB. "
                        "Upload just the plasmid's sequence.",
                        status.HTTP_413_REQUEST_ENTITY_TOO_LARGE)
        chunks.append(chunk)
    text = b"".join(chunks).decode("utf-8", "replace")
    # counted before parsing: 1 MB of ">\n" parsed is half a million records
    n_records = references_mod.count_records(text)
    if n_records <= _ANON_DESIGN_MAX_RECORDS:
        try:
            n_records = len(references_mod.read_sequences(text, "design file"))
        except ValueError as exc:
            return _err(f"That file couldn't be read as a design: {exc}",
                        status.HTTP_400_BAD_REQUEST)
    if n_records > _ANON_DESIGN_MAX_RECORDS:
        return _err(f"The design file holds {n_records:,} sequences; a comparison without an "
                    f"account takes up to {_ANON_DESIGN_MAX_RECORDS}. Upload just the "
                    "plasmid's sequence, or the few versions it may be.",
                    status.HTTP_400_BAD_REQUEST)

    su = _sample_user(db)
    settings.ensure_user_dirs(su.id)
    # One visitor's comparisons are started one at a time, so two sent together can't both
    # find none running.
    with _anon_client_lock(su.id, key):
        if _anon_comparison_running(db, key):
            return _err(busy, status.HTTP_429_TOO_MANY_REQUESTS)
        try:
            rs = references_mod.create_set(db, su.id, f"design-{uuid.uuid4().hex}",
                                           f"no-login design for sample {sample.id}", text)
        except ValueError as exc:
            return _err(f"That file couldn't be read as a design: {exc}",
                        status.HTTP_400_BAD_REQUEST)
        try:
            (settings.user_references_dir(su.id) / str(rs.id) / _ANON_KEY_FILE).write_text(
                key, encoding="utf-8")
            v = references_mod.start_set_validation(db, sample.id, rs.id, low_priority=True)
        except ValueError as exc:            # fixed text: set not found, queue down
            references_mod.delete_set(db, rs.id)
            return _err(f"The comparison couldn't be started: {exc}",
                        status.HTTP_503_SERVICE_UNAVAILABLE)
        except OSError:
            # names a server path (a full disk, a permissions slip): the log has it
            log.exception("no-login comparison for sample %s could not start", sample.id)
            references_mod.delete_set(db, rs.id)
            return _err("The comparison couldn't be started because of a problem on the "
                        "server. Please try again later.",
                        status.HTTP_503_SERVICE_UNAVAILABLE)
    return RedirectResponse(f"/r/{public_id}/reference-validation/{v.id}",
                            status_code=status.HTTP_303_SEE_OTHER)


@app.post("/demo/validate/{public_id}")
def public_run_validation(public_id: str, request: Request, db: Session = Depends(get_session)):
    """The no-login version of validate_run_reference: a no-login run's sample validated
    against the designs uploaded with the run, or the validation already made."""
    sample = _anon_sample_or_404(db, public_id, request)
    if sample.run.ref_set_id is None or sample.reference_mode == models.REF_NONE:
        return RedirectResponse(f"/r/{public_id}/validate", status_code=303)
    v = _run_reference_validation(sample)
    if v is None:
        n = db.query(models.RefValidation).filter_by(sample_id=sample.id).count()
        if n >= _ANON_DESIGNS_PER_SAMPLE:
            raise HTTPException(status.HTTP_429_TOO_MANY_REQUESTS,
                                f"This sample has had {n} comparisons, the most a run without "
                                "an account can make for one sample.")
        try:
            v = _start_run_validation(db, sample)
        except ValueError as exc:
            raise HTTPException(status.HTTP_409_CONFLICT, str(exc))
    return RedirectResponse(f"/r/{public_id}/reference-validation/{v.id}",
                            status_code=status.HTTP_303_SEE_OTHER)


@app.get("/r/{public_id}/reference-validation/{validation_id}", response_class=HTMLResponse)
def public_design_report(public_id: str, validation_id: int, request: Request,
                         db: Session = Depends(get_session)):
    sample = _shared_sample_or_404(db, public_id, request)
    v = _anon_validation_or_404(db, sample, validation_id)
    alias = sample.alias or sample.barcode
    if v.status != models.JOB_DONE:
        return HTMLResponse(_ref_live_shell(sample.id, validation_id, alias, sample.barcode,
                                            v.status, v.error, share=public_id))
    html = _ref_report_html(sample, v).replace(
        f"/samples/{sample.id}/reference-validation/", f"/r/{public_id}/reference-validation/")
    nav = ('<meta name="robots" content="noindex, nofollow">'
           + _ref_report_nav(sample.id, alias, validation_id, share=public_id))
    return HTMLResponse(html.replace("<body>", "<body>" + nav, 1) if "<body>" in html
                        else nav + html)


@app.get("/r/{public_id}/reference-validation/{validation_id}/report.html",
         response_class=HTMLResponse)
def public_design_report_html(public_id: str, validation_id: int, request: Request,
                              db: Session = Depends(get_session)):
    sample = _shared_sample_or_404(db, public_id, request)
    v = _anon_validation_or_404(db, sample, validation_id)
    if v.status != models.JOB_DONE:
        raise HTTPException(status.HTTP_409_CONFLICT, "comparison not finished")
    fn = f"{_safe_filename(sample.alias or sample.barcode)}.reference_validation.html"
    return HTMLResponse(_ref_report_html(sample, v),
                        headers={"Content-Disposition": _attachment(fn)})


@app.get("/r/{public_id}/reference-validation/{validation_id}/download/{name}")
def public_ref_validation_download(public_id: str, validation_id: int, name: str,
                                   request: Request, db: Session = Depends(get_session)):
    if name not in _REF_DOWNLOADS:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "not found")
    sample = _shared_sample_or_404(db, public_id, request)
    v = _anon_validation_or_404(db, sample, validation_id)
    return _ref_download(sample, v, name)


@app.get("/r/{public_id}/reference-validation/{validation_id}/report-data")
def public_design_report_data(public_id: str, validation_id: int, request: Request,
                              db: Session = Depends(get_session)):
    sample = _shared_sample_or_404(db, public_id, request)
    v = _anon_validation_or_404(db, sample, validation_id)
    return JSONResponse({
        "status": v.status, "done": v.status == models.JOB_DONE,
        "error": jobs.public_error(v.error),
        "verdict": v.verdict, "identity": v.identity,
        "reference": v.ref_name,
    })


# --------------------------------------------------------------------------- #
# 1.3.1 (P1b): the API (api_v1.py), its own app at /api/v1, mounted last so its handlers can
# use everything above. Its OpenAPI schema is its own and needs a token; the portal's own
# /openapi.json and /docs stay 404. It never sees the session cookie (StrippedCookies).
# --------------------------------------------------------------------------- #
from .api_v1 import StrippedCookies as _StrippedCookies, api as _api_v1  # noqa: E402

app.mount("/api/v1", _StrippedCookies(_api_v1))

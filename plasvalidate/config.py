"""Runtime settings, resolved once from the environment.

Everything the portal needs to locate its database, broker, and storage. Defaults
are geared to local-first single-machine use; point the env vars elsewhere for a
cloud/Postgres deployment without touching code.

Storage split:
  * ``scratch_dir``      - tmpfs (RAM): per-barcode pipeline intermediates. Defaults to
                           ``/dev/shm/plasvalidate`` when that tmpfs is present (Linux),
                           else a ``data_dir`` subdir. Reaped per barcode when its run ends.
  * ``data_dir``         - persistent disk: uploads + deliverables (durable).
"""

from __future__ import annotations

import logging
import os
import secrets
from dataclasses import dataclass
from pathlib import Path

from .resources import Resources, plan

log = logging.getLogger("plasvalidate")


def _env_int(name: str, default: int) -> int:
    """Integer env var, falling back to *default* (with a warning) on a bad value -- a
    typo in one env var must not crash the whole portal at import time."""
    raw = os.environ.get(name)
    if raw in (None, ""):
        return default
    try:
        return int(raw)
    except ValueError:
        log.warning("invalid %s=%r; using default %d", name, raw, default)
        return default


# Per-user persistent-storage quota (everything under the user's folder: raw reads still
# retained, results, sample sheets, references). Checked when an upload starts. 50 GB leaves
# room for a sup flow cell's raw reads (~11-13 GB) held for the 7-day re-run window.
USER_QUOTA_BYTES = _env_int("PLASVALIDATE_USER_QUOTA_BYTES", 50 * 1024**3)

# Retention, counted from when a run's last sample finishes. Signed-in users keep raw reads
# (for re-runs) and results longer than anonymous no-login runs, which are owned by the
# internal ANON_OWNER_EMAIL account.
ANON_OWNER_EMAIL = "sample@plasvalidate.internal"
INTERNAL_EMAIL_DOMAIN = "@plasvalidate.internal"


def redact_url(url: str | None) -> str:
    """*url* with any password replaced by ``***``, for messages and logs:
    ``redis://:secret@127.0.0.1:6379/0`` becomes ``redis://:***@127.0.0.1:6379/0``."""
    from urllib.parse import urlsplit, urlunsplit
    if not url:
        return ""
    try:
        parts = urlsplit(url)
    except ValueError:
        return "<url>"
    if parts.password is None:
        return url
    user = parts.username or ""
    host = parts.hostname or ""
    if ":" in host:                                  # an IPv6 literal goes back in brackets
        host = f"[{host}]"
    netloc = f"{user}:***@{host}" + (f":{parts.port}" if parts.port else "")
    return urlunsplit(parts._replace(netloc=netloc))


def is_internal_email(email: str | None) -> bool:
    """An address on the portal's own internal domain. No person may hold one: whoever
    registered the no-login owner's address would own every visitor's run."""
    return (email or "").strip().lower().endswith(INTERNAL_EMAIL_DOMAIN)


INPUT_RETENTION_HOURS = _env_int("PLASVALIDATE_INPUT_RETENTION_HOURS", 7 * 24)
RETENTION_DAYS = _env_int("PLASVALIDATE_RETENTION_DAYS", 30)
ANON_INPUT_RETENTION_HOURS = _env_int("PLASVALIDATE_ANON_INPUT_RETENTION_HOURS", 24)
ANON_RETENTION_DAYS = _env_int("PLASVALIDATE_ANON_RETENTION_DAYS", 7)


def _env(name: str, default: str) -> str:
    return os.environ.get(name, default)


def _env_flag(name: str, default: bool) -> bool:
    raw = os.environ.get(name, "").strip().lower()
    if not raw:
        return default
    return raw not in ("0", "false", "no", "off")


def _env_float(name: str, default: float) -> float:
    raw = os.environ.get(name)
    if raw in (None, ""):
        return default
    try:
        return float(raw)
    except ValueError:
        log.warning("invalid %s=%r; using default %s", name, raw, default)
        return default


def _default_scratch(data_dir: Path) -> Path:
    """Prefer tmpfs (RAM) for the pipeline's throwaway intermediates - ``/dev/shm`` on Linux
    - so scratch I/O never touches disk. Fall back to a ``data_dir`` subdir where /dev/shm is
    absent or unwritable (Windows/macOS dev boxes, restricted containers)."""
    shm = Path("/dev/shm")
    try:
        if shm.is_dir() and os.access(shm, os.W_OK):
            return shm / "plasvalidate"
    except OSError:
        pass
    return data_dir / "scratch"


def _load_or_create_secret(data_dir: Path) -> tuple[str, bool]:
    """Resolve the session secret, returning ``(secret, ephemeral)``.

    Persist a generated key at ``data_dir/.secret_key`` and reuse it, so login sessions
    survive a server restart without anyone having to set an env var. When no usable key
    exists yet, the write is serialised under an exclusive advisory lock so that concurrent
    gunicorn workers on a first-ever start all converge on the SAME key instead of each
    generating its own (which would reject each other's cookies). Falls back to a per-process
    random key (``ephemeral=True``) only if the file can't be read or written - e.g. a
    read-only filesystem or a platform without ``fcntl``.
    """
    key_file = data_dir / ".secret_key"

    def _read() -> str:
        try:
            return key_file.read_text(encoding="utf-8").strip()
        except OSError:
            return ""

    existing = _read()
    if existing:
        return existing, False
    # No usable key yet: the file is either absent OR exists but is empty/whitespace-only
    # (a crash or full disk truncated a first write). Treat empty as missing and (re)generate
    # under an exclusive lock so co-located workers still converge on one key. Locking rather
    # than an ``O_CREAT|O_EXCL`` create lets a zero-byte file heal, instead of latching every
    # worker onto its own ephemeral key forever because the empty file keeps failing O_EXCL.
    try:
        import fcntl

        data_dir.mkdir(parents=True, exist_ok=True)
        fd = os.open(key_file, os.O_CREAT | os.O_RDWR, 0o600)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX)
            current = os.read(fd, 4096).decode("utf-8", "replace").strip()
            if current:
                # Another worker filled it while we waited for the lock - reuse theirs.
                return current, False
            secret = secrets.token_hex(32)
            os.lseek(fd, 0, os.SEEK_SET)
            os.ftruncate(fd, 0)
            os.write(fd, secret.encode("utf-8"))
            os.fsync(fd)
            return secret, False
        finally:
            os.close(fd)
    except (OSError, ImportError) as exc:
        log.warning("could not persist session secret (%s); using an ephemeral key", exc)
        return secrets.token_hex(32), True


@dataclass
class Settings:
    database_url: str
    redis_url: str
    data_dir: Path            # persistent
    scratch_dir: Path         # tmpfs / fast scratch
    secret_key: str
    resources: Resources
    secret_is_ephemeral: bool
    auth_backend: str         # "local" (default) | "ldap" | "oauth" - the pluggable auth seam
    session_https_only: bool  # mark the session cookie Secure (set True behind HTTPS in deploy)
    # "Sign in with GitHub" OAuth. This COEXISTS with the email/password backend above - it is
    # NOT selected by ``auth_backend``. GitHub login is enabled purely by whether both an OAuth
    # app client id and secret are configured (``github_oauth_enabled``); the password form and
    # the GitHub button can both be live at once. Secrets come from the environment only.
    github_oauth_client_id: str
    github_oauth_client_secret: str
    # Optional absolute base URL (scheme://host[:port]) for building the OAuth redirect URL. Left
    # empty by default: the callback URL is derived from the request (``request.url_for``), so no
    # base URL is required. Set it only when the app sits behind a proxy that rewrites the host.
    base_url: str
    # pLannotate output cache (validation_engine/annotate_cache.py), handed to every job. It is
    # shared across users by default: an identical sequence gives an identical annotation, so
    # an entry reveals nothing about another user's plasmid, except through timing (a fast
    # annotation means someone has annotated that exact construct here before).
    # PLASVALIDATE_ANNOTATE_CACHE_PER_USER=1 keys it by owner as well, which closes that at the
    # cost of no hits between users. Entries unused for annotate_cache_days (by default the
    # longer of the two result retentions) are dropped; deleting a run does not remove them.
    annotate_cache_dir: Path
    annotate_cache_enabled: bool = True
    annotate_cache_per_user: bool = False
    annotate_cache_gb: float = 2.0
    annotate_cache_days: float = 30.0
    # PLASVALIDATE_OFFLINE=1 (1.3.1): a sample whose reads need a Medaka model that isn't
    # installed errors, naming it, instead of Medaka trying to download it. The worker logs
    # which of the default models are missing as it starts.
    offline: bool = False
    # Strict-Transport-Security max-age (seconds), sent only when session_https_only. One day
    # by default, so a broken certificate can't lock browsers out for long; raise it once
    # HTTPS is known to be stable.
    hsts_max_age: int = 86400

    # Persistent storage is now namespaced PER USER: data_dir/user/<uid>/{uploads,
    # deliverables, samplesheets, references, refvalidations}. A user only ever reads or
    # writes under their own root, so isolation is enforced by path as well as by the DB
    # ownership checks. Scratch stays global (transient tmpfs, reaped per run).
    def user_root(self, uid: int) -> Path:
        return self.data_dir / "user" / str(uid)

    def user_uploads_dir(self, uid: int) -> Path:
        return self.user_root(uid) / "uploads"

    def user_deliverables_dir(self, uid: int) -> Path:
        return self.user_root(uid) / "deliverables"

    def user_samplesheets_dir(self, uid: int) -> Path:
        return self.user_root(uid) / "samplesheets"

    def user_references_dir(self, uid: int) -> Path:
        return self.user_root(uid) / "references"

    def user_refval_dir(self, uid: int) -> Path:
        return self.user_root(uid) / "refvalidations"

    def ensure_user_dirs(self, uid: int) -> None:
        for d in (self.user_uploads_dir(uid), self.user_deliverables_dir(uid),
                  self.user_samplesheets_dir(uid), self.user_references_dir(uid),
                  self.user_refval_dir(uid)):
            d.mkdir(parents=True, exist_ok=True)

    def user_usage_bytes(self, uid: int) -> int:
        """Total persistent bytes a user occupies (their whole per-user tree): the number the
        per-user quota (``USER_QUOTA_BYTES``, 50 GB by default) is measured against."""
        # os.scandir, not rglob: DirEntry carries the type and the size from one syscall,
        # where rglob pays a stat for is_file() and another for st_size (~5x slower on a
        # large tree, and this runs on the upload path).
        import os

        total = 0
        stack = [str(self.user_root(uid))]
        while stack:
            try:
                with os.scandir(stack.pop()) as it:
                    for entry in it:
                        try:
                            if entry.is_dir(follow_symlinks=False):
                                stack.append(entry.path)
                            elif entry.is_file(follow_symlinks=False):
                                total += entry.stat(follow_symlinks=False).st_size
                        except OSError:
                            continue
            except OSError:
                continue
        return total

    def user_quota_remaining(self, uid: int) -> int:
        """Bytes a user may still persist before hitting the per-user quota (never negative):
        the ``USER_QUOTA_BYTES`` ceiling minus what ``user_usage_bytes`` reports they already
        hold. Backs the upload write-path guard so one user's persistent footprint can't grow
        without bound on the login-free public server."""
        return max(0, USER_QUOTA_BYTES - self.user_usage_bytes(uid))

    def ensure_dirs(self) -> None:
        for d in (self.data_dir, self.scratch_dir, self.data_dir / "user"):
            d.mkdir(parents=True, exist_ok=True)

    @property
    def github_oauth_enabled(self) -> bool:
        """True when "Sign in with GitHub" is available: both the OAuth client id and secret
        are configured. Independent of ``auth_backend`` (the password backend) - GitHub is an
        ADDITIONAL login method, so a deployment can run local passwords AND GitHub at once. The
        login page shows the GitHub button only when this is True."""
        return bool(self.github_oauth_client_id and self.github_oauth_client_secret)


def load_settings() -> Settings:
    data_dir = Path(_env("PLASVALIDATE_DATA_DIR", "data/plasvalidate")).resolve()
    scratch_env = os.environ.get("PLASVALIDATE_SCRATCH_DIR")
    scratch_dir = (Path(scratch_env) if scratch_env else _default_scratch(data_dir)).resolve()

    secret = os.environ.get("PLASVALIDATE_SECRET_KEY", "")
    if secret:
        ephemeral = False           # explicit env var (best for multi-machine / prod)
    else:
        # No env var: persist a key under data_dir so logins survive restarts.
        secret, ephemeral = _load_or_create_secret(data_dir)

    database_url = _env("DATABASE_URL", f"sqlite:///{data_dir / 'plasvalidate.db'}")
    # Default to the literal loopback IP, not the name "localhost": some minimal cloud
    # images (seen on Nectar) don't resolve "localhost", which fails Redis connects with
    # a getaddrinfo error. 127.0.0.1 sidesteps name resolution entirely.
    redis_url = _env("REDIS_URL", "redis://127.0.0.1:6379/0")

    auth_backend = _env("PLASVALIDATE_AUTH_BACKEND", "local").strip().lower()
    # Mark the session cookie Secure so browsers only send it over HTTPS. Off by default
    # so local/HTTP testing works; set PLASVALIDATE_HTTPS_ONLY=1 once TLS is in front.
    session_https_only = _env("PLASVALIDATE_HTTPS_ONLY", "").strip().lower() in (
        "1", "true", "yes", "on")
    # Strict-Transport-Security is sent only when HTTPS-only is on (see app._SecurityHeaders).
    hsts_max_age = max(0, _env_int("PLASVALIDATE_HSTS_MAX_AGE", 86400))

    # "Sign in with GitHub" credentials - read from the environment, never hard-coded. Both
    # must be set for GitHub login to switch on (see Settings.github_oauth_enabled).
    # The PLASVALIDATE_GITHUB_CLIENT_* spellings are accepted too: the deployment guide gave
    # those names, and a deployment that followed it had GitHub sign-in silently off.
    github_oauth_client_id = (_env("PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID", "")
                              or _env("PLASVALIDATE_GITHUB_CLIENT_ID", "")).strip()
    github_oauth_client_secret = (_env("PLASVALIDATE_OAUTH_GITHUB_CLIENT_SECRET", "")
                                  or _env("PLASVALIDATE_GITHUB_CLIENT_SECRET", "")).strip()
    base_url = _env("PLASVALIDATE_BASE_URL", "").strip().rstrip("/")

    cache_dir = os.environ.get("PLASVALIDATE_ANNOTATE_CACHE_DIR")
    annotate_cache_dir = (Path(cache_dir) if cache_dir
                          else data_dir / "cache" / "plannotate").resolve()

    return Settings(
        database_url=database_url,
        redis_url=redis_url,
        data_dir=data_dir,
        scratch_dir=scratch_dir,
        secret_key=secret,
        # memory-aware: scratch in RAM (tmpfs) costs each worker more (resources.py)
        resources=plan(scratch_dir=scratch_dir),
        secret_is_ephemeral=ephemeral,
        auth_backend=auth_backend,
        session_https_only=session_https_only,
        hsts_max_age=hsts_max_age,
        github_oauth_client_id=github_oauth_client_id,
        github_oauth_client_secret=github_oauth_client_secret,
        base_url=base_url,
        annotate_cache_dir=annotate_cache_dir,
        annotate_cache_enabled=_env_flag("PLASVALIDATE_ANNOTATE_CACHE", True),
        annotate_cache_per_user=_env_flag("PLASVALIDATE_ANNOTATE_CACHE_PER_USER", False),
        offline=_env_flag("PLASVALIDATE_OFFLINE", False),
        annotate_cache_gb=_env_float("PLASVALIDATE_ANNOTATE_CACHE_GB", 2.0),
        annotate_cache_days=_env_float("PLASVALIDATE_ANNOTATE_CACHE_DAYS",
                                       float(max(RETENTION_DAYS, ANON_RETENTION_DAYS))),
    )


settings = load_settings()

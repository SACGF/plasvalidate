"""Runtime settings, resolved once from the environment.

Everything the portal needs to locate its database, broker, and storage. Defaults
are geared to local-first single-machine use; point the env vars elsewhere for a
cloud/Postgres deployment without touching code.

Storage split (see build-instructions.md):
  * ``scratch_dir``      — tmpfs (RAM): per-barcode pipeline intermediates. Defaults to
                           ``/dev/shm/plasvalidate`` when that tmpfs is present (Linux),
                           else a ``data_dir`` subdir. Reaped per barcode when its run ends.
  * ``data_dir``         — persistent disk: uploads + deliverables (durable).
"""

from __future__ import annotations

import logging
import os
import secrets
import time
from dataclasses import dataclass
from pathlib import Path

from .resources import Resources, plan

log = logging.getLogger("plasvalidate")


def _env(name: str, default: str) -> str:
    return os.environ.get(name, default)


def _default_scratch(data_dir: Path) -> Path:
    """Prefer tmpfs (RAM) for the pipeline's throwaway intermediates — ``/dev/shm`` on Linux
    — so scratch I/O never touches disk. Fall back to a ``data_dir`` subdir where /dev/shm is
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
    survive a server restart without anyone having to set an env var. Creation is atomic
    (``O_CREAT|O_EXCL``) so that concurrent gunicorn workers on a first-ever start all
    converge on the SAME key instead of each generating its own (which would reject each
    other's cookies). Falls back to a per-process random key (``ephemeral=True``) only if
    the file can't be read or written — e.g. a read-only filesystem.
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
    try:
        data_dir.mkdir(parents=True, exist_ok=True)
        secret = secrets.token_hex(32)
        try:
            fd = os.open(key_file, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write(secret)
            return secret, False
        except FileExistsError:
            # Another worker won the race and is writing it — read theirs.
            for _ in range(100):
                val = _read()
                if val:
                    return val, False
                time.sleep(0.02)
            return secret, True
    except OSError as exc:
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
    auth_backend: str         # "local" (default) | "ldap" | "oauth" — the pluggable auth seam
    session_https_only: bool  # mark the session cookie Secure (set True behind HTTPS in deploy)

    @property
    def uploads_dir(self) -> Path:
        return self.data_dir / "uploads"

    @property
    def deliverables_dir(self) -> Path:
        return self.data_dir / "deliverables"

    @property
    def references_dir(self) -> Path:
        """Persistent store for the uploaded reference library (FASTAs + primers)."""
        return self.data_dir / "references"

    @property
    def refval_dir(self) -> Path:
        """Persistent store for baked reference-validation report HTML."""
        return self.data_dir / "refvalidations"

    def ensure_dirs(self) -> None:
        for d in (self.data_dir, self.scratch_dir, self.uploads_dir,
                  self.deliverables_dir, self.references_dir, self.refval_dir):
            d.mkdir(parents=True, exist_ok=True)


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
    redis_url = _env("REDIS_URL", "redis://localhost:6379/0")

    auth_backend = _env("PLASVALIDATE_AUTH_BACKEND", "local").strip().lower()
    # Mark the session cookie Secure so browsers only send it over HTTPS. Off by default
    # so local/HTTP testing works; set PLASVALIDATE_HTTPS_ONLY=1 once TLS is in front.
    session_https_only = _env("PLASVALIDATE_HTTPS_ONLY", "").strip().lower() in (
        "1", "true", "yes", "on")

    return Settings(
        database_url=database_url,
        redis_url=redis_url,
        data_dir=data_dir,
        scratch_dir=scratch_dir,
        secret_key=secret,
        resources=plan(),
        secret_is_ephemeral=ephemeral,
        auth_backend=auth_backend,
        session_https_only=session_https_only,
    )


settings = load_settings()

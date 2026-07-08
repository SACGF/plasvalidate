"""Runtime settings, resolved once from the environment.

Everything the portal needs to locate its database, broker, and storage. Defaults
are geared to local-first single-machine use; point the env vars elsewhere for a
cloud/Postgres deployment without touching code.

Storage split (see build-instructions.md):
  * ``scratch_dir``      — tmpfs (RAM): per-barcode pipeline intermediates.
  * ``data_dir``         — persistent disk: uploads + deliverables (durable).
"""

from __future__ import annotations

import logging
import os
import secrets
from dataclasses import dataclass
from pathlib import Path

from .resources import Resources, plan

log = logging.getLogger("plasvalidate")


def _env(name: str, default: str) -> str:
    return os.environ.get(name, default)


@dataclass
class Settings:
    database_url: str
    redis_url: str
    data_dir: Path            # persistent
    scratch_dir: Path         # tmpfs / fast scratch
    secret_key: str
    resources: Resources
    secret_is_ephemeral: bool

    @property
    def uploads_dir(self) -> Path:
        return self.data_dir / "uploads"

    @property
    def deliverables_dir(self) -> Path:
        return self.data_dir / "deliverables"

    def ensure_dirs(self) -> None:
        for d in (self.data_dir, self.scratch_dir, self.uploads_dir, self.deliverables_dir):
            d.mkdir(parents=True, exist_ok=True)


def load_settings() -> Settings:
    data_dir = Path(_env("PLASVALIDATE_DATA_DIR", "data/plasvalidate")).resolve()
    scratch_dir = Path(_env("PLASVALIDATE_SCRATCH_DIR", str(data_dir / "scratch"))).resolve()

    secret = os.environ.get("PLASVALIDATE_SECRET_KEY", "")
    ephemeral = not secret
    if ephemeral:
        # Sessions won't survive a restart; fine for dev, set the env var in prod.
        secret = secrets.token_hex(32)

    database_url = _env("DATABASE_URL", f"sqlite:///{data_dir / 'plasvalidate.db'}")
    redis_url = _env("REDIS_URL", "redis://localhost:6379/0")

    return Settings(
        database_url=database_url,
        redis_url=redis_url,
        data_dir=data_dir,
        scratch_dir=scratch_dir,
        secret_key=secret,
        resources=plan(),
        secret_is_ephemeral=ephemeral,
    )


settings = load_settings()

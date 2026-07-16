"""Database engine + session wiring (SQLAlchemy 2.0).

One ``DATABASE_URL`` selects the backend: ``sqlite:///…`` for local dev,
``postgresql+psycopg2://…`` for deploy. No code changes to switch.
"""

from __future__ import annotations

from sqlalchemy import create_engine
from sqlalchemy.orm import DeclarativeBase, Session, sessionmaker

from .config import settings


class Base(DeclarativeBase):
    """Declarative base for all models."""


_connect_args: dict = {}
if settings.database_url.startswith("sqlite"):
    # SQLite: allow use across the request/worker threads.
    _connect_args = {"check_same_thread": False}

engine = create_engine(settings.database_url, connect_args=_connect_args, future=True)
SessionLocal = sessionmaker(bind=engine, autoflush=False, expire_on_commit=False, class_=Session)


def get_session():
    """FastAPI dependency: yield a session, always closed."""
    db = SessionLocal()
    try:
        yield db
    finally:
        db.close()


def init_db() -> None:
    """Create tables (dev convenience; use Alembic migrations in production)."""
    from . import models  # noqa: F401  (register mappers)
    settings.ensure_dirs()
    Base.metadata.create_all(engine)
    _ensure_columns()
    _backfill_run_tokens()
    from . import configs
    configs.ensure_default()


def _ensure_columns() -> None:
    """Add newly-introduced columns to existing tables (dev-only; Alembic later).

    ``create_all`` never ALTERs an existing table, so a schema change would silently
    break an older SQLite/Postgres DB. This adds the handful of additive columns.

    Must be idempotent AND race-safe: several web workers run this at startup at
    once, so the ``ALTER`` is wrapped - a concurrent worker (or a prior run) having
    already added the column is fine, not fatal.
    """
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    insp = inspect(engine)
    tables = set(insp.get_table_names())
    # per-table additive columns introduced after the first release.
    additive = {
        "job": [("rq_id", "VARCHAR(64)"), ("verdict_reason", "TEXT"),
                ("refine_subs", "INTEGER"), ("refine_inserted_bp", "INTEGER"),
                ("refine_deleted_bp", "INTEGER")],
        "sample": [("configuration_id", "INTEGER")],
        "user": [("is_superuser", "BOOLEAN DEFAULT 0"), ("banned", "BOOLEAN DEFAULT 0"),
                 ("last_login", "DATETIME"), ("last_ip", "VARCHAR(64)")],
        "reference_set": [("owner_id", "INTEGER")],
        "configuration": [("owner_id", "INTEGER")],
        "run": [
            ("token", "VARCHAR(32)"),
            ("is_archived", "BOOLEAN DEFAULT 0"),
            ("archived_of", "INTEGER"),
            ("archived_at", "DATETIME"),
            ("owner_id", "INTEGER"),
            ("submitted", "BOOLEAN DEFAULT 1"),   # any pre-existing run counts as submitted
        ],
        "ref_validation": [
            ("set_id", "INTEGER"),
            ("n_candidates", "INTEGER"),
            ("insert_identity", "FLOAT"),
            ("insert_n_snp", "INTEGER"),
            ("insert_indel_bp", "INTEGER"),
        ],
    }
    for table, spec in additive.items():
        if table not in tables:
            continue
        cols = {c["name"] for c in insp.get_columns(table)}
        for name, coltype in spec:
            if name in cols:
                continue
            try:
                with engine.begin() as conn:
                    conn.execute(text(f"ALTER TABLE {table} ADD COLUMN {name} {coltype}"))
            except (OperationalError, ProgrammingError):
                # already added by another worker / a previous run - harmless.
                pass


def _backfill_run_tokens() -> None:
    """Give any pre-existing run a public token (the column is added NULL by ALTER).

    Idempotent and safe under concurrent workers - only fills rows still missing one.
    """
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    from .models import _short_token

    insp = inspect(engine)
    if "run" not in set(insp.get_table_names()):
        return
    if "token" not in {c["name"] for c in insp.get_columns("run")}:
        return
    try:
        with engine.begin() as conn:
            ids = [r[0] for r in conn.execute(
                text("SELECT id FROM run WHERE token IS NULL OR token = ''")).all()]
            for rid in ids:
                conn.execute(text("UPDATE run SET token = :t WHERE id = :i"),
                             {"t": _short_token(), "i": rid})
    except (OperationalError, ProgrammingError):
        pass

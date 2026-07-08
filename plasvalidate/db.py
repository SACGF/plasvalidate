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


def _ensure_columns() -> None:
    """Add newly-introduced columns to existing tables (dev-only; Alembic later).

    ``create_all`` never ALTERs an existing table, so a schema change would silently
    break an older SQLite/Postgres DB. This adds the handful of additive columns.

    Must be idempotent AND race-safe: several web workers run this at startup at
    once, so the ``ALTER`` is wrapped — a concurrent worker (or a prior run) having
    already added the column is fine, not fatal.
    """
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    insp = inspect(engine)
    if "job" not in insp.get_table_names():
        return
    additive = [("rq_id", "VARCHAR(64)")]
    cols = {c["name"] for c in insp.get_columns("job")}
    for name, coltype in additive:
        if name in cols:
            continue
        try:
            with engine.begin() as conn:
                conn.execute(text(f"ALTER TABLE job ADD COLUMN {name} {coltype}"))
        except (OperationalError, ProgrammingError):
            # already added by another worker / a previous run — harmless.
            pass

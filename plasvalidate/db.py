"""Database engine + session wiring (SQLAlchemy 2.0).

One ``DATABASE_URL`` selects the backend: ``sqlite:///…`` (the default, a file in the data
dir, which suits a single host) or ``postgresql+psycopg2://…``. No code changes to switch.
"""

from __future__ import annotations

import logging

from sqlalchemy import create_engine
from sqlalchemy.orm import DeclarativeBase, Session, sessionmaker

from .config import settings

log = logging.getLogger("plasvalidate")


class Base(DeclarativeBase):
    """Declarative base for all models."""


_connect_args: dict = {}
if settings.database_url.startswith("sqlite"):
    # SQLite: allow use across the request/worker threads.
    _connect_args = {"check_same_thread": False}

engine = create_engine(settings.database_url, connect_args=_connect_args, future=True)

if settings.database_url.startswith("sqlite"):
    from sqlalchemy import event

    @event.listens_for(engine, "connect")
    def _sqlite_pragmas(dbapi_conn, _record):     # noqa: ANN001 - SQLAlchemy event signature
        """WAL + a real busy timeout on every SQLite connection.

        The portal runs 4 web workers plus one RQ worker per free core, all committing to the
        same file while the consoles poll it. In the default rollback-journal mode a single
        writer takes an EXCLUSIVE lock that blocks every reader, so under load readers hit
        'database is locked' after the 5 s default. WAL lets readers run during a write;
        synchronous=NORMAL trades an fsync per commit for a small window where the last
        commits could be lost on a power cut (not on a process crash).
        """
        cur = dbapi_conn.cursor()
        try:
            cur.execute("PRAGMA journal_mode=WAL")
            cur.execute("PRAGMA synchronous=NORMAL")
            cur.execute("PRAGMA busy_timeout=15000")
        finally:
            cur.close()
SessionLocal = sessionmaker(bind=engine, autoflush=False, expire_on_commit=False, class_=Session)


def get_session():
    """FastAPI dependency: yield a session, always closed."""
    db = SessionLocal()
    try:
        yield db
    finally:
        db.close()


def init_db() -> None:
    """Create any missing tables, then bring an existing database up to date: add the
    columns later releases introduced, backfill the share tokens, create the indexes and
    make sure the default configuration exists.

    There are no Alembic migrations; this is how a schema change reaches a deployed database.
    Every step is idempotent, and it runs on every start (``plasvalidate serve`` once, then
    each web worker), as well as from ``initdb`` and ``createuser``."""
    from . import models  # noqa: F401  (register mappers)
    settings.ensure_dirs()
    Base.metadata.create_all(engine)
    _ensure_columns()
    _backfill_run_tokens()
    _backfill_run_public_ids()
    _backfill_sample_public_ids()
    # The UNIQUE index goes on AFTER the backfill: a unique constraint can't be added while
    # the freshly-ALTERed column still holds NULLs on pre-existing rows.
    _ensure_run_public_id_unique_index()
    _ensure_sample_public_id_unique_index()
    _backfill_token("run", "share_id")
    _ensure_unique_index("run", "share_id")
    _ensure_index("sample", "run_id")           # was a full table scan on every run.samples
    _ensure_index("ref_validation", "sample_id")
    _ensure_index("run", "lab_id")              # a lab member's console
    _ensure_unique_index("configuration", "builtin")   # one row per built-in (1.3.1)
    _ensure_anon_owner()
    verify_schema()
    from . import configs
    configs.ensure_default()            # after the check: it reads configuration.builtin


class SchemaError(RuntimeError):
    """The database lacks columns this release's models need."""


def verify_schema() -> None:
    """Refuse to start on a database missing a column the models need. _ensure_columns only
    logs an ALTER that fails (a concurrent worker adding the column is harmless), so a column
    that really couldn't be added surfaced later as 500s on the first query that read it."""
    from sqlalchemy import inspect
    insp = inspect(engine)
    tables = set(insp.get_table_names())
    missing = []
    for table in Base.metadata.sorted_tables:
        if table.name not in tables:
            missing.append(f"{table.name} (the whole table)")
            continue
        have = {c["name"] for c in insp.get_columns(table.name)}
        missing += [f"{table.name}.{c.name}" for c in table.columns if c.name not in have]
    if missing:
        raise SchemaError(
            "the database is missing columns this release needs, so PlasValidate won't start: "
            + ", ".join(missing) + ". See the log for the ALTER that failed; restore the "
            "snapshot redeploy.sh took (db-pre-<commit>.sqlite) or add the columns by hand.")


def _ensure_anon_owner() -> None:
    """Create the internal account that owns no-login runs, with no usable password. It used
    to be made by the first no-login request, so on a fresh database anyone could register
    the address first and own every visitor's run."""
    from sqlalchemy import select
    from sqlalchemy.exc import IntegrityError

    from . import models
    from .config import ANON_OWNER_EMAIL
    with SessionLocal() as s:
        if s.scalar(select(models.User).where(models.User.email == ANON_OWNER_EMAIL)) is None:
            s.add(models.User(email=ANON_OWNER_EMAIL,
                              password_hash=models.OAUTH_NO_PASSWORD_SENTINEL,
                              is_superuser=False))
            try:
                s.commit()
            except IntegrityError:          # another worker seeded it at the same moment
                s.rollback()


def _ensure_columns() -> None:
    """Add the columns introduced since the first release to existing tables.

    ``create_all`` never ALTERs an existing table, so a schema change would silently
    break an older SQLite/Postgres DB. This adds the handful of additive columns. Only
    additive changes can ship this way: renaming a column or changing its type needs a
    hand-written migration.

    Must be idempotent AND race-safe: several web workers run this at startup at
    once, so the ``ALTER`` is wrapped - a concurrent worker (or a prior run) having
    already added the column is fine, not fatal.
    """
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    insp = inspect(engine)
    tables = set(insp.get_table_names())
    # Timestamp columns must match the models' DateTime(timezone=True): PostgreSQL has no
    # DATETIME type (it would fail the ALTER the same way the integer boolean default did),
    # so emit TIMESTAMP WITH TIME ZONE there; SQLite keeps DATETIME (what create_all emits).
    ts = "TIMESTAMP WITH TIME ZONE" if engine.dialect.name == "postgresql" else "DATETIME"
    # per-table additive columns introduced after the first release.
    additive = {
        "job": [("rq_id", "VARCHAR(64)"), ("verdict_reason", "TEXT"),
                ("refine_subs", "INTEGER"), ("refine_inserted_bp", "INTEGER"),
                ("refine_deleted_bp", "INTEGER"), ("queued_at", ts),
                ("reference_result", "TEXT"),      # the check against the run's references
                ("length_range", "VARCHAR(40)"),   # sizes allowing for miscounted long runs
                ("annotate_key", "TEXT"),          # its annotation-cache entries (1.3.1)
                ("preset", "VARCHAR(20)"),         # the engine preset it ran with (1.3.1)
                ("linearisation", "TEXT"),         # linearised share at a cut site (1.3.4)
                ("qc_steps", "TEXT")],             # the QC by step, for the ring (1.3.5)
        "sample": [("configuration_id", "INTEGER"),
                   ("public_id", "VARCHAR(64)"),    # per-report share token (backfilled + uniqued below)
                   ("crosscheck", "TEXT"),          # the run-level second-plasmid source labels
                   # which of the run's references the sample is checked against
                   ("reference_mode", "VARCHAR(10) DEFAULT 'closest'"),
                   ("reference_id", "INTEGER"),
                   ("role", "VARCHAR(20) DEFAULT ''"),      # a blank well
                   ("cut_site", "VARCHAR(40) DEFAULT ''")],  # its sheet's cut site (1.3.4)
        "user": [("is_superuser", "BOOLEAN DEFAULT FALSE"), ("banned", "BOOLEAN DEFAULT FALSE"),
                 ("last_login", ts), ("last_ip", "VARCHAR(64)"),
                 # Social-login identity (nullable): provider name + its stable subject id.
                 # Additive only - existing local accounts get NULLs and are unaffected.
                 ("oauth_provider", "VARCHAR(20)"), ("oauth_sub", "VARCHAR(64)"),
                 ("session_gen", "INTEGER DEFAULT 0"),     # sign out everywhere
                 ("api_enabled", "BOOLEAN DEFAULT FALSE")],   # the API, approved (1.3.1)
        "reference_set": [("owner_id", "INTEGER"),
                          ("content_hash", "VARCHAR(64)"),    # reuse of identical sets
                          ("lab_id", "INTEGER")],             # saved to a lab
        "configuration": [("owner_id", "INTEGER"), ("lab_id", "INTEGER"),
                          ("builtin", "VARCHAR(20)")],          # the built-in Fast (1.3.1)
        "run": [
            ("token", "VARCHAR(32)"),
            ("public_id", "VARCHAR(64)"),   # unguessable share token (backfilled + uniqued below)
            ("share_id", "VARCHAR(64)"),    # run-page share token (backfilled + uniqued below)
            ("is_archived", "BOOLEAN DEFAULT FALSE"),
            ("archived_of", "INTEGER"),
            ("archived_at", ts),
            ("owner_id", "INTEGER"),
            ("submitted", "BOOLEAN DEFAULT TRUE"),   # any pre-existing run counts as submitted
            ("crosscheck", "BOOLEAN DEFAULT TRUE"),
            ("ref_set_id", "INTEGER"),               # the designs its samples are checked against
            ("auto_validate", "BOOLEAN DEFAULT TRUE"),
            ("share_validations", "BOOLEAN DEFAULT FALSE"),   # owner's opt-in for share links
            ("lab_id", "INTEGER"),                   # saved to a lab
            ("notify_email", "VARCHAR(200)"),        # mail.py
            ("notified_done_at", ts), ("reminded_at", ts),
            ("primers_path", "TEXT"),                # its inserts' primers (primers.py)
            # the owner's retention choice and "Delete raw reads now" (1.3.1)
            ("keep_results_days", "INTEGER"), ("keep_reads_hours", "INTEGER"),
            ("reads_deleted_at", ts),
        ],
        "reference": [("is_insert", "BOOLEAN DEFAULT FALSE"),
                      ("genbank_path", "TEXT")],          # a GenBank design's own record
        "ref_validation": [
            ("set_id", "INTEGER"),
            ("n_candidates", "INTEGER"),
            ("insert_identity", "FLOAT"),
            ("insert_n_snp", "INTEGER"),
            ("insert_indel_bp", "INTEGER"),
            ("details", "TEXT"),          # the reference check as JSON (reasons, differences)
            # the design and set, kept once the set is deleted
            ("reference_name", "VARCHAR(300)"), ("reference_length", "INTEGER"),
            ("set_name", "VARCHAR(200)"),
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
                # Quote identifiers: `user` is a reserved word in PostgreSQL (and the
                # quoting is accepted by SQLite too), so an unquoted ALTER would fail.
                with engine.begin() as conn:
                    conn.execute(text(f'ALTER TABLE "{table}" ADD COLUMN "{name}" {coltype}'))
            except (OperationalError, ProgrammingError) as exc:
                # A concurrent worker / prior run adding the column is harmless, but a
                # genuine schema error (bad default, type mismatch) must not be silently
                # dropped -- it would only surface later as a 500 on first query. Log it.
                log.warning("could not add column %s.%s (%s): %s",
                            table, name, coltype, exc.__class__.__name__)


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


def _backfill_run_public_ids() -> None:
    """Give any run still missing a ``public_id`` an unguessable share token.

    The column is added NULL by ALTER on an existing DB, so pre-existing runs need one
    minted. Like :func:`_backfill_run_tokens` this is idempotent and safe under concurrent
    workers - it only fills rows still NULL/empty, and each gets its own 128-bit token.
    """
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    from .models import _public_id

    insp = inspect(engine)
    if "run" not in set(insp.get_table_names()):
        return
    if "public_id" not in {c["name"] for c in insp.get_columns("run")}:
        return
    try:
        with engine.begin() as conn:
            ids = [r[0] for r in conn.execute(
                text("SELECT id FROM run WHERE public_id IS NULL OR public_id = ''")).all()]
            for rid in ids:
                conn.execute(text("UPDATE run SET public_id = :t WHERE id = :i"),
                             {"t": _public_id(), "i": rid})
    except (OperationalError, ProgrammingError):
        pass


def _backfill_sample_public_ids() -> None:
    """Give any sample still missing a ``public_id`` an unguessable per-report share token.

    The column is added NULL by ALTER on an existing DB, so pre-existing samples need one
    minted. Mirrors :func:`_backfill_run_public_ids` exactly: idempotent and safe under
    concurrent workers - it only fills rows still NULL/empty, and each gets its own 128-bit
    token.
    """
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    from .models import _public_id

    insp = inspect(engine)
    if "sample" not in set(insp.get_table_names()):
        return
    if "public_id" not in {c["name"] for c in insp.get_columns("sample")}:
        return
    try:
        with engine.begin() as conn:
            ids = [r[0] for r in conn.execute(
                text("SELECT id FROM sample WHERE public_id IS NULL OR public_id = ''")).all()]
            for sid in ids:
                conn.execute(text("UPDATE sample SET public_id = :t WHERE id = :i"),
                             {"t": _public_id(), "i": sid})
    except (OperationalError, ProgrammingError):
        pass


def _backfill_token(table: str, column: str) -> None:
    """Mint an unguessable token for every row of *table* whose *column* is still NULL/empty
    (an additive ALTER leaves existing rows NULL). Idempotent and safe under concurrent
    workers, like the public_id backfills above."""
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    from .models import _public_id

    insp = inspect(engine)
    if table not in set(insp.get_table_names()):
        return
    if column not in {c["name"] for c in insp.get_columns(table)}:
        return
    try:
        with engine.begin() as conn:
            ids = [r[0] for r in conn.execute(text(
                f'SELECT id FROM "{table}" WHERE "{column}" IS NULL OR "{column}" = \'\'')).all()]
            for rid in ids:
                conn.execute(text(f'UPDATE "{table}" SET "{column}" = :t WHERE id = :i'),
                             {"t": _public_id(), "i": rid})
    except (OperationalError, ProgrammingError):
        pass


def _ensure_index(table: str, column: str) -> None:
    """Add a plain (non-unique) index on *table.column* if it isn't indexed yet. create_all
    only indexes a NEW table, so existing databases need this."""
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    insp = inspect(engine)
    if table not in set(insp.get_table_names()):
        return
    if column not in {c["name"] for c in insp.get_columns(table)}:
        return
    for ix in insp.get_indexes(table):
        if ix.get("column_names") == [column]:
            return
    try:
        with engine.begin() as conn:
            conn.execute(text(f'CREATE INDEX "ix_{table}_{column}" ON "{table}" ("{column}")'))
    except (OperationalError, ProgrammingError) as exc:
        log.warning("could not add index on %s.%s (%s)", table, column, exc.__class__.__name__)


def _ensure_unique_index(table: str, column: str) -> None:
    """Add a UNIQUE index on *table.column* after its backfill (same reasoning and race
    safety as the public_id index helpers below)."""
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    insp = inspect(engine)
    if table not in set(insp.get_table_names()):
        return
    if column not in {c["name"] for c in insp.get_columns(table)}:
        return
    for ix in insp.get_indexes(table):
        if ix.get("unique") and ix.get("column_names") == [column]:
            return
    try:
        for uc in insp.get_unique_constraints(table):
            if uc.get("column_names") == [column]:
                return
    except (NotImplementedError, OperationalError, ProgrammingError):
        pass
    try:
        with engine.begin() as conn:
            conn.execute(text(
                f'CREATE UNIQUE INDEX "ix_{table}_{column}_unique" ON "{table}" ("{column}")'))
    except (OperationalError, ProgrammingError) as exc:
        log.warning("could not add unique index on %s.%s (%s)", table, column,
                    exc.__class__.__name__)


def _ensure_run_public_id_unique_index() -> None:
    """Add the UNIQUE index on ``run.public_id`` once every row has one.

    Split out from :func:`_ensure_columns` because a UNIQUE constraint can't be applied
    while the just-added column still holds NULLs - so it runs only after
    :func:`_backfill_run_public_ids`. Idempotent and race-safe: a fresh DB built by
    ``create_all`` already carries a unique constraint (from the model's ``unique=True``),
    and a prior run / sibling worker having made the index is harmless.
    """
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    insp = inspect(engine)
    if "run" not in set(insp.get_table_names()):
        return
    if "public_id" not in {c["name"] for c in insp.get_columns("run")}:
        return
    # Already covered by a unique index or constraint? (fresh create_all, or a prior run.)
    for ix in insp.get_indexes("run"):
        if ix.get("unique") and ix.get("column_names") == ["public_id"]:
            return
    try:
        for uc in insp.get_unique_constraints("run"):
            if uc.get("column_names") == ["public_id"]:
                return
    except (NotImplementedError, OperationalError, ProgrammingError):
        pass
    try:
        with engine.begin() as conn:
            conn.execute(text(
                'CREATE UNIQUE INDEX "ix_run_public_id_unique" ON "run" ("public_id")'))
    except (OperationalError, ProgrammingError) as exc:
        # A concurrent worker beat us to it, or a duplicate slipped in before the index -
        # log rather than crash startup (the app still works; uniqueness is belt-and-braces
        # over a 128-bit token that is already effectively unique).
        log.warning("could not add unique index on run.public_id (%s)", exc.__class__.__name__)


def _ensure_sample_public_id_unique_index() -> None:
    """Add the UNIQUE index on ``sample.public_id`` once every row has one.

    Mirrors :func:`_ensure_run_public_id_unique_index`: split from :func:`_ensure_columns`
    because a UNIQUE constraint can't be applied while the just-added column still holds
    NULLs, so it runs only after :func:`_backfill_sample_public_ids`. Idempotent and
    race-safe: a fresh DB built by ``create_all`` already carries the unique constraint (from
    the model's ``unique=True``), and a prior run / sibling worker having made the index is
    harmless.
    """
    from sqlalchemy import inspect, text
    from sqlalchemy.exc import OperationalError, ProgrammingError

    insp = inspect(engine)
    if "sample" not in set(insp.get_table_names()):
        return
    if "public_id" not in {c["name"] for c in insp.get_columns("sample")}:
        return
    # Already covered by a unique index or constraint? (fresh create_all, or a prior run.)
    for ix in insp.get_indexes("sample"):
        if ix.get("unique") and ix.get("column_names") == ["public_id"]:
            return
    try:
        for uc in insp.get_unique_constraints("sample"):
            if uc.get("column_names") == ["public_id"]:
                return
    except (NotImplementedError, OperationalError, ProgrammingError):
        pass
    try:
        with engine.begin() as conn:
            conn.execute(text(
                'CREATE UNIQUE INDEX "ix_sample_public_id_unique" ON "sample" ("public_id")'))
    except (OperationalError, ProgrammingError) as exc:
        log.warning("could not add unique index on sample.public_id (%s)", exc.__class__.__name__)

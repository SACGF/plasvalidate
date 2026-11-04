"""A 1.0.3 database comes up to date on start, and a missing column stops the start.

1.1 added columns to run, sample, reference and job. A deployed 1.0.3 database gets them from
db._ensure_columns on the first start; a column that couldn't be added used to be only logged,
and showed up later as 500s. This builds the 1.0.3 shape (today's tables without the columns
added since), starts on it, and checks every column is there and queryable; and checks that a
column the models need but the database lacks refuses the start, with the column named.

Run (web env, repo root):  python -m unittest tests_web.test_schema_upgrade -v
"""

from __future__ import annotations

import unittest

from sqlalchemy import MetaData, Table, inspect, text

from tests_web.harness import PortalTest, assert_throwaway_db  # noqa: F401  (test env first)

from plasvalidate import db, models

# Columns added since 1.0.3 (the release now live): (table, column).
SINCE_1_0_3 = {("run", "ref_set_id"), ("run", "auto_validate"),
               ("sample", "reference_mode"), ("sample", "reference_id"),
               ("reference", "is_insert"), ("job", "reference_result"),
               ("job", "length_range")}


# Added in 1.3.1: columns, and whole tables.
SINCE_1_3_0 = {("run", "keep_results_days"), ("run", "keep_reads_hours"),
               ("run", "reads_deleted_at"), ("job", "annotate_key"), ("user", "api_enabled")}
TABLES_1_3_1 = {"audit_event", "portal_setting", "api_token"}


def _create_without(columns: set, tables: set = frozenset()) -> None:
    """Today's tables on the test engine, without *columns* (and without *tables*)."""
    md = MetaData()
    for table in models.Base.metadata.sorted_tables:
        if table.name in tables:
            continue
        keep = [c.copy() for c in table.columns if (table.name, c.name) not in columns]
        Table(table.name, md, *keep)
    md.create_all(db.engine)


class SchemaUpgradeTest(PortalTest):
    def setUp(self):
        super().setUp()
        # These tests drop and remake the tables under the engine's pooled connections, which a
        # server never does. A connection an earlier test left in the pool can still read the
        # old tables (SQLite WAL keeps its snapshot) and then refuses an ALTER as a duplicate
        # column; start them from fresh connections, as a server's start does.
        self.db.close()
        db.engine.dispose()
        self.db = db.SessionLocal()
        self.addCleanup(self.db.close)

    def test_a_1_0_3_database_gets_every_new_column(self):
        models.Base.metadata.drop_all(db.engine)
        _create_without(SINCE_1_0_3)
        insp = inspect(db.engine)
        self.assertNotIn("ref_set_id", {c["name"] for c in insp.get_columns("run")})
        db.init_db()                                  # the first start of the new release
        insp = inspect(db.engine)
        for table, column in SINCE_1_0_3:
            with self.subTest(column=f"{table}.{column}"):
                self.assertIn(column, {c["name"] for c in insp.get_columns(table)})
        run, (s,) = self.make_run(1)
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Sample, s.id).reference_mode, "closest")
        with db.engine.connect() as conn:
            conn.execute(text("SELECT ref_set_id, auto_validate FROM run")).fetchall()

    def test_a_1_3_0_database_gets_the_1_3_1_columns_and_tables(self):
        models.Base.metadata.drop_all(db.engine)
        _create_without(SINCE_1_3_0, TABLES_1_3_1)
        self.assertFalse(TABLES_1_3_1 & set(inspect(db.engine).get_table_names()))
        db.init_db()
        insp = inspect(db.engine)
        self.assertTrue(TABLES_1_3_1 <= set(insp.get_table_names()))
        for table, column in SINCE_1_3_0:
            with self.subTest(column=f"{table}.{column}"):
                self.assertIn(column, {c["name"] for c in insp.get_columns(table)})
        run, (s,) = self.make_run(1)
        self.db.expire_all()
        r = self.db.get(models.Run, run.id)
        self.assertEqual((r.keep_results_days, r.keep_reads_hours, r.reads_deleted_at),
                         (None, None, None))
        self.assertFalse(r.owner.api_enabled)

    def test_a_column_that_couldnt_be_added_stops_the_start(self):
        models.Base.metadata.drop_all(db.engine)
        _create_without({("job", "length_range")})
        real = db._ensure_columns
        self._patch(db, "_ensure_columns", lambda: None)   # as if the ALTER had failed
        with self.assertRaises(db.SchemaError) as cm:
            db.init_db()
        self.assertIn("job.length_range", str(cm.exception))
        db._ensure_columns = real
        db.init_db()                                       # and it starts once it's added


if __name__ == "__main__":
    unittest.main()


class ReadinessTest(PortalTest):
    def test_ready_when_the_database_and_queue_answer(self):
        from fastapi.testclient import TestClient
        from plasvalidate import app as webapp
        client = TestClient(webapp.app)
        r = client.get("/health/ready")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.json()["checks"], {"database": "ok", "queue": "ok"})
        from plasvalidate import jobs
        self._patch(jobs, "queue_available", lambda: False)
        r = client.get("/health/ready")
        self.assertEqual(r.status_code, 503)
        self.assertEqual(r.json()["checks"]["queue"], "unreachable")

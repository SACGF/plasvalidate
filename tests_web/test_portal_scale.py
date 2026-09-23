"""Portal poll paths: query counts and per-run work.

The console poll recomputed both retention clocks per SAMPLE (each walks the whole run) and
lazy-loaded job/client/run per row; the report poll averaged job durations by walking
run.samples in Python (one query per sample); the admin log poll loaded every sample in the
database. These pin the shapes so they can't come back.

Run (web env, repo root):  python -m unittest tests_web.test_portal_scale -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports
from tests_web.harness import PortalTest

import datetime as dt

from fastapi.testclient import TestClient
from sqlalchemy import event

from plasvalidate import app as webapp, auth, db as dbmod, models


class _CountQueries:
    def __init__(self):
        self.n = 0

    def __enter__(self):
        self._h = lambda *a, **k: setattr(self, "n", self.n + 1)
        event.listen(dbmod.engine, "before_cursor_execute", self._h)
        return self

    def __exit__(self, *exc):
        event.remove(dbmod.engine, "before_cursor_execute", self._h)


class PollScaleTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.user = models.User(email="op@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        self.run, self.samples = self.make_run(40, job_status=models.JOB_DONE)
        self.run.owner_id = self.user.id
        self.run.submitted = True
        now = dt.datetime.now(dt.timezone.utc)
        for i, s in enumerate(self.samples):
            s.job.started_at = now - dt.timedelta(seconds=120 + i)
            s.job.finished_at = now - dt.timedelta(seconds=60)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def test_console_poll_is_a_handful_of_queries_not_per_sample(self):
        with _CountQueries() as c:
            r = self.client.get("/api/jobs")
        self.assertEqual(r.status_code, 200)
        rows = r.json()["rows"]
        self.assertEqual(len(rows), 40)
        self.assertLess(c.n, 15, f"{c.n} queries for 40 samples looks per-sample again")
        # the retention clocks are still correct, and identical within the run
        self.assertEqual(len({row["expires"] for row in rows}), 1)
        self.assertTrue(rows[0]["expires"])
        self.assertTrue(rows[0]["input_expires"])

    def test_run_average_duration_is_one_query_and_correct(self):
        with _CountQueries() as c:
            avg = webapp._run_avg_duration(self.db, self.run.id)
        self.assertEqual(c.n, 1)
        self.assertAlmostEqual(avg, sum(60 + i for i in range(40)) / 40, places=3)

    def test_admin_log_poll_does_not_load_every_sample(self):
        su = models.User(email="root@t.test", password_hash="x", is_superuser=True)
        self.db.add(su)
        self.db.commit()
        webapp.app.dependency_overrides[auth.require_superuser] = lambda: su
        with _CountQueries() as c:
            r = self.client.get("/api/logs")
        self.assertEqual(r.status_code, 200)
        self.assertLess(c.n, 10, f"{c.n} queries: the whole sample table again?")


class ClientScopingTest(PortalTest):
    def test_datalist_shows_only_your_own_labs(self):
        a = models.User(email="a@t.test", password_hash="x")
        b = models.User(email="b@t.test", password_hash="x")
        self.db.add_all([a, b])
        self.db.commit()
        mine, theirs = models.Client(name="My Lab"), models.Client(name="Their Lab")
        self.db.add_all([mine, theirs])
        self.db.flush()
        for user, client in ((a, mine), (b, theirs)):
            run, [s] = self.make_run(1)
            run.owner_id = user.id
            s.client_id = client.id
        self.db.commit()
        names = [c.name for c in webapp._clients_for(self.db, a)]
        self.assertEqual(names, ["My Lab"])
        su = models.User(email="root2@t.test", password_hash="x", is_superuser=True)
        self.assertEqual(sorted(c.name for c in webapp._clients_for(self.db, su)),
                         ["My Lab", "Their Lab"])


class SqliteSettingsTest(PortalTest):
    def test_wal_and_busy_timeout_are_set(self):
        with dbmod.engine.connect() as conn:
            from sqlalchemy import text
            self.assertEqual(conn.execute(text("PRAGMA journal_mode")).scalar().lower(), "wal")
            self.assertEqual(conn.execute(text("PRAGMA busy_timeout")).scalar(), 15000)

    def test_sample_run_id_is_indexed(self):
        from sqlalchemy import inspect
        cols = [ix["column_names"] for ix in inspect(dbmod.engine).get_indexes("sample")]
        self.assertIn(["run_id"], cols)

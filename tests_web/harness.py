"""Shared harness for the PORTAL job-lifecycle tests.

These are NOT tool-free: they need the web stack (fastapi/sqlalchemy/rq), so they live in
``tests_web/`` (discovered by a separate CI job that installs ``.[web]``) and never run in
the base tool-free ``tests/`` suite. They exercise the concurrency-critical job lifecycle
(``services._launch`` / ``clear`` / ``delete`` / ``force_kill`` and ``jobs.reap_stalled_jobs``
/ the ``run_sample_job`` ownership guards) against a REAL temp SQLite database with a FAKE
queue -- no Redis and no Flye. This is the regression net that the three audit rounds could
only approximate by hand.

Run (from the repo root, in the web env):
    python -m unittest discover -s tests_web -t . -v
"""

from __future__ import annotations

import shutil
import unittest
from collections import namedtuple
from pathlib import Path

# The throwaway DB and dirs are set by the tests_web package (tests_web/__init__.py), which
# Python imports before this module; plasvalidate builds its engine and settings from them.
from tests_web import TMP as _TMP

from plasvalidate import db, jobs, models, portal_settings, services  # noqa: E402
from plasvalidate.config import settings  # noqa: E402


# 1000 GB, 10 GB of it used: what every portal test sees unless it sets its own
_NEAR_EMPTY_DISK = namedtuple("usage", "total used free")(1000 * 1024**3, 10 * 1024**3, 990 * 1024**3)


def _inside_tmp(path) -> bool:
    tmp = Path(_TMP).resolve()
    p = Path(path).resolve()
    return p == tmp or tmp in p.parents


def assert_throwaway_db() -> None:
    """Refuse to go on unless plasvalidate is pointed at this harness's temp directory.

    ``PortalTest.setUp`` drops every table. If ``plasvalidate`` was imported before the
    tests_web package set its environment (a module imported outside the package, e.g. by
    ``discover -s tests_web`` without ``-t .``), the engine would be bound to whatever
    DATABASE_URL was in the shell, or to ``<cwd>/data``, and that database would be wiped.
    """
    url = db.engine.url
    target = url.database if url.get_backend_name() == "sqlite" else None
    if not target or not _inside_tmp(target) or not _inside_tmp(settings.data_dir):
        raise RuntimeError(
            f"refusing to drop the tables of {url.render_as_string(hide_password=True)} "
            f"(data dir {settings.data_dir}): it is not the throwaway database the portal "
            "test harness created. plasvalidate was imported before the tests_web package "
            "set its test environment. Run the suite as "
            "'python -m unittest discover -s tests_web -t .' or a single module as "
            "'python -m unittest tests_web.<module>'.")


def confirmed_post(client, url: str, data: dict | None = None, *, typed: str | None = None):
    """POST a delete the server confirms (app._confirmed): the first POST renders the
    confirmation page, whose token goes back with the second (and *typed*, the run's name,
    for a whole run). Returns the second response, or the first when no page came back."""
    import re
    data = dict(data or {})
    first = client.post(url, data=data)
    m = re.search(r'name="confirm" value="([^"]+)"', first.text) if first.status_code == 200 else None
    if m is None:
        return first
    data["confirm"] = m.group(1)
    if typed is not None:
        data["typed"] = typed
    return client.post(url, data=data)


class PortalTest(unittest.TestCase):
    """Fresh schema + a fake queue per test. The fake queue records enqueue/stop/cancel and
    tracks a controllable 'active RQ ids' set, so the lifecycle can be driven deterministically
    without Redis. run_sample_job itself (which needs the pipeline) is not run here; its
    ownership guard is covered via ``jobs._still_ours``."""

    def setUp(self):
        assert_throwaway_db()
        models.Base.metadata.drop_all(db.engine)
        db.init_db()
        portal_settings.clear_cache()      # the last test's saved settings were in its database
        self.addCleanup(portal_settings.clear_cache)
        self.db = db.SessionLocal()
        self.addCleanup(self.db.close)

        # Fake RQ state.
        self.active: set[str] = set()      # rq ids RQ currently knows about (started|queued)
        self.enqueued: list = []           # (sample_id, rq_id) in enqueue order
        self.enqueued_low: list = []       # sample_ids routed to the low-priority lane
        self.stopped: list = []            # rq ids force-stopped (running-job kill)
        self.cancelled: list = []          # rq ids cancelled (queued-job cancel)
        self._enqueue_fail_at = None       # index at which fake enqueue starts raising

        self._orig: dict = {}
        self._patch(jobs, "queue_available", lambda: True)
        self._patch(jobs, "_active_rq_ids", lambda: set(self.active))
        self._patch(jobs, "enqueue_sample", self._fake_enqueue)
        self._patch(jobs, "_stop_rq_job", self._fake_stop)
        self._patch(jobs, "cancel_job", self._fake_cancel)
        # A near-empty data volume, so the host's own disk can't trip the upload ceilings
        # (90% signed in, 75% no login) or the compression switch. A test of a ceiling
        # patches shutil.disk_usage again with the usage it needs.
        self._patch(shutil, "disk_usage", lambda _p: _NEAR_EMPTY_DISK)
        self.addCleanup(self._unpatch)

    # -- fake queue callables -------------------------------------------------
    def _fake_enqueue(self, sample_id: int, job_id=None, *, low_priority: bool = False) -> str:
        if self._enqueue_fail_at is not None and len(self.enqueued) >= self._enqueue_fail_at:
            raise RuntimeError("broker down (simulated)")
        rid = job_id or f"rq-{sample_id}-{len(self.enqueued)}"   # honour the precomputed id
        self.enqueued.append((sample_id, rid))
        if low_priority:
            self.enqueued_low.append(sample_id)
        self.active.add(rid)
        return rid

    def _fake_stop(self, rq_id):
        if rq_id:
            self.stopped.append(rq_id)
            self.active.discard(rq_id)

    def _fake_cancel(self, rq_id):
        if rq_id:
            self.cancelled.append(rq_id)
            self.active.discard(rq_id)

    def _patch(self, mod, name, fn):
        # keep the first original: patching the same name twice must still restore the real one
        self._orig.setdefault((mod, name), getattr(mod, name))
        setattr(mod, name, fn)

    def _unpatch(self):
        for (mod, name), fn in self._orig.items():
            setattr(mod, name, fn)

    # -- fixtures -------------------------------------------------------------
    def make_run(self, n_samples: int = 1, *, job_status: str = models.JOB_PENDING):
        """Create a user + run + ``n_samples`` samples, each with a Job in ``job_status``.
        Returns (run, [samples])."""
        self._seq = getattr(self, "_seq", 0) + 1          # unique email per call within a test
        user = models.User(email=f"op{self._seq}@t.test", password_hash="x")
        self.db.add(user)
        self.db.flush()
        run = models.Run(name="test run", raw_path=f"{_TMP}/raw", owner_id=user.id, status="registered")
        self.db.add(run)
        self.db.flush()
        samples = []
        for i in range(n_samples):
            s = models.Sample(run_id=run.id, barcode=f"barcode{i + 1:02d}", alias=f"s{i + 1}")
            self.db.add(s)
            self.db.flush()
            job = models.Job(sample_id=s.id, status=job_status)
            self.db.add(job)
            samples.append(s)
        self.db.commit()
        return run, samples

    def reload(self, obj):
        """Re-read an object from the DB after a function that committed in ANOTHER session
        (e.g. reap_stalled_jobs opens its own SessionLocal)."""
        self.db.expire_all()
        return self.db.get(type(obj), obj.id)

"""Portal job-lifecycle regression tests (the concurrency fixes from audit rounds 2-3).

Covers services._launch / clear_samples / delete_samples / force_kill_sample and
jobs.reap_stalled_jobs / _still_ours against a real temp SQLite DB + a fake queue.

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

from tests_web.harness import PortalTest, db, jobs, models, services

DT = models.dt


def _ago(seconds: int):
    return DT.datetime.now(DT.timezone.utc) - DT.timedelta(seconds=seconds)


class TestLaunch(PortalTest):
    def test_queues_and_stamps_queued_at(self):
        run, samples = self.make_run(2)
        n = services.run_samples(self.db, run.id)
        self.assertEqual(n, 2)
        for s in samples:
            job = self.reload(s.job)
            self.assertEqual(job.status, models.JOB_QUEUED)
            self.assertIsNotNone(job.rq_id)               # committed after enqueue
            self.assertIsNotNone(job.queued_at)           # stamped before enqueue (grace window)
            self.assertIn(job.rq_id, self.active)
        self.assertEqual(self.reload(run).status, "running")

    def test_rq_id_precomputed_and_committed_before_enqueue(self):
        # Redesign: the DB rq_id is a precomputed uuid committed WITH status='queued', then
        # enqueued with that same id -- so DB rq_id == the id RQ was given, with no
        # two-phase-commit window where a worker could see an uncommitted rq_id.
        run, [s] = self.make_run(1)
        services.run_samples(self.db, run.id)
        job = self.reload(s.job)
        enqueued_ids = [rid for (_sid, rid) in self.enqueued]
        self.assertEqual([job.rq_id], enqueued_ids)     # the committed id IS the enqueued id
        self.assertEqual(len(job.rq_id), 32)            # uuid4().hex, not a fallback

    def test_enqueue_failure_rolls_remaining_back_to_pending(self):
        run, samples = self.make_run(3)
        self._enqueue_fail_at = 1                          # 1st enqueues, 2nd onward raise
        with self.assertRaises(RuntimeError):
            services.run_samples(self.db, run.id)
        jobs_by_sample = [self.reload(s.job) for s in samples]
        # First job enqueued successfully; the rest rolled back to PENDING (not stuck QUEUED).
        self.assertEqual(jobs_by_sample[0].status, models.JOB_QUEUED)
        self.assertIsNotNone(jobs_by_sample[0].rq_id)
        for job in jobs_by_sample[1:]:
            self.assertEqual(job.status, models.JOB_PENDING)
            self.assertIsNone(job.rq_id)


class TestReap(PortalTest):
    def _set_job(self, sample, **kw):
        job = sample.job
        for k, v in kw.items():
            setattr(job, k, v)
        self.db.commit()
        return job

    def test_queued_orphan_past_grace_is_reconciled(self):
        _run, [s] = self.make_run(1, job_status=models.JOB_QUEUED)
        self._set_job(s, rq_id=None, queued_at=_ago(200))   # never enqueued, past LOST_GRACE (90s)
        self.assertEqual(jobs.reap_stalled_jobs(), 1)
        job = self.reload(s.job)
        # queued again (not parked at PENDING, which nothing re-launches), under a fresh id
        self.assertEqual(job.status, models.JOB_QUEUED)
        self.assertEqual(self.enqueued, [(s.id, job.rq_id)])

    def test_queued_orphan_within_grace_is_left(self):
        # The round-3 fix: a job _launch just committed (QUEUED, rq_id=None) but has not yet
        # enqueued must NOT be reconciled -- else the watchdog strands an in-flight launch.
        _run, [s] = self.make_run(1, job_status=models.JOB_QUEUED)
        self._set_job(s, rq_id=None, queued_at=_ago(5))
        self.assertEqual(jobs.reap_stalled_jobs(), 0)
        self.assertEqual(self.reload(s.job).status, models.JOB_QUEUED)

    def test_queued_job_still_in_registry_is_left(self):
        _run, [s] = self.make_run(1, job_status=models.JOB_QUEUED)
        self._set_job(s, rq_id="rq-live", queued_at=_ago(300))
        self.active.add("rq-live")                          # legitimately waiting in the queue
        self.assertEqual(jobs.reap_stalled_jobs(), 0)
        self.assertEqual(self.reload(s.job).status, models.JOB_QUEUED)

    def test_running_lost_worker_is_reaped(self):
        _run, [s] = self.make_run(1, job_status=models.JOB_RUNNING)
        self._set_job(s, rq_id="rq-gone", started_at=_ago(200), subtree_path=None)  # not in active
        self.assertEqual(jobs.reap_stalled_jobs(), 1)
        self.assertEqual(self.reload(s.job).status, models.JOB_ERROR)

    def test_running_active_recent_is_left(self):
        _run, [s] = self.make_run(1, job_status=models.JOB_RUNNING)
        self._set_job(s, rq_id="rq-ok", started_at=_ago(10), subtree_path=None)
        self.active.add("rq-ok")
        self.assertEqual(jobs.reap_stalled_jobs(), 0)
        self.assertEqual(self.reload(s.job).status, models.JOB_RUNNING)

    def test_reap_does_not_clobber_concurrently_committed_done(self):
        # Race: the watchdog SELECTs a reap-worthy RUNNING job (lost worker), but the real
        # worker - in its OWN session - commits JOB_DONE in the window between that SELECT
        # and the watchdog's ERROR write. The watchdog must not clobber DONE with ERROR.
        _run, [s] = self.make_run(1, job_status=models.JOB_RUNNING)
        self._set_job(s, rq_id="rq-gone", started_at=_ago(200), subtree_path=None)  # reap-worthy
        job_pk = s.job.id

        state = {"raced": False}

        def _commit_done_mid_scan(_subtree):
            # Fire exactly once, inside the reap loop (called per running job after the SELECT,
            # before the write) to simulate the worker winning the race.
            if not state["raced"]:
                state["raced"] = True
                other = db.SessionLocal()
                try:
                    j = other.get(models.Job, job_pk)
                    j.status = models.JOB_DONE
                    j.finished_at = DT.datetime.now(DT.timezone.utc)
                    other.commit()
                finally:
                    other.close()
            return None  # no subtree activity, so the lost-worker branch still evaluates

        self._patch(jobs, "_subtree_last_activity", _commit_done_mid_scan)
        self.assertEqual(jobs.reap_stalled_jobs(), 0)                  # nothing reaped: it finished
        self.assertEqual(self.reload(s.job).status, models.JOB_DONE)   # DONE preserved, not clobbered
        self.assertNotIn("rq-gone", self.stopped)                      # a finished job's horse is not killed


class TestClearDeleteForceKill(PortalTest):
    def _running(self):
        _run, [s] = self.make_run(1, job_status=models.JOB_RUNNING)
        s.job.rq_id = "rq-run"
        self.db.commit()
        return s

    def test_clear_running_stops_horse_not_cancel(self):
        s = self._running()
        services.clear_samples(self.db, s.run_id, [s.id])
        self.assertIn("rq-run", self.stopped)               # work-horse actually killed
        self.assertNotIn("rq-run", self.cancelled)          # NOT the no-op cancel
        self.assertEqual(self.reload(s.job).status, models.JOB_PENDING)

    def test_clear_queued_cancels_not_stops(self):
        _run, [s] = self.make_run(1, job_status=models.JOB_QUEUED)
        s.job.rq_id = "rq-q"
        self.db.commit()
        services.clear_samples(self.db, s.run_id, [s.id])
        self.assertIn("rq-q", self.cancelled)
        self.assertNotIn("rq-q", self.stopped)

    def test_delete_running_stops_horse_then_removes_sample(self):
        s = self._running()
        sid, run_id = s.id, s.run_id
        services.delete_samples(self.db, run_id, [sid])
        self.assertIn("rq-run", self.stopped)
        self.assertIsNone(self.db.get(models.Sample, sid))

    def test_delete_run_stops_running_horse_not_cancel(self):
        s = self._running()
        run_id = s.run_id
        self.assertTrue(services.delete_run(self.db, run_id))
        self.assertIn("rq-run", self.stopped)               # work-horse actually killed
        self.assertNotIn("rq-run", self.cancelled)          # NOT the no-op cancel
        self.assertIsNone(self.db.get(models.Run, run_id))

    def test_delete_run_cancels_queued_job(self):
        _run, [s] = self.make_run(1, job_status=models.JOB_QUEUED)
        s.job.rq_id = "rq-q3"
        self.db.commit()
        run_id = s.run_id
        self.assertTrue(services.delete_run(self.db, run_id))
        self.assertIn("rq-q3", self.cancelled)              # queued job cancelled, not stopped
        self.assertNotIn("rq-q3", self.stopped)
        self.assertIsNone(self.db.get(models.Run, run_id))

    def test_force_kill_running_and_queued(self):
        s = self._running()
        self.assertEqual(services.force_kill_sample(self.db, s.id), "killed")
        self.assertIn("rq-run", self.stopped)
        _run, [q] = self.make_run(1, job_status=models.JOB_QUEUED)
        q.job.rq_id = "rq-q2"
        self.db.commit()
        self.assertEqual(services.force_kill_sample(self.db, q.id), "cancelled")
        self.assertIn("rq-q2", self.cancelled)


class TestStillOurs(PortalTest):
    def test_ownership_guard(self):
        _run, [s] = self.make_run(1, job_status=models.JOB_RUNNING)
        s.job.rq_id = "rq-A"
        self.db.commit()
        pk = s.job.id
        # Still ours: RUNNING with the matching rq id.
        self.assertTrue(jobs._still_ours(self.db, pk, "rq-A"))
        # job_pk None (RUNNING was never committed) -> safe to record.
        self.assertTrue(jobs._still_ours(self.db, None, "rq-A"))
        # owned_rq None (sync/no-RQ) -> status-only check, still RUNNING -> True.
        self.assertTrue(jobs._still_ours(self.db, pk, None))
        # A concurrent Clear moved it off RUNNING -> not ours.
        s.job.status = models.JOB_PENDING
        self.db.commit()
        self.db.expire_all()
        self.assertFalse(jobs._still_ours(self.db, pk, "rq-A"))
        # Back to RUNNING but a NEW rq id (clear-then-requeue) -> not ours.
        s2 = self.db.get(models.Sample, s.id)
        s2.job.status = models.JOB_RUNNING
        s2.job.rq_id = "rq-B"
        self.db.commit()
        self.db.expire_all()
        self.assertFalse(jobs._still_ours(self.db, pk, "rq-A"))

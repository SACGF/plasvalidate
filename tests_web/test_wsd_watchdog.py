"""The watchdog reaps only what is really stuck, and recovers what the queue lost.

- Extra candidate sizes (multi-size and the tandem re-run) run in sibling
  <barcode>__size<N> dirs; the watchdog only watched the base subtree, so a healthy fan-out
  was killed as "stalled" after 15 minutes.
- When Redis lost queued jobs (a restart of the non-persistent broker, a flush, the admin
  purge), they were parked at PENDING "for a re-launch to pick up", and nothing did: a no-login
  run has no owner to press Run, so it sat pending for good.
- If the RQ registries couldn't be read while the broker still answered ping, every running
  job looked lost and every queued job orphaned."""

from __future__ import annotations

import datetime as dt
import os
import time

from tests_web.harness import PortalTest

from plasvalidate import configs, jobs, models
from plasvalidate.config import ANON_OWNER_EMAIL, settings


class MultiSizeActivityTest(PortalTest):
    def _running_job(self):
        run, [s] = self.make_run(1, job_status=models.JOB_RUNNING)
        base = settings.scratch_dir / f"run{run.id}" / s.barcode
        base.mkdir(parents=True, exist_ok=True)
        marker = base / "_multisize.json"
        marker.write_text('{"n": 3}')
        old = time.time() - (jobs.STALL_TIMEOUT + 5 * 60)
        os.utime(marker, (old, old))                       # fan-out started past the limit
        s.job.subtree_path = str(base)
        s.job.started_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(seconds=jobs.STALL_TIMEOUT + 10 * 60)
        s.job.rq_id = "rq-live"
        self.active.add("rq-live")                         # RQ still has it: not a lost worker
        self.db.commit()
        return run, s

    def test_a_candidate_writing_in_its_sibling_dir_keeps_the_job_alive(self):
        run, s = self._running_job()
        sib = settings.scratch_dir / f"run{run.id}" / f"{s.barcode}__size5000" / "06_assemble"
        sib.mkdir(parents=True, exist_ok=True)
        (sib / "assembly.log").write_text("still assembling\n")
        jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(s.job).status, models.JOB_RUNNING)
        self.assertEqual(self.stopped, [])

    def test_a_really_silent_fan_out_is_still_reaped(self):
        run, s = self._running_job()
        sib = settings.scratch_dir / f"run{run.id}" / f"{s.barcode}__size5000" / "06_assemble"
        sib.mkdir(parents=True, exist_ok=True)
        f = sib / "assembly.log"
        f.write_text("stuck\n")
        old = time.time() - (jobs.STALL_TIMEOUT + 5 * 60)
        os.utime(f, (old, old))
        jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(s.job).status, models.JOB_ERROR)

    def test_another_barcodes_candidates_do_not_count(self):
        run, s = self._running_job()
        other = settings.scratch_dir / f"run{run.id}" / "barcode99__size5000"
        other.mkdir(parents=True, exist_ok=True)
        (other / "x.log").write_text("busy\n")
        jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(s.job).status, models.JOB_ERROR)


class LostQueueRecoveryTest(PortalTest):
    def _queued_job(self, *, anonymous: bool):
        if anonymous:       # made when the database is set up
            owner = self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).one()
        else:
            owner = models.User(email="lab@t.test", password_hash="x")
            self.db.add(owner)
            self.db.flush()
        run = models.Run(name="r", raw_path="/nonexistent", owner_id=owner.id,
                         status="running", submitted=True)
        self.db.add(run)
        self.db.flush()
        s = models.Sample(run_id=run.id, barcode="barcode01", alias="barcode01")
        self.db.add(s)
        self.db.flush()
        job = models.Job(sample_id=s.id, status=models.JOB_QUEUED, rq_id="rq-lost",
                         queued_at=dt.datetime.now(dt.timezone.utc) - dt.timedelta(minutes=10))
        self.db.add(job)
        self.db.commit()
        return job                                        # "rq-lost" is in no queue or registry

    def test_a_lost_anonymous_job_is_requeued_on_the_low_lane(self):
        job = self._queued_job(anonymous=True)
        jobs.reap_stalled_jobs()
        job = self.reload(job)
        self.assertEqual(job.status, models.JOB_QUEUED)
        self.assertEqual([sid for sid, _ in self.enqueued], [job.sample_id])
        self.assertEqual(self.enqueued_low, [job.sample_id])
        self.assertEqual(job.rq_id, self.enqueued[0][1])   # the id committed is the one queued
        self.assertNotEqual(job.rq_id, "rq-lost")

    def test_a_lost_signed_in_job_is_requeued_on_the_normal_lane(self):
        job = self._queued_job(anonymous=False)
        jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(job).status, models.JOB_QUEUED)
        self.assertEqual(len(self.enqueued), 1)
        self.assertEqual(self.enqueued_low, [])

    def test_a_job_popped_while_the_watchdog_looks_is_left_alone(self):
        # a worker's pop takes the id off the queue a few ms before it is registered as
        # started; a snapshot in that gap made the job look lost, and requeueing it
        # superseded the run the worker had just started (the sample then errored)
        job = self._queued_job(anonymous=False)
        from unittest import mock
        snapshots = [set(), {"rq-lost"}]            # the second look sees it started
        with mock.patch.object(jobs, "_active_rq_ids",
                               lambda: snapshots.pop(0) if len(snapshots) > 1 else snapshots[0]), \
                mock.patch.object(jobs, "ORPHAN_RECHECK_SECONDS", 0, create=True):
            jobs.reap_stalled_jobs()
        job = self.reload(job)
        self.assertEqual(job.rq_id, "rq-lost")
        self.assertEqual(self.enqueued, [])

    def test_nothing_is_requeued_if_the_second_look_cannot_be_read(self):
        from unittest import mock
        job = self._queued_job(anonymous=False)
        snapshots = [set(), None]
        with mock.patch.object(jobs, "_active_rq_ids",
                               lambda: snapshots.pop(0) if len(snapshots) > 1 else snapshots[0]), \
                mock.patch.object(jobs, "ORPHAN_RECHECK_SECONDS", 0, create=True):
            jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(job).rq_id, "rq-lost")
        self.assertEqual(self.enqueued, [])

    def test_if_requeueing_fails_the_job_waits_at_pending(self):
        job = self._queued_job(anonymous=True)
        self._enqueue_fail_at = 0
        jobs.reap_stalled_jobs()
        job = self.reload(job)
        self.assertEqual(job.status, models.JOB_PENDING)
        self.assertIsNone(job.rq_id)


class UnreadableRegistryTest(PortalTest):
    def test_nothing_is_reaped_or_requeued_when_the_registries_cannot_be_read(self):
        self._patch(jobs, "_active_rq_ids", lambda: None)
        run, [r, q] = self.make_run(2, job_status=models.JOB_RUNNING)
        r.job.started_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(minutes=10)
        r.job.rq_id = "rq-running"
        q.job.status = models.JOB_QUEUED
        q.job.rq_id = "rq-queued"
        q.job.queued_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(minutes=10)
        self.db.commit()
        jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(r.job).status, models.JOB_RUNNING)
        self.assertEqual(self.reload(q.job).status, models.JOB_QUEUED)
        self.assertEqual(self.enqueued, [])

    def test_active_rq_ids_signals_an_unreadable_registry(self):
        class Boom:
            def __init__(self, *a, **k):
                raise ConnectionError("registry read failed")
        import rq.registry
        self._patch(rq.registry, "StartedJobRegistry", Boom)
        real_active_rq_ids = self._orig[(jobs, "_active_rq_ids")]    # the harness fakes it
        self.assertIsNone(real_active_rq_ids())


class TimeoutBudgetTest(PortalTest):
    def test_the_portal_medaka_timeout_is_ten_minutes(self):
        self.assertEqual(configs.merge_pipeline_config(None, threads=1).medaka_timeout, 600)

    def test_a_legitimate_medaka_pass_cannot_be_reaped_as_stalled(self):
        # the watchdog must never be the first to stop a pass Medaka's own timeout allows
        pc = configs.merge_pipeline_config(None, threads=1)
        self.assertLess(pc.medaka_timeout, jobs.STALL_TIMEOUT)

    def test_no_step_the_portal_allows_can_be_reaped_as_stalled(self):
        # a silent pLannotate hang (its first try is killed at 5 min, the retry at 25) or a
        # Flye run up to the portal's 30 min cap was reaped at 15 min: the whole job errored,
        # with no deliverables, instead of an unannotated WARN or a Flye timeout
        longest = max(configs.PORTAL_LIMITS["flye_timeout"][1],
                      configs.PORTAL_LIMITS["medaka_timeout"][1],
                      jobs.ANNOTATE_BUDGET)
        self.assertGreaterEqual(jobs.ANNOTATE_BUDGET, 30 * 60)
        self.assertGreaterEqual(jobs.STALL_TIMEOUT, longest + 5 * 60)


class LostComparisonTest(PortalTest):
    """A design comparison whose worker died stayed QUEUED or RUNNING for good: nothing else
    finishes it, and a no-login visitor behind it could never start another comparison."""

    def _comparison(self, status, rq_id="rq-gone", age_s=10 * 60):
        run, [s] = self.make_run(1, job_status=models.JOB_DONE)
        rs = models.ReferenceSet(owner_id=run.owner_id, name="designs")
        self.db.add(rs)
        self.db.flush()
        v = models.RefValidation(sample_id=s.id, set_id=rs.id, status=status, rq_id=rq_id,
                                 created_at=dt.datetime.now(dt.timezone.utc)
                                 - dt.timedelta(seconds=age_s))
        self.db.add(v)
        self.db.commit()
        return v

    def test_a_comparison_its_worker_lost_is_failed(self):
        for status in (models.JOB_QUEUED, models.JOB_RUNNING):
            with self.subTest(status=status):
                v = self.reload(self._comparison(status))
                jobs.reap_stalled_jobs()
                v = self.reload(v)
                self.assertEqual(v.status, models.JOB_ERROR)
                self.assertIn("lost", v.error)
                self.assertIsNotNone(v.finished_at)

    def test_a_comparison_the_queue_still_holds_is_left_alone(self):
        v = self._comparison(models.JOB_RUNNING, rq_id="rq-live")
        self.active.add("rq-live")
        jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(v).status, models.JOB_RUNNING)

    def test_a_comparison_just_queued_is_left_alone(self):
        v = self._comparison(models.JOB_QUEUED, rq_id=None, age_s=5)
        jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(v).status, models.JOB_QUEUED)

    def test_nothing_is_failed_while_the_queue_cannot_be_read(self):
        from unittest import mock
        v = self._comparison(models.JOB_RUNNING)
        with mock.patch.object(jobs, "_active_rq_ids", lambda: None):
            jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(v).status, models.JOB_RUNNING)

    def test_a_comparison_popped_while_the_watchdog_looks_is_left_alone(self):
        from unittest import mock
        v = self._comparison(models.JOB_QUEUED)
        snapshots = [set(), {"rq-gone"}]
        with mock.patch.object(jobs, "_active_rq_ids",
                               lambda: snapshots.pop(0) if len(snapshots) > 1 else snapshots[0]), \
                mock.patch.object(jobs, "ORPHAN_RECHECK_SECONDS", 0, create=True):
            jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(v).status, models.JOB_QUEUED)

    def test_a_never_queued_comparison_waits_while_the_queue_cannot_be_read(self):
        from unittest import mock
        v = self._comparison(models.JOB_QUEUED, rq_id=None)
        with mock.patch.object(jobs, "_active_rq_ids", lambda: None):
            jobs.reap_stalled_jobs()
        self.assertEqual(self.reload(v).status, models.JOB_QUEUED)

    def test_a_live_comparison_costs_no_second_look(self):
        from unittest import mock
        self._comparison(models.JOB_RUNNING, rq_id="rq-live")
        looks = []
        with mock.patch.object(jobs, "_active_rq_ids",
                               lambda: looks.append(1) or {"rq-live"}):
            jobs.reap_stalled_jobs()
        self.assertEqual(len(looks), 1)

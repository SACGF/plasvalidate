"""Tests for the anonymous one-click sample run + the low-priority queue lane.

Covers: (1) `enqueue_sample` routes to the right RQ lane; (2) `submit_run(low_priority=True)`
threads through `_launch` to the low lane; (3) `_job_row` surfaces a queued job's position;
(4) the public no-auth routes (`/demo/reads`, `/demo` run button).
"""

from __future__ import annotations

import unittest

from tests_web.harness import PortalTest   # sets the temp-DB env, imports plasvalidate

from plasvalidate import app as webapp
from plasvalidate import jobs, models, services


class SampleRunServiceTest(PortalTest):
    def test_submit_run_low_priority_routes_to_low_lane(self):
        run, samples = self.make_run(2, job_status=models.JOB_PENDING)
        n = services.submit_run(self.db, run.id, low_priority=True)
        self.assertEqual(n, 2)
        self.assertEqual(sorted(self.enqueued_low), sorted(s.id for s in samples))

    def test_submit_run_default_is_normal_lane(self):
        run, samples = self.make_run(2, job_status=models.JOB_PENDING)
        services.submit_run(self.db, run.id)
        self.assertEqual(self.enqueued_low, [])                 # nothing on the low lane
        self.assertEqual(len(self.enqueued), 2)                 # both still enqueued (normal)

    def test_job_row_reports_queue_position_only_while_queued(self):
        run, (sample,) = self.make_run(1, job_status=models.JOB_QUEUED)
        sample.job.rq_id = "rq-abc"
        self.db.commit()
        row = webapp._job_row(sample, {"rq-abc": 4})
        self.assertEqual(row["queue_pos"], 4)
        # no positions map -> None; not-queued -> None
        self.assertIsNone(webapp._job_row(sample)["queue_pos"])
        sample.job.status = models.JOB_DONE
        self.db.commit()
        self.assertIsNone(webapp._job_row(sample, {"rq-abc": 4})["queue_pos"])

    def test_sample_user_is_get_or_create_and_not_loginable(self):
        u1 = webapp._sample_user(self.db)
        u2 = webapp._sample_user(self.db)
        self.assertEqual(u1.id, u2.id)                          # idempotent
        self.assertFalse(u1.is_superuser)
        self.assertEqual(u1.password_hash, models.OAUTH_NO_PASSWORD_SENTINEL)


class EnqueueLaneTest(unittest.TestCase):
    """The real `enqueue_sample` lane selection (the harness fakes enqueue, so exercise the
    genuine function here by faking the two Queue objects' enqueue)."""

    def test_enqueue_sample_selects_lane(self):
        rec = {"normal": [], "low": []}

        class _Job:
            def __init__(self, jid):
                self.id = jid

        def fake(bucket):
            def _enq(func, sample_id, *, job_timeout=None, job_id=None):
                rec[bucket].append(sample_id)
                return _Job(job_id or "x")
            return _enq

        on, ol = jobs.queue.enqueue, jobs.queue_low.enqueue
        jobs.queue.enqueue = fake("normal")
        jobs.queue_low.enqueue = fake("low")
        try:
            jobs.enqueue_sample(11, "id11")
            jobs.enqueue_sample(22, "id22", low_priority=True)
        finally:
            jobs.queue.enqueue, jobs.queue_low.enqueue = on, ol
        self.assertEqual(rec["normal"], [11])
        self.assertEqual(rec["low"], [22])


class PublicRouteTest(unittest.TestCase):
    def setUp(self):
        from fastapi.testclient import TestClient
        self.client = TestClient(webapp.app)

    def test_demo_reads_download_no_auth(self):
        r = self.client.get("/demo/reads")
        self.assertEqual(r.status_code, 200)
        self.assertIn("gzip", r.headers.get("content-type", ""))
        self.assertTrue(len(r.content) > 1000)                  # the bundled reads

    def test_demo_page_offers_the_sample_run(self):
        r = self.client.get("/demo")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Run sample data", r.text)
        self.assertIn("/demo/reads", r.text)


if __name__ == "__main__":
    unittest.main()

"""Reference-set validation launch tests.

Covers references.start_set_validation's enqueue ordering: a broker blip between the
queue_available() check and the enqueue must not leave an orphaned QUEUED RefValidation
with rq_id=NULL that no worker will ever pick up (the audit's references-queued-orphan bug).

Run (web env, repo root):  python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

from tests_web.harness import PortalTest, jobs, models  # noqa: F401  (sets up test env first)
from plasvalidate import references


class TestStartSetValidation(PortalTest):
    def _make_set(self, sample):
        """A reference set with one reference, owned by the sample's run owner."""
        owner_id = sample.run.owner_id
        rs = models.ReferenceSet(owner_id=owner_id, name="refs")
        self.db.add(rs)
        self.db.flush()
        ref = models.Reference(set_id=rs.id, name="ref1",
                               full_path=f"/nonexistent/{rs.id}.full.fasta", full_length=10)
        self.db.add(ref)
        self.db.commit()
        return rs

    def test_happy_path_queues_validation(self):
        _run, [sample] = self.make_run(1)
        rs = self._make_set(sample)
        self._patch(jobs, "enqueue_reference_validation", lambda vid: f"rq-val-{vid}")

        v = references.start_set_validation(self.db, sample.id, rs.id)

        self.assertEqual(v.status, models.JOB_QUEUED)
        self.assertEqual(v.rq_id, f"rq-val-{v.id}")
        self.assertEqual(self.db.query(models.RefValidation).count(), 1)

    def test_enqueue_failure_leaves_no_orphaned_queued_row(self):
        _run, [sample] = self.make_run(1)
        rs = self._make_set(sample)

        def _boom(_vid):
            raise RuntimeError("broker down (simulated)")   # like a redis ConnectionError

        self._patch(jobs, "enqueue_reference_validation", _boom)

        # queue_available() is patched True by the harness, so this reproduces the TOCTOU:
        # the broker drops only at enqueue time. It must surface as a ValueError (the route
        # only catches ValueError -> 400), not the raw broker error (-> 500).
        with self.assertRaises(ValueError):
            references.start_set_validation(self.db, sample.id, rs.id)

        # No row survives stuck at QUEUED with rq_id=NULL.
        self.db.expire_all()
        self.assertEqual(self.db.query(models.RefValidation).count(), 0)

"""A deleted run's annotation-cache entries go with it (1.3.1, D1).

The annotate step records its cache key (11_annotate/<barcode>.cache_key); the job keeps it
(Job.annotate_key). Deleting a run, removing samples or clearing them removes those entries,
unless another sample still in the database (any run, any owner, an archive) records the same
key. Entries made before 1.3.1 have no recorded key and age out as before.

Run (web env, repo root):  python -m unittest tests_web.test_annotate_cache_cleanup -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import hashlib
import json

from validation_engine import annotate_cache

from plasvalidate import jobs, models, services
from plasvalidate.config import settings

from tests_web.harness import PortalTest


def _key(n: int) -> str:
    return hashlib.sha256(str(n).encode()).hexdigest()


class CacheCleanupTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.cache = annotate_cache.make(True, settings.annotate_cache_dir,
                                         settings.annotate_cache_gb)

    def entry(self, key: str):
        d = self.cache.base / key[:2] / key
        d.mkdir(parents=True, exist_ok=True)
        (d / annotate_cache.MANIFEST).write_text(json.dumps({"key": key, "files": []}))
        return d

    def run_with(self, *keys):
        run, samples = self.make_run(len(keys), job_status=models.JOB_DONE)
        run.submitted = True
        for s, k in zip(samples, keys):
            s.job.annotate_key = k
        self.db.commit()
        return run, samples

    def test_deleting_a_run_removes_its_entries(self):
        a, b = self.entry(_key(1)), self.entry(_key(2))
        run, _ = self.run_with(_key(1), _key(2))
        services.delete_run(self.db, run.id)
        self.assertFalse(a.exists())
        self.assertFalse(b.exists())

    def test_an_entry_another_run_uses_stays(self):
        shared = self.entry(_key(1))
        run, _ = self.run_with(_key(1))
        self.run_with(_key(1))                      # another account's run, the same plasmid
        services.delete_run(self.db, run.id)
        self.assertTrue(shared.exists())

    def test_an_archive_keeps_it_too(self):
        e = self.entry(_key(3))
        run, _ = self.run_with(_key(3))
        services.archive_run(self.db, self.db.get(models.Run, run.id))
        services.delete_run(self.db, run.id)
        self.assertTrue(e.exists())

    def test_removing_and_clearing_samples(self):
        e1, e2, e3 = self.entry(_key(1)), self.entry(_key(2)), self.entry(_key(3))
        run, (s1, s2, s3) = self.run_with(_key(1), _key(2), _key(3))
        services.delete_samples(self.db, run.id, [s1.id])
        self.assertFalse(e1.exists())
        services.clear_samples(self.db, run.id, [s2.id])
        self.assertFalse(e2.exists())
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.Sample, s2.id).job.annotate_key)
        self.assertTrue(e3.exists())

    def test_size_candidates_record_several(self):
        e1, e2 = self.entry(_key(1)), self.entry(_key(2))
        run, _ = self.run_with(f"{_key(1)} {_key(2)}")
        services.delete_run(self.db, run.id)
        self.assertFalse(e1.exists() or e2.exists())

    def test_the_job_reads_the_keys_the_step_wrote(self):
        sub = settings.scratch_dir / "run99" / "barcode01"
        (sub / "11_annotate").mkdir(parents=True)
        (sub / "11_annotate" / "barcode01.cache_key").write_text(_key(1) + "\n")
        cand = sub.parent / "barcode01__size5000" / "11_annotate"
        cand.mkdir(parents=True)
        (cand / "barcode01.cache_key").write_text(_key(2) + "\n")
        self.assertEqual(jobs._annotate_keys(sub, "barcode01"), f"{_key(1)} {_key(2)}")
        (cand / "barcode01.cache_key").write_text("../../not-a-key\n")
        self.assertEqual(jobs._annotate_keys(sub, "barcode01"), _key(1))

    def test_a_run_from_before_1_3_1_deletes_cleanly(self):
        e = self.entry(_key(5))
        run, _ = self.run_with(None)
        services.delete_run(self.db, run.id)
        self.assertTrue(e.exists())                 # unknown: it ages out as before


if __name__ == "__main__":
    import unittest
    unittest.main()

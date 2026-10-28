"""The watchdog tick runs every storage sweep, the pLannotate cache prune included, and only on
the web worker that holds the lock.

Run:  python -m unittest tests_web.test_watchdog_tick -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: forces the throwaway test environment before plasvalidate loads)

import asyncio
import unittest
from unittest import mock

from plasvalidate import app as webapp


class WatchdogTickTest(unittest.TestCase):
    def _tick(self, locked: bool) -> list[str]:
        calls: list[str] = []
        names = ["purge_orphan_uploads", "sweep_stale_parts", "purge_expired_inputs",
                 "purge_expired_runs", "prune_annotate_cache"]
        with mock.patch.object(webapp.jobs, "try_monitor_lock", return_value=locked), \
                mock.patch.object(webapp.jobs, "reap_stalled_jobs",
                                  side_effect=lambda: calls.append("reap_stalled_jobs")), \
                mock.patch.object(webapp.jobs, "sweep_idle_scratch",
                                  side_effect=lambda: calls.append("sweep_idle_scratch")), \
                mock.patch.object(webapp.mail, "sweep",
                                  side_effect=lambda: calls.append("mail.sweep")), \
                mock.patch.object(webapp, "_prune_error_log",
                                  side_effect=lambda: calls.append("error log")), \
                mock.patch.multiple(webapp.services, **{
                    n: mock.Mock(side_effect=lambda n=n: calls.append(n)) for n in names}):
            asyncio.run(webapp._watchdog_tick())
        return calls

    def test_a_tick_prunes_the_annotate_cache_with_the_other_sweeps(self):
        self.assertEqual(self._tick(True), ["reap_stalled_jobs", "purge_orphan_uploads",
                                            "sweep_stale_parts", "purge_expired_inputs",
                                            "purge_expired_runs", "prune_annotate_cache",
                                            "sweep_idle_scratch", "mail.sweep", "error log"])

    def test_a_broken_error_log_does_not_stop_the_tick(self):
        with mock.patch.object(webapp.errorlog, "prune", side_effect=RuntimeError("no table")), \
                self.assertLogs("plasvalidate", "WARNING") as logs:
            webapp._prune_error_log()                     # must not raise
        self.assertIn("error log not pruned", logs.output[0])

    def test_a_worker_without_the_lock_does_nothing(self):
        self.assertEqual(self._tick(False), [])


if __name__ == "__main__":
    unittest.main()

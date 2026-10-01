"""A barcode whose worker dies (killed for memory, say) is that barcode's error, not a hang.

multiprocessing.Pool never returns a task whose worker was killed, so imap_unordered waited for
ever and one out-of-memory barcode (a 22 kb repeat plasmid's read consensus peaked at 19 GB)
hung the whole run. The barcodes now go to long-lived workers one at a time over their own
pipe: the parent knows which barcode each worker holds, records a dead worker's barcode as an
error (with the marker QC fails it on) and starts a replacement for the rest.

Run:  python -m unittest tests.test_barcode_workers -v
"""

from __future__ import annotations

import os
import signal
import tempfile
import unittest
from pathlib import Path

from validation_engine import cli
from validation_engine import pipeline as pipeline_mod


def _task_fn(task):
    name, subtree = task[0], task[2]
    if name == "die":
        os.kill(os.getpid(), signal.SIGKILL)
    if name == "raise":
        raise RuntimeError("boom")
    return pipeline_mod.BarcodeResult(barcode=name, subtree=subtree, produced=True,
                                      length=100 + os.getpid() % 1)


def _pid_fn(task):
    return pipeline_mod.BarcodeResult(barcode=task[0], subtree=task[2], error=str(os.getpid()))


class TestBarcodeWorkers(unittest.TestCase):
    def _tasks(self, names):
        d = Path(tempfile.mkdtemp())
        return [(n, None, d / n) for n in names], d

    def test_every_barcode_comes_back(self):
        tasks, _ = self._tasks([f"bc{i:02d}" for i in range(12)])
        got = []
        cli._run_barcodes(tasks, 3, _task_fn, got.append)
        self.assertEqual(sorted(r.barcode for r in got), [t[0] for t in tasks])
        self.assertTrue(all(r.status == "ok" for r in got))

    def test_a_killed_worker_is_its_barcodes_error_and_the_rest_finish(self):
        tasks, d = self._tasks(["bc01", "die", "bc02", "bc03", "die2", "bc04"])
        tasks[4] = ("die", None, d / "die2")
        got = []
        cli._run_barcodes(tasks, 2, _task_fn, got.append)
        by = {(r.barcode, str(r.subtree)): r for r in got}
        self.assertEqual(len(got), 6)
        dead = [r for r in got if r.status == "error"]
        self.assertEqual(len(dead), 2)
        for r in dead:
            self.assertIn("worker process was killed", r.error)
            self.assertTrue((r.subtree / pipeline_mod.ERROR_FILENAME).is_file())
        self.assertEqual(sorted(r.barcode for r in got if r.status == "ok"),
                         ["bc01", "bc02", "bc03", "bc04"])
        self.assertTrue(by)

    def test_workers_are_reused_across_barcodes(self):
        tasks, _ = self._tasks([f"bc{i:02d}" for i in range(8)])
        got = []
        cli._run_barcodes(tasks, 2, _pid_fn, got.append)
        self.assertLessEqual(len({r.error for r in got}), 2)      # two worker processes

    def test_an_exception_in_a_task_is_that_barcodes_error(self):
        tasks, _ = self._tasks(["bc01", "raise", "bc02"])
        got = []
        cli._run_barcodes(tasks, 2, _task_fn, got.append)
        r = next(r for r in got if r.barcode == "raise")
        self.assertEqual(r.status, "error")
        self.assertIn("boom", r.error)
        self.assertEqual(len(got), 3)


if __name__ == "__main__":
    unittest.main(verbosity=2)

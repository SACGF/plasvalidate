"""Regression test for the per-run upload-cap TOCTOU (portal upload-cap-toctou).

The per-run 20 GB upload cap used to be a read-check-then-increment: the handler read the
.uploaded_bytes counter to size a file's budget and only incremented it AFTER streaming, so N
parallel uploads in one session each saw the same pre-increment total and each claimed the full
remaining budget - overshooting the cap ~N times. ``_reserve_session_bytes`` now does the check
and the increment atomically under one exclusive lock; this hammers it from many threads and
asserts the cap is never over-subscribed.

Web-stack test, so it lives in ``tests_web/`` (see harness.py). Run in the web env:
    python -m unittest discover -s tests_web -v
"""

from __future__ import annotations

import os
import tempfile
import threading
import unittest

# Settings are built from the environment at import time; point them at throwaway dirs BEFORE
# importing any plasvalidate module (mirrors tests_web/harness.py).
_TMP = tempfile.mkdtemp(prefix="pv-upcap-test-")
os.environ.setdefault("DATABASE_URL", f"sqlite:///{_TMP}/test.db")
os.environ.setdefault("PLASVALIDATE_DATA_DIR", f"{_TMP}/data")
os.environ.setdefault("PLASVALIDATE_SCRATCH_DIR", f"{_TMP}/scratch")
os.environ.setdefault("PLASVALIDATE_SECRET_KEY", "test-secret-key")
os.environ.setdefault("REDIS_URL", "redis://127.0.0.1:6379/0")   # never actually connected

from pathlib import Path  # noqa: E402

from plasvalidate import app as web  # noqa: E402


class UploadCapReserveTest(unittest.TestCase):
    def setUp(self):
        web.settings.data_dir.mkdir(parents=True, exist_ok=True)
        self.session = Path(tempfile.mkdtemp(prefix="session-", dir=_TMP))
        # Shrink the per-run cap so it (not the machine's real disk) is the binding limit.
        self._orig_cap = web.MAX_RUN_BYTES
        web.MAX_RUN_BYTES = 10 * 1024 * 1024      # 10 MiB
        self.addCleanup(setattr, web, "MAX_RUN_BYTES", self._orig_cap)
        # Pin disk headroom well above the cap so this test measures the per-run cap, not the
        # test host's real (possibly >75%-full) filesystem, which would otherwise bind to 0.
        import shutil
        Usage = type("Usage", (), {})
        du = Usage(); du.total, du.used, du.free = 10 ** 12, 0, 10 ** 12
        self._orig_du = shutil.disk_usage
        shutil.disk_usage = lambda _p: du
        self.addCleanup(setattr, shutil, "disk_usage", self._orig_du)

    def _counter(self) -> int:
        return int((self.session / ".uploaded_bytes").read_text())

    def test_reserve_and_release_roundtrip(self):
        cap = web.MAX_RUN_BYTES
        got = web._reserve_session_bytes(self.session, cap // 4)
        self.assertEqual(got, cap // 4)
        self.assertEqual(self._counter(), cap // 4)
        # Release the half we "didn't write"; the counter tracks what actually landed.
        web._release_session_bytes(self.session, got // 2)
        self.assertEqual(self._counter(), cap // 4 - got // 2)

    def test_reserve_clamps_to_cap(self):
        # Asking for more than the whole cap grants only the cap, and the next reserve gets 0.
        self.assertEqual(web._reserve_session_bytes(self.session, web.MAX_RUN_BYTES * 4),
                         web.MAX_RUN_BYTES)
        self.assertEqual(web._reserve_session_bytes(self.session, 1), 0)
        self.assertEqual(self._counter(), web.MAX_RUN_BYTES)

    def test_parallel_reservations_do_not_oversubscribe(self):
        cap = web.MAX_RUN_BYTES
        per_file = cap // 8                # 16 files racing for room for only ~8 of them
        n_threads = 16
        results: list[int] = []
        results_lock = threading.Lock()
        gate = threading.Barrier(n_threads)

        def worker():
            gate.wait()                    # release every thread together to maximise the race
            g = web._reserve_session_bytes(self.session, per_file)
            with results_lock:
                results.append(g)

        threads = [threading.Thread(target=worker) for _ in range(n_threads)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()

        total = sum(results)
        # The invariant the fix guarantees: the sum of everything granted never exceeds the cap,
        # and the persisted counter equals exactly what was handed out (no lost increments). The
        # pre-fix check-then-increment would let each racer grant `per_file`, blowing past `cap`.
        self.assertLessEqual(total, cap)
        self.assertEqual(self._counter(), total)
        # The budget really was scarce, so the cap had to refuse at least one racer.
        self.assertEqual(total, cap - (cap % per_file))
        self.assertIn(0, results)


if __name__ == "__main__":
    unittest.main()

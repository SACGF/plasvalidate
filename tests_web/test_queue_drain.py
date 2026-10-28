"""Draining the pipeline queue before a redeploy.

scripts/redeploy.sh used to stop the service straight away, which killed every barcode that
was running: those samples ended as errored ("worker lost communication"), and a no-login
user could only upload the whole run again. It now runs ``plasvalidate drain`` first, which
suspends the RQ workers (each finishes the barcode it is on and takes nothing new) and waits
until none is busy, and ``plasvalidate resume`` once the new code answers.

The drain must never report a drained queue it did not see: seeing no workers at all most
likely means it is looking at the wrong Redis, so it refuses rather than let the redeploy
kill whatever is running. It also never imports the portal's settings, which would create a
data directory and a session secret wherever the operator happens to run it.

Run (web env, repo root):  python -m unittest tests_web.test_queue_drain -v
"""
from __future__ import annotations

import contextlib
import io
import os
import shutil
import signal
import subprocess
import sys
import time
import unittest
from pathlib import Path

from plasvalidate import queue_drain

REPO = Path(__file__).resolve().parent.parent
PARK = 1        # seconds between an idle test worker's looks at the suspension
# A real-queue test takes about 10 s. One that takes this long has hung (a worker stuck in a
# fork, a clean-up waiting on it), so it fails instead of stopping the whole run.
LIMIT = 180


class _Fake:
    """Stands in for Redis + RQ: a scripted list of busy-worker snapshots, one per poll."""

    def __init__(self, snapshots, workers=1, unparked=None):
        self.snapshots = list(snapshots)
        self.workers = workers
        self.unparked = list(unparked or [[]])      # idle workers not yet parked, per poll
        self.calls = []

    def install(self, test):
        test.addCleanup(setattr, queue_drain, "_suspend", queue_drain._suspend)
        test.addCleanup(setattr, queue_drain, "_resume", queue_drain._resume)
        test.addCleanup(setattr, queue_drain, "busy_workers", queue_drain.busy_workers)
        test.addCleanup(setattr, queue_drain, "unparked_workers", queue_drain.unparked_workers)
        test.addCleanup(setattr, queue_drain, "worker_count", queue_drain.worker_count)
        queue_drain._suspend = lambda conn: self.calls.append("suspend")
        queue_drain._resume = lambda conn: self.calls.append("resume")
        queue_drain.worker_count = lambda conn: self.workers
        queue_drain.unparked_workers = (
            lambda conn: self.unparked.pop(0) if len(self.unparked) > 1 else self.unparked[0])

        def busy(conn):
            self.calls.append("check")
            return self.snapshots.pop(0) if len(self.snapshots) > 1 else self.snapshots[0]
        queue_drain.busy_workers = busy


class _Clock:
    def __init__(self):
        self.t = 0.0

    def now(self):
        return self.t

    def sleep(self, s):
        self.t += s


class DrainTest(unittest.TestCase):
    def _drain(self, fake, timeout=600):
        fake.install(self)
        clock, out = _Clock(), io.StringIO()
        result = queue_drain.drain(object(), timeout=timeout, poll=30, out=out,
                                   clock=clock.now, sleep=clock.sleep)
        return result, out.getvalue(), clock.t

    def test_it_suspends_first_and_waits_until_nothing_is_running(self):
        fake = _Fake([[("w1", "run_sample_job(12)")], [("w1", "run_sample_job(12)")], []])
        result, out, waited = self._drain(fake)
        self.assertEqual(result, "drained")
        self.assertEqual(fake.calls[0], "suspend")
        self.assertNotIn("resume", fake.calls)          # stays suspended for the restart
        self.assertEqual(waited, 60)
        self.assertIn("run_sample_job(12)", out)

    def test_on_timeout_the_workers_are_resumed_and_nothing_is_stopped(self):
        fake = _Fake([[("w1", "run_sample_job(7)")]])
        result, out, _ = self._drain(fake, timeout=90)
        self.assertEqual(result, "timeout")
        self.assertEqual(fake.calls[-1], "resume")
        self.assertIn("run_sample_job(7)", out)

    def test_no_workers_at_all_is_refused_not_reported_as_drained(self):
        fake = _Fake([[]], workers=0)
        result, out, _ = self._drain(fake)
        self.assertEqual(result, "no-workers")
        self.assertEqual(fake.calls[-1], "resume")
        self.assertIn("REDIS_URL", out)

    def test_an_interrupt_resumes_the_workers(self):
        fake = _Fake([[("w1", "run_sample_job(3)")]])
        fake.install(self)

        def sleep(_s):
            raise KeyboardInterrupt
        with self.assertRaises(KeyboardInterrupt):
            queue_drain.drain(object(), timeout=600, poll=30, out=io.StringIO(),
                              clock=lambda: 0.0, sleep=sleep)
        self.assertEqual(fake.calls[-1], "resume")

    def test_an_idle_worker_still_waiting_for_a_job_is_not_drained(self):
        # an idle RQ worker blocked on the queue never looks at the suspension, so it would
        # take the next barcode after 'drained' and have it killed by the stop
        fake = _Fake([[]], unparked=[["w2"], ["w2"], []])
        result, out, waited = self._drain(fake)
        self.assertEqual(result, "drained")
        self.assertEqual(waited, 60)
        self.assertIn("w2", out)

    def test_any_other_exit_resumes_the_workers(self):
        # a hang-up (the SSH session dropped), a SIGTERM or a Redis error left every worker
        # suspended with no expiry, so nothing ran until someone typed 'plasvalidate resume'
        fake = _Fake([[("w1", "run_sample_job(3)")]])
        fake.install(self)

        def sleep(_s):
            raise SystemExit(129)
        with self.assertRaises(SystemExit):
            queue_drain.drain(object(), timeout=600, poll=30, out=io.StringIO(),
                              clock=lambda: 0.0, sleep=sleep)
        self.assertEqual(fake.calls[-1], "resume")

    def test_a_hang_up_as_the_suspension_lands_resumes_the_workers(self):
        # Redis has the suspension but the call hasn't returned yet: the hang-up was raised
        # before the drain's try, so nothing resumed the workers. The real-queue test sent its
        # SIGHUP as soon as it saw the key, and under load it sometimes landed there.
        fake = _Fake([[("w1", "run_sample_job(3)")]])
        fake.install(self)

        def suspend(_conn):
            fake.calls.append("suspend")
            raise KeyboardInterrupt
        queue_drain._suspend = suspend
        with self.assertRaises(KeyboardInterrupt):
            queue_drain.drain(object(), timeout=600, poll=30, out=io.StringIO(),
                              clock=lambda: 0.0, sleep=lambda _s: None)
        self.assertEqual(fake.calls, ["suspend", "resume"])


class BusyWorkersTest(unittest.TestCase):
    def test_a_job_deleted_while_it_runs_does_not_end_the_drain(self):
        # deleting a sample mid-run removes its job's hash, and get_current_job raised
        # NoSuchJobError, which ended the drain with exit 1 ("a barcode was still running")
        from rq.exceptions import NoSuchJobError

        class W:
            name = "w1"

            def get_state(self):
                return "busy"

            def get_current_job(self):
                raise NoSuchJobError("gone")

        from unittest import mock
        with mock.patch("rq.Worker.all", return_value=[W()]):
            busy = queue_drain.busy_workers(object())
        self.assertEqual(len(busy), 1)
        self.assertEqual(busy[0][0], "w1")


class ParkingWorkerTest(unittest.TestCase):
    def test_the_portal_worker_parks_while_idle(self):
        from plasvalidate import cli
        import inspect
        self.assertIn("ParkingWorker", inspect.getsource(cli.cmd_worker))

    def test_the_portal_worker_owns_the_medaka_helper(self):
        # RQ forks a process per job, so the helper that keeps medaka imported belongs to
        # the worker (validation_engine.steps.polish.start_medaka_host), not to a job
        from plasvalidate import cli
        import inspect
        self.assertIn("start_medaka_host()", inspect.getsource(cli.cmd_worker))


class CommandTest(unittest.TestCase):
    def test_the_commands_never_load_the_portal_settings(self):
        code = ("import sys, plasvalidate.cli as c\n"
                "p = c.build_parser()\n"
                "p.parse_args(['drain']); p.parse_args(['resume'])\n"
                "import plasvalidate.queue_drain\n"
                "print('plasvalidate.config' in sys.modules)\n")
        env = dict(os.environ, PYTHONPATH=str(REPO))
        out = subprocess.run([sys.executable, "-c", code], cwd=REPO, env=env,
                             capture_output=True, text=True, check=True).stdout.strip()
        self.assertEqual(out, "False")


def _stop(proc) -> None:
    """Stop a test's process without waiting for ever. An RQ worker's first SIGTERM waits for
    the job it is on, a second one (a second or more later) kills the job, then SIGKILL."""
    for send in (proc.terminate, proc.terminate, proc.kill):
        if proc.poll() is not None:
            return
        send()
        try:
            proc.wait(timeout=10)
            return
        except subprocess.TimeoutExpired:
            pass


@unittest.skipUnless(shutil.which("redis-server") and shutil.which("rq"),
                     "needs redis-server and rq on PATH")
class RealQueueTest(unittest.TestCase):
    """Against a throwaway Redis and a real RQ worker: the running job finishes, the queued
    one waits through the drain, and runs once resumed."""

    def setUp(self):
        from redis import Redis

        def too_long(_signum, _frame):
            raise TimeoutError(f"a real-queue test took over {LIMIT} s")
        old = signal.signal(signal.SIGALRM, too_long) or signal.SIG_DFL
        self.addCleanup(signal.signal, signal.SIGALRM, old)
        self.addCleanup(signal.alarm, 0)
        signal.alarm(LIMIT)

        self.tmp = Path(__import__("tempfile").mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        # A socket in the test's own folder, not a TCP port: a free port picked here could be
        # taken by a test running beside this one before redis-server binds it, and the two
        # tests would then share one Redis and see each other's workers and suspension.
        sock = self.tmp / "redis.sock"
        self.url = f"unix://{sock}?db=0"
        self.redis_proc = subprocess.Popen(
            ["redis-server", "--port", "0", "--unixsocket", str(sock), "--unixsocketperm", "700",
             "--save", "", "--appendonly", "no", "--dir", str(self.tmp)],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.addCleanup(_stop, self.redis_proc)
        self.conn = Redis.from_url(self.url)
        self.addCleanup(self.conn.close)
        self.assertTrue(self._wait(self._redis_answers), "the test Redis didn't start")
        # the portal's own worker class, as `plasvalidate worker` runs it (without RQ's
        # scheduler, which forks a process of its own from the threaded worker)
        self.worker = subprocess.Popen(
            ["rq", "worker", "-u", self.url,
             "-w", "plasvalidate.queue_drain.ParkingWorker", "drain-test"],
            env=dict(os.environ, PYTHONPATH=str(REPO), PLASVALIDATE_PARK_SECONDS=str(PARK)),
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.addCleanup(_stop, self.worker)

    def _redis_answers(self) -> bool:
        try:
            return bool(self.conn.ping())
        except Exception:
            return False

    def _stop_job(self, job_id) -> None:
        from rq.command import send_stop_job_command
        with contextlib.suppress(Exception):         # already over
            send_stop_job_command(self.conn, job_id)

    def _wait(self, predicate, limit=60.0):
        # generous: under a full parallel run the worker can take many seconds to start
        end = time.monotonic() + limit
        while time.monotonic() < end:
            if predicate():
                return True
            time.sleep(0.1)
        return False

    def test_drain_waits_for_the_running_job_and_holds_the_queued_one(self):
        from rq import Queue
        q = Queue("drain-test", connection=self.conn)
        first = q.enqueue(time.sleep, 3)
        second = q.enqueue(time.sleep, 0)
        self.assertTrue(self._wait(lambda: first.get_status(refresh=True) == "started"))

        out = io.StringIO()
        self.assertEqual(queue_drain.drain(self.conn, timeout=30, poll=0.5, out=out), "drained")
        self.assertEqual(first.get_status(refresh=True), "finished")
        time.sleep(1.5)                                   # a resumed worker would take it now
        self.assertEqual(second.get_status(refresh=True), "queued")

        queue_drain.resume(self.conn)
        self.assertTrue(self._wait(lambda: second.get_status(refresh=True) == "finished"))

    def test_an_idle_worker_takes_nothing_after_the_drain(self):
        # the worker has been idle since it started, blocked waiting for a job
        from rq import Queue
        self.assertTrue(self._wait(lambda: queue_drain.worker_count(self.conn) == 1))
        time.sleep(1.0)
        out = io.StringIO()
        self.assertEqual(queue_drain.drain(self.conn, timeout=30, poll=0.5, out=out), "drained")
        job = Queue("drain-test", connection=self.conn).enqueue(time.sleep, 0)
        time.sleep(3 * PARK + 1)
        self.assertEqual(job.get_status(refresh=True), "queued")
        queue_drain.resume(self.conn)
        self.assertTrue(self._wait(lambda: job.get_status(refresh=True) == "finished"))

    def test_a_hang_up_mid_drain_resumes_the_workers(self):
        from rq import Queue
        q = Queue("drain-test", connection=self.conn)
        running = q.enqueue(time.sleep, 30)
        # stop the 30 s job at the end, passed or not, or the worker's clean-up waits for it
        self.addCleanup(self._stop_job, running.id)
        self.assertTrue(self._wait(lambda: running.get_status(refresh=True) == "started"))
        env = dict(os.environ, PYTHONPATH=str(REPO), REDIS_URL=self.url)
        proc = subprocess.Popen([sys.executable, "-m", "plasvalidate", "drain", "--timeout",
                                 "120", "--poll", "0.5"], env=env, cwd=REPO,
                                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.addCleanup(_stop, proc)
        # the drain sets its hang-up handler before it suspends, so once the key is there the
        # signal is caught (and the drain resumes even if the suspension call is still
        # returning: DrainTest.test_a_hang_up_as_the_suspension_lands_resumes_the_workers)
        self.assertTrue(self._wait(lambda: bool(self.conn.exists("rq:suspended"))))
        proc.send_signal(signal.SIGHUP)
        self.assertEqual(proc.wait(timeout=60), 130)
        self.assertFalse(self.conn.exists("rq:suspended"))


if __name__ == "__main__":
    unittest.main()

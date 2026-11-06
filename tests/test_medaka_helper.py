"""Polish keeps one Medaka helper process per pipeline process.

Each polish started a Python process that imported medaka and torch (~2-3 CPU-s and ~660 MB)
before it ran ``medaka inference`` and ``medaka sequence``. A pipeline process now keeps one
such process (the helper) and sends it every polish, with that polish's arguments,
environment and working directory. It is restarted after a timeout, a crash, a failed step,
a changed environment or PLASVALIDATE_MEDAKA_HELPER_REQUESTS polishes; a failure surfaces
exactly as it did with a process per polish. In the portal RQ forks a process per job, so the
helper belongs to a small process the RQ worker starts (start_medaka_host) and the job asks it
over a Unix socket. PLASVALIDATE_MEDAKA_HELPER=0 goes back to a process per polish.

These tests use the fake medaka and mini_align of test_wsc_medaka_direct, which re-runs here
with the helper on (DirectMedakaWithHelper).

Run:  python -m unittest tests.test_medaka_helper -v
"""

from __future__ import annotations

import contextlib
import json
import os
import signal
import subprocess
import sys
import time
import unittest
from pathlib import Path
from unittest import mock

from tests import test_wsc_medaka_direct as base
from validation_engine.steps import polish as P

REPO = Path(__file__).resolve().parents[1]


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    try:                                    # a zombie has gone as far as this test cares
        with open(f"/proc/{pid}/stat") as fh:
            return fh.read().rsplit(")", 1)[1].split()[0] != "Z"
    except OSError:
        return True


def _gone(pid: int, within: float = 10.0) -> bool:
    end = time.monotonic() + within
    while time.monotonic() < end:
        if not _alive(pid):
            return True
        time.sleep(0.05)
    return False


def _ppid(pid: int) -> int:
    with open(f"/proc/{pid}/stat") as fh:
        return int(fh.read().rsplit(")", 1)[1].split()[1])


class HelperOn(base.FakeMedaka):
    HELPER = "1"


@unittest.skipUnless(base._HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class DirectMedakaWithHelper(HelperOn, base.DirectMedaka):
    """Every direct-Medaka test, with the helper on. Where a test pinned that the process
    ended with the polish, the helper's version pins that it stays for the next one."""

    def test_the_model_check_and_both_steps_share_one_python_process(self):
        res = self._polish(self._reads(), threads=3, bacteria=True)
        self.assertEqual(res.status, "ok")
        align, = self._calls("mini_align")
        check, = self._calls("from_basecaller")
        infer, seq = self._calls("medaka")
        self.assertEqual({check["pid"], infer["pid"], seq["pid"]}, {infer["pid"]})
        self.assertNotEqual(infer["pid"], align["pid"])
        self.assertEqual((infer["prog"], seq["prog"]), ("medaka", "medaka"))
        self.assertEqual(os.path.realpath(check["cwd"]), os.path.realpath(os.getcwd()))
        self.assertEqual((infer["omp"], seq["omp"]), ("3", "3"))
        self.assertTrue(_alive(infer["pid"]))           # kept for the next polish

    def test_models_this_path_does_not_handle_fall_back(self):
        for mode in ("rle", "dwells", "error", "crash"):
            with self.subTest(mode=mode), mock.patch.dict(os.environ, {"FAKE_RESOLVE": mode}):
                P._RESOLVED.clear()
                seen = self._wrapper_stub()
                # a failed model check is said; a model only the wrapper runs is not news
                said = mode in ("error", "crash")
                with (self.assertLogs(P.log, "INFO") if said else contextlib.nullcontext()) as logs:
                    res = self._polish(self._reads(), out=f"o_{mode}", bacteria=True)
                self.assertEqual(seen, ["medaka_consensus"])
                self.assertEqual(self._calls("mini_align"), [])
                if mode in ("error", "crash"):
                    why = "boom" if mode == "error" else "fake model check crashed"
                    self.assertTrue(any("could not resolve the Medaka model directly" in m
                                        and why in m for m in logs.output))
                    self.assertIn("Medaka's model check failed", res.note)
                    self.assertIn(why, res.note)
                pid = self._calls("from_basecaller")[-1]["pid"]
                # a crash ends it; an answer it could not use leaves it idle for the next
                self.assertEqual(_gone(pid, 2), mode == "crash")

    def test_a_medaka_that_cannot_be_imported_falls_back_to_the_wrapper(self):
        broken = self.tmp / "broken" / "medaka"
        broken.mkdir(parents=True)
        (broken / "__init__.py").write_text("raise ImportError('fake broken medaka')\n")
        helper = P._MedakaHelper(sys.executable, 50)
        self.addCleanup(helper.stop)
        env = dict(os.environ, PYTHONPATH=str(broken.parent))
        res = helper.resolve(True, "", str(self.tmp / "none.fastq"), env, os.getcwd(), None)
        self.assertIn("fake broken medaka", res["error"])


@unittest.skipUnless(base._HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class Reuse(HelperOn, unittest.TestCase):
    def _fasta(self, out):
        return (self.tmp / out / "bc.fasta").read_bytes()

    def test_one_helper_serves_every_polish_and_gives_what_a_fresh_process_gives(self):
        runs = [dict(name="a", threads=3), dict(name="b", threads=3), dict(name="c", threads=3)]
        for i, run in enumerate(runs):
            res = self._polish(self._reads(name=run["name"]), out=f"h{i}", bacteria=True,
                               threads=run["threads"], max_depth=20.0)
            self.assertEqual(res.status, "ok")
        with_helper = self._calls("medaka")
        self.log.unlink()
        with mock.patch.dict(os.environ, {P._HELPER_ENV: "0"}):
            for i, run in enumerate(runs):
                self._polish(self._reads(name=run["name"]), out=f"f{i}", bacteria=True,
                             threads=run["threads"], max_depth=20.0)
        fresh = self._calls("medaka")
        self.assertEqual(len({c["pid"] for c in with_helper}), 1)
        self.assertEqual(len({c["pid"] for c in fresh}), 3)
        self.assertTrue(_alive(with_helper[0]["pid"]))
        for i in range(3):
            self.assertEqual(self._fasta(f"h{i}"), self._fasta(f"f{i}"))

        def same(calls, root):           # what each step saw, with the output dir named alike
            return [(c["argv"], c["omp"], c["leak"], c["tmp"],
                     os.path.relpath(os.path.realpath(c["cwd"]), os.path.realpath(self.tmp))
                     .replace(root, "x")) for c in calls]
        self.assertEqual(same(with_helper, "h"), same(fresh, "f"))
        # every step starts from polish's environment, not from what the last one left
        self.assertEqual({c["leak"] for c in with_helper}, {None})

    def test_each_polish_finds_its_own_temp_dir(self):
        # The portal points TMPDIR at each job's own scratch; a fresh process found it there,
        # and so does the helper, which is not restarted for it.
        pids = []
        for name in ("t1", "t2"):
            tmp = self.tmp / name
            tmp.mkdir()
            with mock.patch.dict(os.environ, {"TMPDIR": str(tmp), "TMP": str(tmp),
                                              "TEMP": str(tmp), "RQ_JOB_ID": name}):
                self.assertEqual(self._polish(self._reads(), out=name, bacteria=True).status,
                                 "ok")
            infer, seq = self._calls("medaka")[-2:]
            self.assertEqual((infer["tmp"], seq["tmp"]), (str(tmp), str(tmp)))
            pids.append(infer["pid"])
        self.assertEqual(pids[0], pids[1])

    def test_its_cpu_is_in_the_spans_it_works_in(self):
        from validation_engine import timing
        rec = timing.Recorder()
        with timing.use(rec), timing.span("polish"):
            self._polish(self._reads(), out="o1", bacteria=True)
        pid = self._calls("medaka")[-1]["pid"]
        self.assertIn(pid, timing._helpers)
        self.assertGreater(rec.spans[0]["cpu_helpers"], 0.0)
        P._stop_helper()
        self.assertNotIn(pid, timing._helpers)

    def test_a_changed_environment_starts_a_new_helper(self):
        self._polish(self._reads(), out="o1", bacteria=True)
        first = self._calls("medaka")[-1]["pid"]
        with mock.patch.dict(os.environ, {"OTHER_SETTING": "x"}):
            self._polish(self._reads(), out="o2", bacteria=True)
        second = self._calls("medaka")[-1]["pid"]
        self.assertNotEqual(first, second)
        self.assertTrue(_gone(first))

    def test_restarted_after_the_configured_number_of_polishes(self):
        with mock.patch.dict(os.environ, {P._HELPER_REQUESTS_ENV: "2"}):
            for i in range(5):
                self._polish(self._reads(), out=f"o{i}", bacteria=True)
        pids = [c["pid"] for c in self._calls("medaka") if c["argv"][0] == "inference"]
        self.assertEqual(pids[0], pids[1])
        self.assertEqual(pids[2], pids[3])
        self.assertEqual(len(set(pids)), 3)
        self.assertTrue(_gone(pids[0]))
        self.assertTrue(_gone(pids[2]))

    def test_the_switch_runs_one_process_per_polish(self):
        with mock.patch.dict(os.environ, {P._HELPER_ENV: "0"}):
            self._polish(self._reads(), out="o1", bacteria=True)
            self._polish(self._reads(), out="o2", bacteria=True)
        a, b = (c["pid"] for c in self._calls("medaka") if c["argv"][0] == "inference")
        self.assertNotEqual(a, b)
        self.assertTrue(_gone(a) and _gone(b))
        self.assertIsNone(P._HELPER)

    # -- failures: each surfaces as with a process per polish, and the next polish restarts --

    def _fail_both_ways(self, control, **kw):
        """The result of one failing polish with the helper and one without, and the pid of
        the helper that ran it."""
        self._polish(self._reads(), out="warm", bacteria=True)        # a helper already in use
        warm = self._calls("medaka")[-1]["pid"]
        self._control(**control)
        t0 = time.monotonic()
        with_helper = self._polish(self._reads(), out="h", bacteria=True, **kw)
        self.assertLess(time.monotonic() - t0, 20)        # it ends at once, as its own process
        self.assertEqual(self._calls("medaka")[-1]["pid"], warm)
        with mock.patch.dict(os.environ, {P._HELPER_ENV: "0"}):
            fresh = self._polish(self._reads(), out="f", bacteria=True, **kw)
        self._control()
        return with_helper, fresh, warm

    def _next_polish_restarts(self, old):
        res = self._polish(self._reads(), out="after", bacteria=True)
        self.assertEqual(res.status, "ok")
        self.assertNotEqual(self._calls("medaka")[-1]["pid"], old)

    def test_a_timeout_kills_it_fails_as_before_and_the_next_polish_restarts(self):
        h, f, pid = self._fail_both_ways({"infer_sleep": 60}, timeout=3)
        self.assertEqual((h.status, h.note), (f.status, f.note))
        self.assertEqual(h.status, "polish_failed")
        self.assertIn("exceeded the 3s timeout", h.note)
        self.assertTrue(_gone(pid))
        self._next_polish_restarts(pid)

    def test_a_crash_fails_as_before_and_the_next_polish_restarts(self):
        h, f, pid = self._fail_both_ways({"infer_exit": 7})
        self.assertEqual((h.status, h.note), (f.status, f.note))
        self.assertEqual(h.note, "Medaka exit 7: ERROR: fake inference died")
        self.assertTrue(_gone(pid))
        self._next_polish_restarts(pid)

    def test_a_failing_step_fails_as_before_and_ends_the_helper(self):
        h, f, pid = self._fail_both_ways({"infer_rc": 3})
        self.assertEqual((h.status, h.note), (f.status, f.note))
        self.assertEqual(h.note, "Medaka exit 3: ERROR: fake inference failed")
        steps = [c["argv"][0] for c in self._calls("medaka") if c["pid"] == pid]
        self.assertEqual(steps[-1], "inference")       # sequence never ran after it
        self.assertTrue(_gone(pid))
        self._next_polish_restarts(pid)

    def test_the_gpu_running_out_of_memory_fails_as_before_and_says_so(self):
        h, f, pid = self._fail_both_ways({"oom": True})
        self.assertEqual((h.status, h.note), (f.status, f.note))
        self.assertEqual(h.status, "polish_failed")
        self.assertIn("CUDA out of memory", h.note)
        self.assertTrue(_gone(pid))
        self._next_polish_restarts(pid)

    def test_a_helper_that_cannot_start_is_said(self):
        # its Python gone: the model check falls back to the wrapper and says why; with the
        # model already known, the steps fail the polish with the cause (was a barcode error)
        seen = []

        def stub(*a, **kw):
            seen.append(kw.get("medaka_cmd"))
            a[4].mkdir(parents=True, exist_ok=True)
            (a[4] / "consensus.fasta").write_text(f">bc\n{base.D}\n")
            return 0, "", kw["polisher"]
        missing = str(self.tmp / "no_python")
        with mock.patch.object(P, "_script_python", lambda script: missing), \
                mock.patch.object(P, "_polish_wrapper", stub):
            res = self._polish(self._reads(), out="resolve", bacteria=True)
        self.assertEqual((res.status, seen), ("ok", ["medaka_consensus"]))
        self.assertIn("Medaka's model check failed", res.note)
        self.assertIn("no_python", res.note)
        P._RESOLVED[(True, "", P._basecaller_signature(
            [P.FastqRecord(f"@r\t{base.RG}", "A", "+", "I")]))] = {
            "model": str(self.draft), "rle": False, "align_params": base.ALIGN_PARAMS,
            "needs_dwells": False}
        with mock.patch.object(P, "_script_python", lambda script: missing):
            res = self._polish(self._reads(), out="steps", bacteria=True)
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("Medaka could not run: RuntimeError:", res.note)
        self.assertIn("no_python' not found", res.note)

    def test_an_exception_in_a_step_fails_as_before(self):
        h, f, pid = self._fail_both_ways({"seq_raise": True})
        self.assertEqual((h.status, h.note), (f.status, f.note))
        self.assertIn("Medaka exit 1", h.note)
        self.assertIn("RuntimeError: fake sequence crashed", h.note)
        self.assertTrue(_gone(pid))
        self._next_polish_restarts(pid)

    # -- whose helper it is -------------------------------------------------------------

    def test_a_forked_process_starts_its_own_helper(self):
        self._polish(self._reads(), out="parent1", bacteria=True)
        parent = self._calls("medaka")[-1]["pid"]
        child = os.fork()
        if child == 0:                                    # pragma: no cover - the child
            code = 1
            try:
                ok = self._polish(self._reads(), out="child", bacteria=True).status == "ok"
                theirs = self._calls("medaka")[-1]["pid"]
                P._stop_helper()                          # its own, so this stops it
                code = 0 if ok and not _alive(theirs) else 1
            finally:
                os._exit(code)
        _, status = os.waitpid(child, 0)
        self.assertEqual(os.waitstatus_to_exitcode(status), 0)
        theirs = self._calls("medaka")[-1]["pid"]
        self.assertNotEqual(theirs, parent)
        self.assertTrue(_alive(parent))                   # the child never touched it
        self._polish(self._reads(), out="parent2", bacteria=True)
        self.assertEqual(self._calls("medaka")[-1]["pid"], parent)

    def _script(self, body: str) -> subprocess.CompletedProcess:
        env = dict(os.environ, PYTHONPATH=f"{REPO}{os.pathsep}{os.environ['PYTHONPATH']}")
        code = ("import os, sys\n"
                "from validation_engine.steps import polish as P\n"
                "P._script_python = lambda script: sys.executable\n"
                "from pathlib import Path\n" + body)
        return subprocess.run([sys.executable, "-c", code], cwd=REPO, env=env,
                              capture_output=True, text=True, timeout=120)

    def _polish_in(self, how: str) -> int:
        reads = self._reads()
        body = (f"res = P.polish_barcode('bc', Path({str(self.draft)!r}), Path({str(reads)!r}), "
                f"Path({str(self.tmp / 'sub')!r}), bacteria=True, max_overlap=0)\n"
                "assert res.status == 'ok', res\n" + how)
        done = self._script(body)
        self.assertEqual(done.returncode, 0, done.stderr)
        return self._calls("medaka")[-1]["pid"]

    def test_stopped_when_its_process_exits(self):
        self.assertTrue(_gone(self._polish_in("sys.exit(0)\n")))

    def test_goes_when_its_process_is_killed(self):
        self.assertTrue(_gone(self._polish_in("os._exit(0)\n")))

    def test_goes_when_its_process_is_killed_mid_polish(self):
        self._control(infer_sleep=60)
        body = (
            "import threading, time\n"
            f"threading.Thread(target=P.polish_barcode, args=('bc', Path({str(self.draft)!r}), "
            f"Path({str(self._reads())!r}), Path({str(self.tmp / 'sub')!r})), "
            "kwargs={'bacteria': True, 'max_overlap': 0}, daemon=True).start()\n"
            f"log = Path({str(self.log)!r})\n"
            "while not (log.exists() and '\"inference\"' in log.read_text()):\n"
            "    time.sleep(0.05)\n"
            "os._exit(0)\n")
        done = self._script(body)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertTrue(_gone(self._calls("medaka")[-1]["pid"]))

    def test_stopped_when_a_barcode_pool_shuts_down(self):
        for pool in ("ProcessPoolExecutor", "mp.Pool"):
            with self.subTest(pool=pool):
                body = (
                    "import multiprocessing as mp\n"
                    "from concurrent.futures import ProcessPoolExecutor\n"
                    "def work(_):\n"
                    f"    res = P.polish_barcode('bc', Path({str(self.draft)!r}), "
                    f"Path({str(self._reads())!r}), Path({str(self.tmp / 'pool')!r}), "
                    "bacteria=True, max_overlap=0)\n"
                    "    return res.status\n"
                    "if __name__ == '__main__':\n"
                    f"    if {pool == 'mp.Pool'}:\n"
                    "        with mp.Pool(1) as p:\n"
                    "            print(p.map(work, [0, 1]))\n"
                    "    else:\n"
                    "        with ProcessPoolExecutor(1) as p:\n"
                    "            print(list(p.map(work, [0, 1])))\n")
                done = self._script(body)
                self.assertEqual(done.returncode, 0, done.stderr)
                self.assertIn("['ok', 'ok']", done.stdout)
                pids = {c["pid"] for c in self._calls("medaka")[-4:]}
                self.assertEqual(len(pids), 1)          # both barcodes, one helper
                self.assertTrue(_gone(pids.pop()))


@unittest.skipUnless(base._HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class Portal(HelperOn, unittest.TestCase):
    """The portal's RQ worker forks a process per job; the helper belongs to the worker."""

    def setUp(self):
        super().setUp()
        self.host = P.start_medaka_host()
        self.addCleanup(self._stop_host)
        self.assertIsNotNone(self.host)

    def _stop_host(self):
        os.environ.pop(P._HELPER_SOCKET_ENV, None)
        if self.host.is_alive():
            self.host.terminate()
        self.host.join(10)

    def _job(self, out: str, **kw) -> int:
        """Polish in a forked process, as RQ runs a job; returns its pid once it has ended."""
        pid = os.fork()
        if pid == 0:                                      # pragma: no cover - the job
            code = 1
            try:
                os.setpgrp()
                res = self._polish(self._reads(), out=out, bacteria=True, **kw)
                (self.tmp / f"{out}.result").write_text(json.dumps([res.status, res.note]))
                code = 0
            finally:
                os._exit(code)
        return pid

    def _run_job(self, out: str, **kw):
        pid = self._job(out, **kw)
        _, status = os.waitpid(pid, 0)
        self.assertEqual(os.waitstatus_to_exitcode(status), 0)
        return json.loads((self.tmp / f"{out}.result").read_text()), pid

    def test_jobs_share_the_workers_helper(self):
        (a, _), job_a = self._run_job("j1")
        (b, _), job_b = self._run_job("j2")
        self.assertEqual((a, b), ("ok", "ok"))
        pids = {c["pid"] for c in self._calls("medaka")}
        self.assertEqual(len(pids), 1)
        helper = pids.pop()
        self.assertNotIn(helper, (job_a, job_b))
        self.assertEqual(_ppid(helper), self.host.pid)     # the worker's, not a job's
        self.assertTrue(_alive(helper))

    def test_a_timeout_in_a_job_fails_as_before_and_restarts_the_helper(self):
        self._run_job("warm")
        warm = self._calls("medaka")[-1]["pid"]
        self._control(infer_sleep=60)
        (status, note), _ = self._run_job("slow", timeout=3)
        self._control()
        self.assertEqual(status, "polish_failed")
        self.assertIn("exceeded the 3s timeout", note)
        self.assertTrue(_gone(warm))
        (status, _), _ = self._run_job("after")
        self.assertEqual(status, "ok")
        self.assertNotEqual(self._calls("medaka")[-1]["pid"], warm)

    def test_a_failure_in_a_job_surfaces_as_before(self):
        self._control(infer_exit=7)
        (status, note), _ = self._run_job("crash")
        self._control()
        self.assertEqual((status, note),
                         ("polish_failed", "Medaka exit 7: ERROR: fake inference died"))
        (status, _), _ = self._run_job("after")
        self.assertEqual(status, "ok")

    def test_a_job_killed_mid_polish_stops_the_helpers_work(self):
        self._control(infer_sleep=60)
        job = self._job("killed")
        end = time.monotonic() + 30
        while not [c for c in self._calls("medaka") if c["argv"][0] == "inference"]:
            self.assertLess(time.monotonic(), end, "inference never started")
            time.sleep(0.05)
        helper = self._calls("medaka")[-1]["pid"]
        os.killpg(job, signal.SIGKILL)                    # what a Clear or a force-kill does
        os.waitpid(job, 0)
        self.assertTrue(_gone(helper))
        self._control()
        (status, _), _ = self._run_job("after")
        self.assertEqual(status, "ok")

    def test_no_helper_to_ask_falls_back_to_a_process_per_polish(self):
        with mock.patch.dict(os.environ, {P._HELPER_SOCKET_ENV: str(self.tmp / "none.sock")}):
            with self.assertLogs(P.log, "WARNING") as logs:
                res = self._polish(self._reads(), bacteria=True)
        self.assertEqual(res.status, "ok")
        self.assertTrue(any("Medaka helper" in m for m in logs.output))
        self.assertTrue(_gone(self._calls("medaka")[-1]["pid"]))      # its own, now ended
        # and a failure there is the polish's, with its cause
        self._control(oom=True)
        with mock.patch.dict(os.environ, {P._HELPER_SOCKET_ENV: str(self.tmp / "none.sock")}):
            res = self._polish(self._reads(), out="oom", bacteria=True)
        self._control()
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("CUDA out of memory", res.note)

    def test_the_gpu_running_out_of_memory_in_a_job_is_said(self):
        self._control(oom=True)
        (status, note), _ = self._run_job("oom")
        self._control()
        self.assertEqual(status, "polish_failed")
        self.assertIn("CUDA out of memory", note)

    def test_a_helper_python_missing_on_the_host_fails_the_jobs_polish(self):
        # the host's RuntimeError comes back to the job: a failed polish with its cause, not an
        # exception that errored the whole barcode
        P._RESOLVED[(True, "", P._basecaller_signature(
            [P.FastqRecord(f"@r\t{base.RG}", "A", "+", "I")]))] = {
            "model": str(self.draft), "rle": False, "align_params": base.ALIGN_PARAMS,
            "needs_dwells": False}
        with mock.patch.object(P, "_script_python", lambda script: str(self.tmp / "no_python")):
            (status, note), _ = self._run_job("nopy")
        self.assertEqual(status, "polish_failed")
        self.assertIn("Medaka could not run: RuntimeError:", note)

    def test_the_switch_starts_no_host(self):
        with mock.patch.dict(os.environ, {P._HELPER_ENV: "0"}):
            os.environ.pop(P._HELPER_SOCKET_ENV, None)
            self.assertIsNone(P.start_medaka_host())
            self.assertNotIn(P._HELPER_SOCKET_ENV, os.environ)

    def test_the_host_goes_with_its_worker(self):
        code = ("import os, sys, time\n"
                "from validation_engine.steps import polish as P\n"
                "host = P.start_medaka_host()\n"
                "print(host.pid, flush=True)\n"
                "os._exit(0)\n")
        env = dict(os.environ, PYTHONPATH=f"{REPO}{os.pathsep}{os.environ['PYTHONPATH']}")
        done = subprocess.run([sys.executable, "-c", code], cwd=REPO, env=env,
                              capture_output=True, text=True, timeout=60)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertTrue(_gone(int(done.stdout.strip())))


if __name__ == "__main__":
    unittest.main()

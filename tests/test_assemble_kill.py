"""Regression: the per-assembly timeout must kill Flye's WHOLE subtree (flye-modules
children) without taking down the caller -- the RQ work-horse -- and Flye must stay in
the work-horse's process group so an external group-kill (force-kill / watchdog reap)
reaps it too.

Tool-free: exercises _kill_proc_tree against a real 2-deep process tree built from
`sleep` (no Flye). Linux-only (reads /proc); skipped elsewhere.

Run:  python -m unittest tests.test_assemble_kill -v
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

try:
    import resource
except ImportError:   # non-Unix: the RLIMIT_AS cap is a no-op there
    resource = None

import validation_engine.steps.assemble as assemble_step
from validation_engine.steps.assemble import (
    _flye_mem_preexec,
    _kill_proc_tree,
    _proc_children,
    assemble_barcode,
)


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
        return True
    except OSError:
        return False


@unittest.skipUnless(os.path.isdir("/proc"), "process-tree kill is Linux/proc-only")
class TestKillProcTree(unittest.TestCase):
    def setUp(self):
        # A parent that spawns a `sleep` grandchild, then sleeps: a 2-deep tree, the
        # analogue of Flye spawning flye-modules.
        self.parent = subprocess.Popen(
            [sys.executable, "-c",
             "import subprocess,time;c=subprocess.Popen(['sleep','30']);"
             "print(c.pid,flush=True);time.sleep(30)"],
            stdout=subprocess.PIPE, text=True)
        self.child = int(self.parent.stdout.readline().strip())
        time.sleep(0.3)

    def tearDown(self):
        for pid in (self.child, self.parent.pid):
            try:
                os.kill(pid, 9)
            except OSError:
                pass
        try:
            self.parent.wait(timeout=5)
        except Exception:
            pass
        if self.parent.stdout:
            self.parent.stdout.close()

    def test_kills_whole_subtree_but_not_caller(self):
        self.assertTrue(_alive(self.parent.pid))
        self.assertTrue(_alive(self.child))            # grandchild (flye-modules analogue)

        _kill_proc_tree(self.parent.pid)
        self.parent.wait(timeout=5)
        time.sleep(0.3)

        self.assertFalse(_alive(self.parent.pid))      # Flye killed
        self.assertFalse(_alive(self.child))           # its children killed too
        self.assertTrue(_alive(os.getpid()))           # the work-horse (us) is untouched

    def test_proc_children_maps_the_spawned_child(self):
        kids = _proc_children()
        self.assertIn(self.child, kids.get(self.parent.pid, []))

    def test_kill_missing_pid_is_noop(self):
        # An already-dead / never-existed pid must not raise.
        _kill_proc_tree(2_000_000_000)


@unittest.skipUnless(resource is not None, "the RLIMIT_AS memory cap is Unix/resource-only")
class TestFlyeMemPreexec(unittest.TestCase):
    """The Flye address-space cap: resolves the config GB first, the legacy env var as a
    fallback, and returns a hook that REALLY sets RLIMIT_AS (not a no-op)."""

    def setUp(self):
        self._saved = os.environ.pop("PLASVALIDATE_FLYE_MAX_GB", None)

    def tearDown(self):
        if self._saved is None:
            os.environ.pop("PLASVALIDATE_FLYE_MAX_GB", None)
        else:
            os.environ["PLASVALIDATE_FLYE_MAX_GB"] = self._saved

    def test_off_by_default_returns_none(self):
        # No config cap, no env var => no preexec hook (behaviour unchanged for CLI users).
        self.assertIsNone(_flye_mem_preexec(0.0))

    def test_positive_gb_returns_callable(self):
        self.assertTrue(callable(_flye_mem_preexec(4.0)))

    def test_env_var_fallback_when_config_off(self):
        os.environ["PLASVALIDATE_FLYE_MAX_GB"] = "2"
        self.assertTrue(callable(_flye_mem_preexec(0.0)))

    def test_invalid_env_var_is_ignored(self):
        os.environ["PLASVALIDATE_FLYE_MAX_GB"] = "not-a-number"
        self.assertIsNone(_flye_mem_preexec(0.0))

    def test_hook_really_caps_address_space_and_config_wins(self):
        # Prove the hook is NOT a no-op: applied in a child it actually lowers RLIMIT_AS,
        # and the config GB (2) wins over the env-var fallback (1). Fork so we never cap the
        # test process itself; the child just reads the soft limit back over a pipe.
        os.environ["PLASVALIDATE_FLYE_MAX_GB"] = "1"     # would be 1 GB if the env won
        hook = _flye_mem_preexec(2.0)                     # config asks for 2 GB
        self.assertTrue(callable(hook))
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:                                      # child
            os.close(r)
            try:
                hook()
                soft, _hard = resource.getrlimit(resource.RLIMIT_AS)
                os.write(w, str(soft).encode())
            finally:
                os._exit(0)
        os.close(w)
        raw = os.read(r, 64)
        os.close(r)
        os.waitpid(pid, 0)
        self.assertEqual(int(raw), int(2.0 * (1024 ** 3)))


class TestFlyeMemCapWiring(unittest.TestCase):
    """assemble_barcode must thread flye_max_gb into the Flye Popen as preexec_fn, so the
    flag is not an inert no-op (Flye is mocked; no tool on PATH needed)."""

    def setUp(self):
        self._saved = os.environ.pop("PLASVALIDATE_FLYE_MAX_GB", None)

    def tearDown(self):
        if self._saved is None:
            os.environ.pop("PLASVALIDATE_FLYE_MAX_GB", None)
        else:
            os.environ["PLASVALIDATE_FLYE_MAX_GB"] = self._saved

    def _capture_popen_kwargs(self, tmp: Path, **kw) -> dict:
        captured: dict = {}

        class _FakeProc:
            returncode = 0

            def communicate(self, timeout=None):
                return "", None

        def _fake_popen(cmd, **kwargs):
            captured["kwargs"] = kwargs
            return _FakeProc()

        orig = assemble_step.subprocess.Popen
        assemble_step.subprocess.Popen = _fake_popen
        try:
            assemble_barcode(
                "bc01", tmp / "reads.fastq", tmp / "out",
                deconcat_reads=False, **kw,
            )
        finally:
            assemble_step.subprocess.Popen = orig
        return captured["kwargs"]

    def test_cap_off_passes_no_preexec(self):
        with tempfile.TemporaryDirectory() as d:
            kwargs = self._capture_popen_kwargs(Path(d), flye_max_gb=0.0)
            self.assertIsNone(kwargs.get("preexec_fn"))

    @unittest.skipUnless(resource is not None, "the RLIMIT_AS memory cap is Unix/resource-only")
    def test_cap_on_passes_callable_preexec(self):
        with tempfile.TemporaryDirectory() as d:
            kwargs = self._capture_popen_kwargs(Path(d), flye_max_gb=4.0)
            self.assertTrue(callable(kwargs.get("preexec_fn")))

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
import time
import unittest

from validation_engine.steps.assemble import _kill_proc_tree, _proc_children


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

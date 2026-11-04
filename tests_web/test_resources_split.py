"""The core and memory split between the web tier and the pipeline.

The production server has 8 cores. Four web workers left 4 for the pipeline, while the site's
own traffic needs far less than four processes; two leave 6 cores for barcodes. The default
stays overridable by --web-workers and PLASVALIDATE_WEB_WORKERS.

Since 1.3.1 the planner also counts memory (resources.py): a barcode needs about 2.3 GB at its
peak (2.6 GB with scratch in RAM) after 2 GB for the system and web tier, so a host with less
than that per core gets fewer pipeline workers, and one web worker under 12 GB. Every test
passes the memory it plans for, so a 7 GB CI runner plans as the host under test would."""

from __future__ import annotations

import io
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest import mock

from plasvalidate import cli, resources

_ENV = ("PLASVALIDATE_CORES", "PLASVALIDATE_WEB_WORKERS", "PLASVALIDATE_PIPELINE_WORKERS",
        "PLASVALIDATE_PIPELINE_THREADS", "PLASVALIDATE_MEMORY_GB",
        "PLASVALIDATE_WORKER_MEMORY_GB", "PLASVALIDATE_RESERVED_MEMORY_GB")
GIB = 1024 ** 3
BIG = 256 * GIB                      # memory never the limit


class _CleanEnv(unittest.TestCase):
    def setUp(self):
        env = mock.patch.dict(os.environ)
        env.start()
        self.addCleanup(env.stop)
        for name in _ENV:
            os.environ.pop(name, None)


class DefaultSplitTest(_CleanEnv):
    def test_two_web_workers_by_default(self):
        res = resources.plan(cores=8, memory_bytes=BIG)
        self.assertEqual((res.web_workers, res.pipeline_workers, res.pipeline_threads), (2, 6, 1))
        self.assertEqual(res.warnings, ())

    def test_the_default_can_still_be_changed(self):
        self.assertEqual(resources.plan(cores=8, web_workers=4, memory_bytes=BIG).web_workers, 4)
        os.environ["PLASVALIDATE_WEB_WORKERS"] = "3"
        res = resources.plan(cores=8, memory_bytes=BIG)
        self.assertEqual((res.web_workers, res.pipeline_workers), (3, 5))

    def test_a_small_host_keeps_a_core_for_the_pipeline(self):
        res = resources.plan(cores=2, memory_bytes=BIG)
        self.assertEqual((res.web_workers, res.pipeline_workers), (1, 1))

    def test_the_command_line_help_states_the_default(self):
        serve = cli.build_parser()._subparsers._group_actions[0].choices["serve"]
        flag, = [a for a in serve._actions if "--web-workers" in a.option_strings]
        self.assertIn("default: 2", flag.help)
        self.assertIn("1 under 12 GB", flag.help)


class MemoryPlanTest(_CleanEnv):
    def test_8_gb_and_4_cores_gives_one_web_and_two_pipeline_workers(self):
        res = resources.plan(cores=4, memory_bytes=int(7.6 * GIB))
        self.assertEqual((res.web_workers, res.pipeline_workers), (1, 2))
        self.assertEqual(res.memory_workers, 2)
        self.assertEqual(res.warnings, ())

    def test_the_16_gb_server_runs_5_not_6(self):
        res = resources.plan(cores=8, memory_bytes=int(15.6 * GIB))
        self.assertEqual((res.web_workers, res.pipeline_workers), (2, 5))
        self.assertIn("memory 15.6 GB (given) allows 5", res.summary())

    def test_64_gb_and_16_cores_is_bound_by_cores(self):
        res = resources.plan(cores=16, memory_bytes=64 * GIB)
        self.assertEqual((res.web_workers, res.pipeline_workers), (2, 14))

    def test_an_explicit_count_wins_with_a_warning(self):
        res = resources.plan(cores=8, pipeline_workers=6, memory_bytes=int(15.6 * GIB))
        self.assertEqual(res.pipeline_workers, 6)
        self.assertTrue(any("more than memory holds (5" in w for w in res.warnings), res.warnings)
        os.environ["PLASVALIDATE_PIPELINE_WORKERS"] = "6"
        res = resources.plan(cores=8, memory_bytes=int(15.6 * GIB))
        self.assertEqual(res.pipeline_workers, 6)
        self.assertTrue(res.warnings)

    def test_scratch_in_ram_costs_each_worker_more(self):
        mem = int(13.6 * GIB)            # (13.6 - 2) / 2.3 = 5.04; / 2.6 = 4.46
        with mock.patch.object(resources, "scratch_in_ram", lambda p: False):
            self.assertEqual(resources.plan(cores=16, memory_bytes=mem).pipeline_workers, 5)
        with mock.patch.object(resources, "scratch_in_ram", lambda p: True):
            self.assertEqual(resources.plan(cores=16, memory_bytes=mem,
                                            scratch_dir="/dev/shm/x").pipeline_workers, 4)

    def test_less_than_one_worker_runs_one_and_says_so(self):
        res = resources.plan(cores=4, memory_bytes=3 * GIB)
        self.assertEqual(res.pipeline_workers, 1)
        self.assertTrue(any("less than one pipeline worker needs" in w for w in res.warnings))

    def test_no_memory_information_falls_back_to_cores(self):
        with mock.patch.object(resources, "detect_memory", lambda: (None, "")):
            res = resources.plan(cores=8)
        self.assertEqual((res.web_workers, res.pipeline_workers), (2, 6))
        self.assertIsNone(res.memory_workers)
        self.assertNotIn("memory", res.summary())

    def test_the_env_overrides(self):
        os.environ["PLASVALIDATE_MEMORY_GB"] = "7.6"
        res = resources.plan(cores=4)
        self.assertEqual((res.memory_source, res.pipeline_workers), ("PLASVALIDATE_MEMORY_GB", 2))
        os.environ["PLASVALIDATE_WORKER_MEMORY_GB"] = "1.0"
        os.environ["PLASVALIDATE_RESERVED_MEMORY_GB"] = "1.0"
        self.assertEqual(resources.plan(cores=8, memory_bytes=int(7.6 * GIB)).memory_workers, 6)

    def test_as_dict_carries_the_memory(self):
        d = resources.plan(cores=8, memory_bytes=int(15.6 * GIB)).as_dict()
        self.assertEqual(d["memory_workers"], 5)
        self.assertEqual(d["memory_source"], "given")


class DetectMemoryTest(unittest.TestCase):
    def _tree(self, *, meminfo_kb: int, cgroup: str, files: dict) -> tuple[Path, Path]:
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(__import__("shutil").rmtree, tmp, True)
        proc, cg = tmp / "proc", tmp / "cg"
        (proc / "self").mkdir(parents=True)
        (proc / "meminfo").write_text(f"MemTotal:       {meminfo_kb} kB\nMemFree: 1 kB\n")
        (proc / "self" / "cgroup").write_text(cgroup)
        for rel, text in files.items():
            (cg / rel).parent.mkdir(parents=True, exist_ok=True)
            (cg / rel).write_text(text)
        return proc, cg

    def test_memtotal_without_a_limit(self):
        proc, cg = self._tree(meminfo_kb=16_000_000, cgroup="0::/system.slice/pv.service\n",
                              files={"system.slice/pv.service/memory.max": "max\n"})
        self.assertEqual(resources.detect_memory(proc, cg), (16_000_000 * 1024, "MemTotal"))

    def test_the_service_limit_wins_when_lower(self):
        limit = int(14.5 * GIB)
        proc, cg = self._tree(meminfo_kb=16_000_000, cgroup="0::/system.slice/pv.service\n",
                              files={"system.slice/pv.service/memory.max": f"{limit}\n",
                                     "system.slice/memory.max": "max\n"})
        self.assertEqual(resources.detect_memory(proc, cg), (limit, "cgroup memory.max"))

    def test_a_parent_limit_counts_too(self):
        proc, cg = self._tree(meminfo_kb=64_000_000, cgroup="0::/a/b/c\n",
                              files={"a/b/c/memory.max": "max", "a/memory.max": str(8 * GIB)})
        self.assertEqual(resources.detect_memory(proc, cg)[0], 8 * GIB)

    def test_cgroup_v1(self):
        proc, cg = self._tree(meminfo_kb=64_000_000, cgroup="5:cpu:/x\n4:memory:/docker/abc\n",
                              files={"memory/docker/abc/memory.limit_in_bytes": str(6 * GIB)})
        self.assertEqual(resources.detect_memory(proc, cg),
                         (6 * GIB, "cgroup memory.limit_in_bytes"))

    def test_memory_high_is_not_a_limit(self):
        proc, cg = self._tree(meminfo_kb=16_000_000, cgroup="0::/pv\n",
                              files={"pv/memory.max": "max", "pv/memory.high": str(4 * GIB)})
        self.assertEqual(resources.detect_memory(proc, cg)[1], "MemTotal")

    def test_nothing_readable(self):
        self.assertEqual(resources.detect_memory("/nonexistent-proc", "/nonexistent-cg"),
                         (None, ""))

    def test_scratch_in_ram_reads_the_longest_mount(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(__import__("shutil").rmtree, tmp, True)
        mounts = tmp / "mounts"
        mounts.write_text("/dev/sda1 / ext4 rw 0 0\ntmpfs /dev/shm tmpfs rw 0 0\n"
                          "/dev/sdb1 /dev/shm/disk ext4 rw 0 0\n")
        self.assertTrue(resources.scratch_in_ram("/dev/shm/plasvalidate", mounts))
        self.assertFalse(resources.scratch_in_ram("/dev/shm/disk/x", mounts))
        self.assertFalse(resources.scratch_in_ram("/var/lib/pv/scratch", mounts))
        self.assertFalse(resources.scratch_in_ram(None, mounts))


class PlanCommandTest(_CleanEnv):
    def test_plan_prints_the_split_and_why(self):
        os.environ["PLASVALIDATE_MEMORY_GB"] = "7.6"
        out = io.StringIO()
        with redirect_stdout(out):
            rc = cli.main(["plan", "--cores", "4"])
        self.assertEqual(rc, 0)
        text = out.getvalue()
        self.assertIn("4 core(s) -> 1 web worker(s) + 2 pipeline worker(s)", text)
        self.assertIn("memory is under 12 GB", text)
        self.assertIn("memory holds 2, fewer than the 3 the cores allow", text)


if __name__ == "__main__":
    unittest.main()

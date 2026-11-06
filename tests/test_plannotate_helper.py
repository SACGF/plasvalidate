"""One pLannotate process per pipeline process answers the origin search and the annotation.

Each sample started pLannotate twice (reorient's origin search, then ``plannotate batch``),
importing it each time, about 1 CPU-s apiece. A pipeline process keeps one helper instead
(validation_engine.plannotate_helper), which runs PATH's ``plannotate`` script inside it with
the call's arguments, environment and working directory, and ``rotate_to_origin`` as the
origin process did. These drive it with a stand-in pLannotate package and console script:
the same files as a process per call, one process for both kinds of call, a failure or a
timeout restarting it, a wrapper script on PATH run as a process. With
PLASVALIDATE_REAL_PLANNOTATE_TESTS=1 the installed pLannotate is run both ways on a plasmid
and its GenBank and CSV compared byte for byte.

Run:  python -m unittest tests.test_plannotate_helper -v
"""

from __future__ import annotations

import os
import shutil
import sys
import unittest
from pathlib import Path
from unittest import mock

from tests._support import temp_dir
from validation_engine import plannotate_helper
from validation_engine.steps import annotate, reorient

_MAIN = '''
import os, sys, time
def main():
    args = sys.argv[1:]
    if "--hang" in args:
        time.sleep(120)
    if "--fail" in args:
        print("Error: a stand-in failure")
        return 3
    if "--busy" in args:                    # CPU worth measuring, well above process exit's
        end = time.process_time() + 0.3
        while time.process_time() < end:
            pass
    out = args[args.index("--output") + 1]
    name = args[args.index("--file_name") + 1]
    seq = open(args[args.index("--input") + 1]).read().split("\\n", 1)[1].replace("\\n", "")
    os.makedirs(out, exist_ok=True)
    for ext in ("gbk", "csv", "html"):
        with open(os.path.join(out, f"{name}_pLann.{ext}"), "w") as fh:
            fh.write(f"LOCUS {name} {len(seq)}\\nFEATURES\\n     rep_origin 1..10\\n"
                     f"ORIGIN\\n{sorted(args)} {os.environ.get('PV_TEST_MARK')} "
                     f"{os.getcwd()} {os.environ.get('TMPDIR')}\\n")
    with open(os.path.join(out, f"{name}.pid"), "w") as fh:
        fh.write(str(os.getpid()))
    print("Generated GenBank file")
    return 0
'''

_INIT = '''
import os
class _R:
    def __init__(self, seq):
        self.rotated_seq = seq[5:] + seq[:5]
        self.ori_name = "pid" + str(os.getpid())
        self.fallback_used = False
def rotate_to_origin(seq, cores=1):
    if seq.startswith("N"):
        raise ValueError("a stand-in error")
    return _R(seq)
'''

_SCRIPT = """#!{python}
# -*- coding: utf-8 -*-
import re
import sys
from plannotate.main import main
if __name__ == '__main__':
    sys.argv[0] = re.sub(r'(-script\\.pyw|\\.exe)?$', '', sys.argv[0])
    sys.exit(main())
"""


class _Fake(unittest.TestCase):
    def setUp(self):
        self.tmp = temp_dir(self)
        pkg = self.tmp / "pkg" / "plannotate"
        pkg.mkdir(parents=True)
        (pkg / "__init__.py").write_text(_INIT)
        (pkg / "main.py").write_text(_MAIN)
        bindir = self.tmp / "bin"
        bindir.mkdir()
        script = bindir / "plannotate"
        script.write_text(_SCRIPT.format(python=sys.executable))
        script.chmod(0o755)
        env = {"PATH": f"{bindir}{os.pathsep}{os.environ.get('PATH', '')}",
               "PYTHONPATH": str(self.tmp / "pkg"), "PV_TEST_MARK": "m1",
               "PLASVALIDATE_PLANNOTATE_HELPER": "1"}
        patch = mock.patch.dict(os.environ, env)
        patch.start()
        self.addCleanup(patch.stop)
        self.addCleanup(plannotate_helper.stop_all)
        self.fasta = self.tmp / "bc.fasta"
        self.fasta.write_text(">bc\n" + "ACGT" * 50 + "\n")

    def _annotate(self, name: str, options=annotate.PLANNOTATE_OPTIONS):
        out = self.tmp / "out" / name
        status = annotate._run_plannotate("barcode01", self.fasta, out, options, 1)
        pid = (out / "barcode01.pid").read_text() if (out / "barcode01.pid").exists() else None
        return status, out, pid


class TestHelper(_Fake):
    def test_the_same_files_as_a_process_per_call(self):
        status, helper_out, pid1 = self._annotate("helper")
        self.assertEqual(status, "ok")
        with mock.patch.dict(os.environ, {"PLASVALIDATE_PLANNOTATE_HELPER": "0"}):
            status, own_out, pid0 = self._annotate("own")
        self.assertEqual(status, "ok")
        for ext in ("gbk", "csv", "html"):
            a = (helper_out / f"barcode01_pLann.{ext}").read_text()
            b = (own_out / f"barcode01_pLann.{ext}").read_text()
            self.assertEqual(a.replace("helper", "X"), b.replace("own", "X"))
        self.assertNotEqual(pid0, pid1)

    def test_one_process_for_every_call(self):
        _, _, a = self._annotate("a")
        _, _, b = self._annotate("b")
        res = reorient._plannotate_origins(["ACGT" * 30, "NACGT" * 30])
        self.assertEqual(a, b)
        self.assertEqual(res[0], {"seq": ("ACGT" * 30)[5:] + "ACGTA", "ori": f"pid{a}",
                                  "found": True})
        self.assertEqual(res[1], {"error": "ValueError: a stand-in error"})

    def test_each_call_has_its_own_environment_and_folder(self):
        _, out, _ = self._annotate("a")
        self.assertIn(" m1 ", (out / "barcode01_pLann.gbk").read_text())
        with mock.patch.dict(os.environ, {"TMPDIR": str(self.tmp)}):
            _, out, _ = self._annotate("b")
            self.assertIn(f" {self.tmp}\n", (out / "barcode01_pLann.gbk").read_text())
        cwd = os.getcwd()
        os.chdir(self.tmp)
        try:
            _, out, _ = self._annotate("c")
        finally:
            os.chdir(cwd)
        self.assertIn(f" {self.tmp} ", (out / "barcode01_pLann.gbk").read_text())

    def test_a_changed_environment_starts_a_fresh_helper(self):
        _, _, a = self._annotate("a")
        with mock.patch.dict(os.environ, {"PV_TEST_MARK": "m2"}):
            _, out, b = self._annotate("b")
        self.assertNotEqual(a, b)
        self.assertIn(" m2 ", (out / "barcode01_pLann.gbk").read_text())

    def test_a_failed_call_fails_and_the_next_has_a_fresh_helper(self):
        _, _, a = self._annotate("a")
        with self.assertLogs("validation_engine.steps.annotate", "WARNING") as logs:
            status, _, _ = self._annotate("b", options=("--fail",))
        self.assertEqual(status, "failed")
        self.assertIn("exit 3", logs.output[0])
        self.assertIn("a stand-in failure", logs.output[0])
        _, _, c = self._annotate("c")
        self.assertNotEqual(a, c)

    def test_out_of_time_kills_it_and_tries_once_more(self):
        _, _, a = self._annotate("a")
        with mock.patch.dict(os.environ, {"PLASVALIDATE_ANNOTATE_TIMEOUT": "1",
                                          "PLASVALIDATE_ANNOTATE_RETRY_TIMEOUT": "1"}), \
                self.assertLogs("validation_engine.steps.annotate", "WARNING") as logs:
            status, _, _ = self._annotate("b", options=("--hang",))
        self.assertEqual(status, "failed")
        self.assertEqual(len(logs.output), 2)
        self.assertIn("exceeded the 1s timeout (attempt 1 of 2)", logs.output[0])
        _, _, c = self._annotate("c")
        self.assertNotEqual(a, c)

    def test_restarted_after_its_quota_of_calls(self):
        with mock.patch.object(plannotate_helper, "_REQUESTS", 2):
            pids = [self._annotate(str(i))[2] for i in range(4)]
        self.assertEqual(pids[0], pids[1])
        self.assertEqual(pids[2], pids[3])
        self.assertNotEqual(pids[1], pids[2])

    def test_a_wrapper_on_path_runs_as_a_process(self):
        script = self.tmp / "bin" / "plannotate"
        script.write_text(script.read_text().replace("sys.exit(main())", "raise SystemExit(main())"))
        self.assertIsNone(plannotate_helper.console_script())
        _, _, a = self._annotate("a")
        _, _, b = self._annotate("b")
        self.assertNotEqual(a, b)                  # a process each

    def test_its_cpu_is_in_the_spans_it_works_in(self):
        from validation_engine import timing
        rec = timing.Recorder()
        with timing.use(rec), timing.span("annotate"):
            # starts it (its imports count here) and gives it 0.3 CPU-s of work: the few ms a
            # process spends exiting after its total is banked land in cpu_children, and with
            # a near-idle stand-in they outweighed its whole life (CI, 0.013 against 0.01)
            _, _, pid = self._annotate("a", options=annotate.PLANNOTATE_OPTIONS + ("--busy",))
        self.assertIn(int(pid), timing._helpers)
        self.assertGreater(rec.spans[0]["cpu_helpers"], 0.0)
        with timing.use(rec), timing.span("stop"):
            plannotate_helper.stop_all()             # banked, and reaped: counted once
        self.assertNotIn(int(pid), timing._helpers)
        self.assertLess(rec.spans[1]["cpu_children"], rec.spans[0]["cpu_helpers"])

    def test_switched_off(self):
        with mock.patch.dict(os.environ, {"PLASVALIDATE_PLANNOTATE_HELPER": "0"}):
            _, _, a = self._annotate("a")
            _, _, b = self._annotate("b")
        self.assertNotEqual(a, b)


@unittest.skipUnless(os.environ.get("PLASVALIDATE_REAL_PLANNOTATE_TESTS") == "1"
                     and shutil.which("plannotate"), "PLASVALIDATE_REAL_PLANNOTATE_TESTS=1")
class TestRealPlannotate(unittest.TestCase):
    """The installed pLannotate, both ways, on a design from the bundled example (slow)."""

    def test_same_genbank_and_csv_and_origin(self):
        from validation_engine.steps.reorient import _longest_seq

        tmp = temp_dir(self)
        fasta = (Path(__file__).resolve().parents[1] / "plasvalidate" / "example_data" / "demo"
                 / "barcode01.design.fasta")
        seq = _longest_seq(fasta).upper()
        (tmp / "bc.fasta").write_text(f">bc\n{seq}\n")
        outs, origins = {}, {}
        for on in ("1", "0"):
            with mock.patch.dict(os.environ, {"PLASVALIDATE_PLANNOTATE_HELPER": on}):
                origins[on] = reorient._plannotate_origins([seq])
                out = tmp / f"out{on}"
                self.assertEqual(annotate._run_plannotate(
                    "bc", tmp / "bc.fasta", out, annotate.PLANNOTATE_OPTIONS, 1), "ok")
                outs[on] = {p.name: p.read_bytes() for p in out.iterdir()
                            if p.suffix in (".gbk", ".csv")}
        plannotate_helper.stop_all()
        self.assertEqual(origins["1"], origins["0"])
        self.assertEqual(outs["1"], outs["0"])
        self.assertEqual(len(outs["1"]), 2)


if __name__ == "__main__":
    unittest.main()

"""The benchmark scripts in scripts/benchmark/ (the source of the published numbers).

run_benchmark.py must hand `auto` exactly the settings the numbers were produced with, and
score_design.py must count a sample correct only when the assembly is the design.

Run:  python -m unittest tests.test_wse_benchmark_scripts -v
"""

from __future__ import annotations

import importlib.util
import random
import types
import unittest
from pathlib import Path

from tests._support import requires_mappy, temp_dir

ROOT = Path(__file__).resolve().parents[1]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / "benchmark" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestDriverCommands(unittest.TestCase):
    def setUp(self):
        self.rb = _load("run_benchmark")
        self.args = types.SimpleNamespace(workers=12, threads=1, flye_max_gb=16.0,
                                          assembler=None, fallback_assembler=None, extra=[])

    BASE = ["py", "-m", "validation_engine", "-p", "12", "auto", "reads", "-o", "out",
            "--threads", "1", "--no-progress", "--flye-max-gb", "16.0"]

    def _cmd(self, preset):
        return self.rb.auto_command("py", Path("reads"), Path("out"), preset, self.args)

    def test_default_is_the_engine_defaults(self):
        self.assertEqual(self._cmd("default"), self.BASE)

    def test_thorough_legacy_is_the_published_1_0_setting(self):
        # The engine's defaults as published up to 1.0, when the coverage floor was 0.8.
        self.assertEqual(self._cmd("thorough_legacy"),
                         self.BASE + ["--min-coverage-frac", "0.8"])

    def test_fast_legacy_is_the_old_three_subsample_fast(self):
        self.assertEqual(self._cmd("fast_legacy"),
                         self.BASE + ["--subsamples", "3", "--max-subsamples", "3",
                                      "--min-coverage-frac", "0.8"])

    def test_the_current_presets_are_the_engines(self):
        # Default and, from 1.3.1, the engine's own Fast (--preset fast); the legacy ones
        # reproduce earlier published settings
        self.assertEqual(sorted(self.rb.PRESETS),
                         ["default", "fast", "fast_legacy", "thorough_legacy"])
        self.assertEqual(self.rb.PRESETS["fast"], ["--preset", "fast"])

    def test_assembler_and_extra_arguments_pass_through(self):
        self.args.assembler, self.args.fallback_assembler = "miniasm", "flye"
        self.args.extra = ["--max-subsamples", "8"]
        cmd = self.rb.auto_command("py", Path("reads"), Path("out"), "default", self.args)
        self.assertEqual(cmd[-6:], ["--assembler", "miniasm", "--fallback-assembler", "flye",
                                    "--max-subsamples", "8"])

    def test_dataset_layout(self):
        p = self.rb.paths(Path("/d"), "sup", "FBC1")
        self.assertEqual(p["reads"], Path("/d/basecalls/sup/FBC1"))
        self.assertEqual(p["epi2me"], Path("/d/analysis/outputs/outputs/sup/FBC1"))
        self.assertEqual(p["sheet"], Path("/d/analysis/inputs/sample_sheet.csv"))
        self.assertEqual(p["refs"], Path("/d/analysis/inputs/references/full_reference"))


class TestRunsThisCheckout(unittest.TestCase):
    """`python -m` puts the working folder first on sys.path, so a benchmark started from
    inside another checkout ran that checkout's engine (#58)."""

    def setUp(self):
        self.rb = _load("run_benchmark")

    def _other_checkout(self, d: Path) -> Path:
        (d / "validation_engine").mkdir()
        (d / "validation_engine" / "__init__.py").write_text("")
        return d

    def test_the_engine_is_this_checkouts_from_inside_another(self):
        import os
        import sys
        other = self._other_checkout(temp_dir(self))
        here = os.getcwd()
        os.chdir(other)
        try:
            env = dict(os.environ, PYTHONPATH="")
            self.assertEqual(self.rb.engine_loaded(sys.executable, env),
                             ROOT / "validation_engine")
        finally:
            os.chdir(here)

    def test_the_runs_start_in_the_repo_root_and_the_log_names_the_engine(self):
        import contextlib
        import io
        import os
        other = self._other_checkout(temp_dir(self))
        here = os.getcwd()
        os.chdir(other)
        out = io.StringIO()
        try:
            with contextlib.redirect_stdout(out):
                rc = self.rb.main(["--data", "data", "--out", "out", "--flow-cell", "FBC1",
                                   "--dry-run"])
        finally:
            os.chdir(here)
        self.assertEqual(rc, 0)
        text = out.getvalue()
        self.assertIn(f"(engine {ROOT / 'validation_engine'},", text)
        # the relative folders were made absolute, as the engine runs elsewhere
        self.assertIn(f" {other.resolve() / 'data' / 'basecalls' / 'sup' / 'FBC1'} ", text)
        self.assertIn(f"-o {other.resolve() / 'out' / 'out_FBC1_default'} ", text)

    def test_another_engine_stops_it(self):
        import contextlib
        import io
        self.rb.engine_loaded = lambda py, env: Path("/elsewhere/validation_engine")
        err = io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            rc = self.rb.main(["--data", "/d", "--out", "/o", "--dry-run"])
        self.assertEqual(rc, 2)
        self.assertIn("not this checkout", err.getvalue())


@requires_mappy
class TestScorer(unittest.TestCase):
    def test_counts_only_exact_designs(self):
        sd = _load("score_design")
        rnd = random.Random(1)
        designs = {f"sample_0{i}": "".join(rnd.choice("ACGT") for _ in range(3000))
                   for i in (1, 2, 3)}
        d = designs["sample_01"]
        ours = {"barcode01": d[1000:] + d[:1000],              # exact, rotated
                "barcode02": designs["sample_02"][:-1],        # 1 bp short
                "barcode03": None}                             # nothing assembled
        root = temp_dir(self)
        run, epi, refs = root / "run", root / "epi", root / "refs"
        for p in (run / "09_polish", epi, refs):
            p.mkdir(parents=True)
        for alias, seq in designs.items():
            (refs / f"{alias}.full_reference.fasta").write_text(f">{alias}\n{seq}\n")
            (epi / f"{alias}.final.fasta").write_text(f">{alias}\n{seq}\n")
        for bc, seq in ours.items():
            if seq:
                (run / "09_polish" / f"{bc}.fasta").write_text(f">{bc}\n{seq}\n")
        sheet = root / "sheet.csv"
        sheet.write_text("alias,barcode,approx_size\n" +
                         "".join(f"sample_0{i},barcode0{i},3000\n" for i in (1, 2, 3)))
        text = sd.score(run, epi, sheet, refs)
        self.assertIn("PlasValidate assembled: 2/3   EPI2ME assembled: 3/3", text)
        self.assertIn("PlasValidate CORRECT vs design: 1/3", text)
        self.assertIn("EPI2ME CORRECT vs design:       3/3", text)
        rows = {ln.split("\t")[0]: ln.split("\t") for ln in text.splitlines()
                if ln.startswith("barcode0")}
        self.assertEqual(rows["barcode01"][4], "CORRECT")
        self.assertEqual(rows["barcode02"][4], "diff")
        self.assertEqual(rows["barcode03"][2:5], ["no", "yes", "diff"])


if __name__ == "__main__":
    unittest.main()

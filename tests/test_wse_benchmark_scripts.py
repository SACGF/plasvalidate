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

    def test_fast_and_thorough_legacy_are_the_published_command(self):
        # The engine's defaults, published as thorough up to 1.0 and now the fast preset.
        for preset in ("fast", "thorough_legacy"):
            with self.subTest(preset=preset):
                cmd = self.rb.auto_command("py", Path("reads"), Path("out"), preset, self.args)
                self.assertEqual(cmd, ["py", "-m", "validation_engine", "-p", "12", "auto",
                                       "reads", "-o", "out", "--threads", "1", "--no-progress",
                                       "--flye-max-gb", "16.0"])

    def test_fast_legacy_adds_three_subsamples(self):
        cmd = self.rb.auto_command("py", Path("reads"), Path("out"), "fast_legacy", self.args)
        self.assertEqual(cmd[-4:], ["--subsamples", "3", "--max-subsamples", "3"])

    def test_thorough_is_fast_with_the_coverage_floor_at_24x(self):
        # The A/B's choice: the engine's defaults, but assembling down to 0.4 of the 60x
        # target (24x of plasmid-length reads) where fast stops at 0.8 (48x).
        fast = self.rb.auto_command("py", Path("reads"), Path("out"), "fast", self.args)
        cmd = self.rb.auto_command("py", Path("reads"), Path("out"), "thorough", self.args)
        self.assertEqual(cmd, fast + ["--min-coverage-frac", "0.4"])

    def test_assembler_and_extra_arguments_pass_through(self):
        self.args.assembler, self.args.fallback_assembler = "miniasm", "flye"
        self.args.extra = ["--max-subsamples", "8"]
        cmd = self.rb.auto_command("py", Path("reads"), Path("out"), "fast", self.args)
        self.assertEqual(cmd[-6:], ["--assembler", "miniasm", "--fallback-assembler", "flye",
                                    "--max-subsamples", "8"])

    def test_dataset_layout(self):
        p = self.rb.paths(Path("/d"), "sup", "FBC1")
        self.assertEqual(p["reads"], Path("/d/basecalls/sup/FBC1"))
        self.assertEqual(p["epi2me"], Path("/d/analysis/outputs/outputs/sup/FBC1"))
        self.assertEqual(p["sheet"], Path("/d/analysis/inputs/sample_sheet.csv"))
        self.assertEqual(p["refs"], Path("/d/analysis/inputs/references/full_reference"))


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

"""scripts/benchmark/score_tiers.py: scoring the depth tiers and the offline LOW DEPTH rule (K1).

The rule's predictions on made-up samples (it turns amber only a depth-only FAIL whose
sequence matches the supplied design exactly, on the default floor, from the fraction up),
the check each wrong sequence is caught by, and the tables from a small made-up run tree.

Run:  python -m unittest tests.test_score_tiers -v
"""

from __future__ import annotations

import contextlib
import csv
import importlib.util
import io
import json
import sys
import unittest
from pathlib import Path

from tests._support import requires, temp_dir

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "benchmark" / "score_tiers.py"


def _load():
    spec = importlib.util.spec_from_file_location("score_tiers", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["score_tiers"] = mod
    spec.loader.exec_module(mod)
    return mod


stt = _load()
DEPTH_FAIL = ("read-anchored consensus depth 40x is below the 60x target coverage; too few "
              "reads aligned to support the consensus")
LOW = "low depth 40x (min 60x)"


def row(reasons, verdict="FAIL", depth=40.0, floor=60.0, ref_variants="0",
        ref_identity="100.000"):
    return {"verdict": verdict, "reasons": "; ".join(reasons), "consensus_depth": depth,
            "floor": floor, "ref_variants": ref_variants, "ref_identity": ref_identity}


class RuleTest(unittest.TestCase):

    def test_warn_when_it_matches_the_design(self):
        self.assertEqual(stt.predict(row([DEPTH_FAIL, LOW]), "R1", 0.4), "WARN")
        div = ("low read diversity: only 70x distinct coverage across all subsamples vs 40x "
               "per subsample; reads were heavily reused (subsamples not independent)")
        self.assertEqual(stt.predict(row([DEPTH_FAIL, LOW, div]), "R1", 0.4), "WARN")
        self.assertEqual(stt.caught_by([DEPTH_FAIL, LOW, div]), {"depth only"})
        # the reasons column is never split: the depth reason holds "; " itself
        self.assertEqual(stt.predict(row([DEPTH_FAIL, LOW, "low read diversity: only 70x"]),
                                     "R1", 0.4), "FAIL")

    def test_fail_without_a_design_or_with_a_difference(self):
        self.assertEqual(stt.predict(row([DEPTH_FAIL], ref_variants="", ref_identity=""),
                                     "R1", 0.4), "FAIL")
        diff = "differs from the reference at 1 position (identity 99.98%)"
        self.assertEqual(stt.predict(row([DEPTH_FAIL, diff], ref_variants="1"), "R1", 0.4),
                         "FAIL")

    def test_fail_with_an_explicit_floor_or_below_the_fraction(self):
        explicit = DEPTH_FAIL.replace("target coverage", "minimum consensus depth")
        self.assertEqual(stt.predict(row([explicit]), "R1", 0.4), "FAIL")
        self.assertEqual(stt.predict(row([DEPTH_FAIL], depth=23.9), "R1", 0.4), "FAIL")
        self.assertEqual(stt.predict(row([DEPTH_FAIL], depth=24.0), "R1", 0.4), "WARN")

    def test_fail_with_any_other_reason(self):
        for other in ("homopolymer length uncertain at 1,234 (A x 9)",
                      "possible second version of the plasmid (base 12 C in 25% of reads)",
                      "the reference (900 bp) covers only 20% of the plasmid; within it",
                      "possible second plasmid: about 12% of 40 plasmid-length reads",
                      "assembly not circularised"):
            with self.subTest(other=other):
                self.assertEqual(stt.predict(row([DEPTH_FAIL, other]), "R1", 0.4), "FAIL")
                self.assertEqual(stt.predict(row([DEPTH_FAIL, other]), "R0", 0.4), "FAIL")

    def test_reference_free_rule_needs_no_design(self):
        r = row([DEPTH_FAIL, LOW], ref_variants="", ref_identity="")
        self.assertEqual(stt.predict(r, "R0", 0.4), "WARN")
        self.assertEqual(stt.predict(r, None, 0.4), "FAIL")
        self.assertEqual(stt.predict(row([LOW], verdict="WARN"), "R1", 0.4), "WARN")

    def test_caught_by(self):
        self.assertEqual(stt.caught_by([DEPTH_FAIL, LOW]), {"depth only"})
        self.assertEqual(stt.caught_by([DEPTH_FAIL, "differs from the reference at 1 position"]),
                         {"reference"})
        self.assertEqual(stt.caught_by(["mixed clone: two versions", "structural variant - x"]),
                         {"mixed clone", "structural"})
        self.assertEqual(stt.caught_by(["possible minority clone: about 5%"]), {"mixed clone"})
        self.assertEqual(stt.caught_by(["most reads disagree with the sequence (x)"]),
                         {"second version"})
        self.assertEqual(stt.caught_by(["not assembled: too few reads"]), {"size/assembly"})


# the made-up design tests/test_paper_numbers.py scores (exact_match needs a sequence mappy
# indexes cleanly when doubled)
DESIGN = ("ATGCGTACGTTAGCCGATCGATCGGCTAGCTAGGCTTACGATCGATGCATGCTAGCTAGCATCGATCGTAGCTAGCTGACTGAC"
          "GTCAGTCGATCGTAGCTAGCTAGCATCGACTGATCGATGCTAGCTAGCTGATCGTAGCTGATCGATCGATGCTAGCTAGCTAGC") * 6


def _tree(test) -> tuple[Path, Path]:
    data = temp_dir(test)
    refs = data / "analysis" / "inputs" / "references" / "full_reference"
    refs.mkdir(parents=True)
    (data / "analysis" / "inputs" / "sample_sheet.csv").write_text(
        "alias,barcode,approx_size,insert_reference,full_reference\n"
        "sample_01,barcode01,1056,,\nsample_03,barcode03,1056,,\n")
    for a in ("sample_01", "sample_03"):
        (refs / f"{a}.full_reference.fasta").write_text(f">{a}\n{DESIGN}\n")
    runs = temp_dir(test)
    wrong = DESIGN[:-1] + "A"

    def run(tier, arm, fc, samples):
        d = runs / tier / arm / f"out_{fc}_default"
        (d / "08b_refine").mkdir(parents=True)
        for bc in samples:                             # one per barcode, as auto writes
            (d / "barcodes" / bc).mkdir(parents=True)
            (d / "barcodes" / bc / "qc_config.json").write_text(
                json.dumps({"target_coverage": 60.0}))
        with open(d / "qc_summary.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["barcode", "verdict", "reasons", "ref_variants", "ref_identity"])
            for bc, (verdict, reasons, refv, _seq, _dp) in samples.items():
                w.writerow([bc, verdict, "; ".join(reasons), refv,
                            "100.000" if refv == "0" else ("99.9" if refv else "")])
        with open(d / "08b_refine" / "refine_summary.tsv", "w") as fh:
            fh.write("barcode\tmean_depth\n")
            for bc, s in samples.items():
                fh.write(f"{bc}\t{s[4]}\n")
        (d / "10b_polish").mkdir()                     # the auto run's merged layout
        for bc, s in samples.items():
            (d / "10b_polish" / f"{bc}.fasta").write_text(f">{bc}\n{s[3]}\n")

    for fc in ("FBC1", "FBC2"):
        run("full", "nodesign", fc, {"barcode01": ("PASS", [], "", DESIGN, 300),
                                     "barcode03": ("PASS", [], "", wrong, 300)})
        run("x30", "nodesign", fc, {"barcode01": ("FAIL", [DEPTH_FAIL], "", DESIGN, 30),
                                    "barcode03": ("FAIL", [DEPTH_FAIL], "", wrong, 30)})
        run("x30", "design", fc, {
            "barcode01": ("FAIL", [DEPTH_FAIL], "0", DESIGN, 30),
            "barcode03": ("FAIL", [DEPTH_FAIL, "differs from the reference at 1 position"],
                          "1", wrong, 30)})
    return runs, data


@requires("mappy")
class TablesTest(unittest.TestCase):

    def test_tables_from_a_run_tree(self):
        runs, data = _tree(self)
        out = temp_dir(self)
        with contextlib.redirect_stdout(io.StringIO()):
            rc = stt.main(["--runs", str(runs), "--data", str(data), "--split", "tune=FBC1",
                           "test=FBC2", "--rule", "R1", "--tune", "0.25,0.4", "--out", str(out)])
        self.assertEqual(rc, 0)
        summary = list(csv.DictReader(open(out / "tiers_summary.tsv"), delimiter="\t"))
        tune = {(r["tier"], r["arm"]): r for r in summary if r["flow_cells"] == "tune"}
        self.assertEqual(tune[("x30", "design")]["exact"], "1")
        self.assertEqual(tune[("x30", "design")]["wrong_FAIL"], "1")
        self.assertEqual(tune[("x30", "design")]["caught_reference"], "1")
        self.assertEqual(tune[("x30", "nodesign")]["caught_depth only"], "1")
        self.assertEqual(tune[("full", "nodesign")]["wrong_PASS"], "1")
        per = list(csv.DictReader(open(out / "tiers_per_sample.tsv"), delimiter="\t"))
        pred = {(r["tier"], r["arm"], r["flow_cell"], r["barcode"]): r["predicted"] for r in per}
        self.assertEqual(pred[("x30", "design", "FBC1", "barcode01")], "WARN")
        self.assertEqual(pred[("x30", "design", "FBC1", "barcode03")], "FAIL")
        self.assertEqual(pred[("x30", "nodesign", "FBC1", "barcode01")], "FAIL")
        md = (out / "tiers.md").read_text()
        self.assertIn("## Rule R1 (design required)", md)
        self.assertIn("| **tune** | all | 0.4 | all | | 1 | | **1** | 1 | **0**", md)

    def test_only_the_tuning_flow_cells(self):
        runs, data = _tree(self)
        out = temp_dir(self)
        with contextlib.redirect_stdout(io.StringIO()):
            stt.main(["--runs", str(runs), "--data", str(data), "--split", "tune=FBC1",
                      "test=FBC2", "--sets", "tune", "--out", str(out)])
        per = list(csv.DictReader(open(out / "tiers_per_sample.tsv"), delimiter="\t"))
        self.assertEqual({r["flow_cell"] for r in per}, {"FBC1"})


if __name__ == "__main__":
    unittest.main()

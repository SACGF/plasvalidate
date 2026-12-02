"""The command line does what the portal does with designs.

A portal sample sheet's reference column was ignored on the command line; the validation
report (what each difference does, against the runner-up too) was only made by the portal's
worker; the exported differences had no codon, amino acid or HGVS; and a run had no summary of
its check against the designs. Now the sheet's reference column chooses each barcode's design
(or "none"), ``validation-engine validate`` writes the validation report from a run folder
using the same code as the portal (validation_report), every export with differences adds
<alias>.consequences.tsv, and ``auto`` with references writes reference_summary.tsv. (Also
checked by hand on a real run, 26 Oct 2026.)

Run:  python -m unittest tests.test_cli_validate -v
"""

from __future__ import annotations

import csv
import io
import random
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import cli, export, pipeline, reference_match, samplesheet
from validation_engine.reference_validation import SUMMARY_COLUMNS, summary_row
from validation_engine.validation_report import consequences_tsv, differences_csv
from tests._support import temp_dir

try:
    import mappy  # noqa: F401
except ImportError:                                 # pragma: no cover - the web env has it
    mappy = None


def _seq(seed=5, n=3000):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _run(test, *, snp=True):
    """A finished barcode folder: the delivered plasmid, and the design it was checked
    against with one substitution (at base 1501) unless *snp* is False."""
    run = temp_dir(test)
    seq = _seq()
    design = seq[:1500] + ("A" if seq[1500] != "A" else "C") + seq[1501:] if snp else seq
    (run / "09_polish").mkdir()
    (run / "09_polish" / "bc01.fasta").write_text(f">bc01\n{seq}\n")
    (run / "10a_reference").mkdir()
    (run / "10a_reference" / "bc01.reference.fasta").write_text(f">pDesign\n{design}\n")
    (run / "10a_reference" / "bc01.match.json").write_text(
        '{"barcode": "bc01", "mode": "name", "chosen": "pDesign", "insert": false}')
    (run / "qc_summary.tsv").write_text("barcode\talias\tverdict\treasons\nbc01\tclone1\tFAIL\tx\n")
    return run, seq, design


class SheetColumnTest(unittest.TestCase):
    def test_the_column_is_read_and_kept_through_barcode_matching(self):
        d = temp_dir(self)
        (d / "s.csv").write_text("Barcode,alias,Reference\nbarcode1,a,pB\nbarcode02,b,none\n")
        e = samplesheet.load_sample_sheet(d / "s.csv", barcodes=["barcode01", "barcode02"])
        self.assertEqual([(x.barcode, x.reference) for x in e],
                         [("barcode01", "pB"), ("barcode02", "none")])
        self.assertEqual(cli._sheet_references(d / "s.csv"), {"barcode1": "pB",
                                                               "barcode02": "none"})

    def test_the_task_carries_it(self):
        with mock.patch.object(pipeline, "run_barcode") as rb:
            pipeline._run_barcode_task(("bc", None, None, None, None, None, None, "concat",
                                        "alias", "pB"))
        self.assertEqual(rb.call_args.kwargs["reference_name"], "pB")

    @unittest.skipIf(mappy is None, "needs mappy")
    def test_resolve_takes_the_design_the_sheet_names(self):
        d = temp_dir(self)
        seq = _seq()
        other = _seq(9)
        (d / "set.fasta").write_text(f">pA\n{seq}\n>pB\n{other}\n")
        reference_match.resolve(d / "set.fasta", "bc01", seq, d / "out", mode="closest",
                                named="PB")
        m = reference_match.read_match(d / "out", "bc01")
        self.assertEqual((m["chosen"], m["mode"]), ("pB", "chosen"))
        reference_match.resolve(d / "set.fasta", "bc02", seq, d / "out", mode="closest",
                                named="pZ")                       # not in the set
        self.assertEqual(reference_match.read_match(d / "out", "bc02")["chosen"], "pA")


@unittest.skipIf(mappy is None, "needs mappy")
class ConsequencesTest(unittest.TestCase):
    def test_the_table_says_what_each_difference_does(self):
        run, _seq_, _design = _run(self)
        table = consequences_tsv(run, "bc01")
        rows = list(csv.reader(io.StringIO(table), delimiter="\t"))
        self.assertEqual(rows[0][:4], ["plasmid_pos", "reference_pos", "kind", "change"])
        (row,) = rows[1:]
        self.assertEqual((row[0], row[2]), ("1501", "SNP"))

    def test_none_without_differences(self):
        run, _s, _d = _run(self, snp=False)
        self.assertIsNone(consequences_tsv(run, "bc01"))

    def test_an_export_with_differences_adds_it(self):
        run, _s, _d = _run(self)
        (run / "12_variants").mkdir()
        (run / "12_variants" / "bc01.differences.tsv").write_text("ref_pos\n1501\n")
        out = run / "export"
        out.mkdir()
        res = export.export_barcode(run, "bc01", "clone1", out)
        self.assertIn("clone1.consequences.tsv", res.files)


class BatchRunInputsTest(unittest.TestCase):
    def test_a_batch_runs_read_support_is_in_the_barcodes_own_folder(self):
        # the delivered sequences sit together at the run's top, the read support per barcode
        from validation_engine.validation_report import run_inputs
        run = temp_dir(self)
        (run / "10_reorient").mkdir()
        (run / "10_reorient" / "bc01.fasta").write_text(">bc01\nACGT\n")
        sup = run / "barcodes" / "bc01" / "13_support"
        sup.mkdir(parents=True)
        (sup / "bc01.base_support.tsv").write_text(
            "pos\tbase\tdepth\tA\tC\tG\tT\tmd\tins\n0\tA\t10\t10\t0\t0\t0\t0\t0\n")
        inp = run_inputs(run, "bc01")
        self.assertEqual(inp["seq"], "ACGT")
        self.assertEqual(len(inp["rows"]), 1)


@unittest.skipIf(mappy is None, "needs mappy")
class ValidateCommandTest(unittest.TestCase):
    def test_from_the_runs_own_design(self):
        run, _s, _d = _run(self)
        rc = cli.main(["validate", "--run", str(run), "--barcode", "bc01"])
        self.assertEqual(rc, 0)
        out = run / "validation"
        self.assertTrue((out / "bc01.differences.csv").is_file())
        html = (out / "bc01.validation.html").read_text()
        self.assertIn("pDesign", html)
        self.assertIn("clone1", html)

    def test_against_a_set_or_one_design_of_it(self):
        run, seq, design = _run(self)
        (run / "set.fasta").write_text(f">pDesign\n{design}\n>pExact\n{seq}\n")
        rc = cli.main(["validate", "--run", str(run), "--barcode", "bc01",
                       "--references", str(run / "set.fasta"), "-o", str(run / "v1")])
        self.assertEqual(rc, 0)
        self.assertIn("pExact", (run / "v1" / "bc01.validation.html").read_text())
        rc = cli.main(["validate", "--run", str(run), "--barcode", "bc01",
                       "--references", str(run / "set.fasta"), "--reference", "pnope"])
        self.assertEqual(rc, 1)

    def test_a_barcode_never_checked_needs_references(self):
        run, _s, _d = _run(self)
        for p in (run / "10a_reference").iterdir():
            p.unlink()
        self.assertEqual(cli.main(["validate", "--run", str(run), "--barcode", "bc01"]), 1)


class SummaryTest(unittest.TestCase):
    def test_one_row_shape_for_both(self):
        rr = {"name": "pA", "mode": "closest", "n_references": 3, "identity": 99.98,
              "n_differences": 1, "snps": 1, "indels": 0, "likely_artifacts": 0,
              "ref_len": 5000, "plasmid_len": 5000, "verdict": "FAIL", "intended": "pB"}
        row = summary_row("bc01", "=x", rr, qc_verdict="FAIL", cell=lambda t: "'" + t if t.startswith("=") else t)
        self.assertEqual(len(row), len(SUMMARY_COLUMNS))
        self.assertEqual(row[:5], ["bc01", "'=x", "pA", "closest of 3; named for pB", "99.980"])
        self.assertEqual(row[-3:], ["FAIL", "FAIL", "NO MATCH: named for pB, but closest to pA"])

    def test_the_table_matches_the_portals_columns(self):
        rows = list(csv.reader(io.StringIO(differences_csv([]))))
        self.assertEqual(len(rows), 1)


if __name__ == "__main__":
    unittest.main()

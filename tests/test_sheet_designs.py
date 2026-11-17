"""EPI2ME sample sheets' design columns, used on the command line (1.3.1, I5a).

``full_reference`` and ``insert_reference`` name a design file per barcode. They were dropped
without a word, so a sample was run unchecked. Now a path is found as written, beside the
sheet, or (EPI2ME's container paths) as its longest trailing part beside the sheet; a path that
can't be found stops the run before -o is made; ``--ignore-sheet-references`` gives 1.3.0's
behaviour. regions_bedfile is named as not used. host_reference (1.3.2, #42) names a host
genome per barcode, found the same way, in place of --host-reference. cut_site is read since
1.3.4 (#43; tests.test_linearisation): its barcodes are measured there.

Run:  python -m unittest tests.test_sheet_designs -v
"""

from __future__ import annotations

import contextlib
import io
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import cli
from validation_engine import samplesheet as S
from validation_engine.config import PipelineConfig
from validation_engine.pipeline import BarcodeResult

DESIGN = ">pA\n" + "ACGTTGCA" * 50 + "\n"
TWO = ">pA\n" + "ACGTTGCA" * 50 + "\n>pB\n" + "TTGCAACG" * 50 + "\n"


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def write(self, rel: str, text: str) -> Path:
        p = self.tmp / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8", newline="")
        return p


class LookupTest(_Tmp):
    def test_an_absolute_path_that_exists(self):
        d = self.write("elsewhere/a.fasta", DESIGN)
        sheet = self.write("run/sheet.csv", "")
        self.assertEqual(S.resolve_sheet_path(str(d), sheet), d)

    def test_a_relative_path_beside_the_sheet_then_in_the_current_folder(self):
        sheet = self.write("run/sheet.csv", "")
        beside = self.write("run/refs/a.fasta", DESIGN)
        self.assertEqual(S.resolve_sheet_path("refs/a.fasta", sheet), beside.resolve())
        cwd = self.write("cwd/other/b.fasta", DESIGN)
        old = os.getcwd()
        os.chdir(self.tmp / "cwd")
        self.addCleanup(os.chdir, old)
        self.assertEqual(S.resolve_sheet_path("other/b.fasta", sheet), cwd.resolve())

    def test_a_container_path_is_found_by_its_trailing_part(self):
        sheet = self.write("inputs/sample_sheet.csv", "")
        found = self.write("inputs/references/full_reference/sample_01.full_reference.fasta",
                           DESIGN)
        cell = "/wf-clone-validation/references/full_reference/sample_01.full_reference.fasta"
        self.assertEqual(S.resolve_sheet_path(cell, sheet), found.resolve())

    def test_a_path_found_nowhere(self):
        sheet = self.write("run/sheet.csv", "")
        self.assertIsNone(S.resolve_sheet_path("/nowhere/x.fasta", sheet))
        self.assertIsNone(S.resolve_sheet_path("", sheet))


class ParseTest(_Tmp):
    def test_the_columns_are_parsed_and_resolved(self):
        self.write("refs/full/s1.fasta", DESIGN)
        sheet = self.write("sheet.csv", "alias,barcode,approx_size,insert_reference,"
                           "full_reference\ns1,barcode01,4000,,/c/refs/full/s1.fasta\n"
                           "s2,barcode02,4000,missing.fasta,\n")
        e1, e2 = S.load_sample_sheet(sheet)
        self.assertEqual(e1.full_reference, str((self.tmp / "refs/full/s1.fasta").resolve()))
        self.assertEqual(e1.insert_reference, "")
        self.assertEqual(e2.insert_reference, "missing.fasta")       # as written: not found

    def test_a_sheet_without_them_writes_as_before(self):
        sheet = self.write("sheet.csv", "barcode,alias,approx_size\nbarcode01,s1,4000\n")
        out = self.tmp / "used.csv"
        S.write_sample_sheet(out, S.load_sample_sheet(sheet))
        self.assertEqual(out.read_bytes(),
                         b"barcode,alias,approx_size,reference,type\r\n"
                         b"barcode01,s1,4000,,test_sample\r\n")

    def test_a_sheet_with_them_writes_the_resolved_paths(self):
        d = self.write("refs/s1.fasta", DESIGN)
        sheet = self.write("sheet.csv", "barcode,alias,full_reference\nbarcode01,s1,refs/s1.fasta\n")
        out = self.tmp / "used.csv"
        S.write_sample_sheet(out, S.load_sample_sheet(sheet))
        lines = out.read_text().splitlines()
        self.assertEqual(lines[0], "barcode,alias,approx_size,reference,type,full_reference,"
                                   "insert_reference")
        self.assertEqual(lines[1], f"barcode01,s1,,,test_sample,{d.resolve()},")

    def test_unused_columns_are_counted_when_filled(self):
        sheet = self.write("sheet.csv", "barcode,alias,regions_bedfile,cut_site,host_reference\n"
                           "barcode01,s1,a.bed,,host.fa\nbarcode02,s2,b.bed,,\n")
        self.assertEqual(S.unused_columns(sheet), {"regions_bedfile": 2})


class DesignsTest(_Tmp):
    def test_each_row(self):
        self.write("full/a.fasta", DESIGN)
        self.write("full/two.fasta", TWO)
        self.write("ins/i.fasta", ">insA\nACGTACGTAAAA\n")
        sheet = self.write("sheet.csv", "barcode,full_reference,insert_reference\n"
                           "barcode01,full/a.fasta,\nbarcode02,,ins/i.fasta\n"
                           "barcode03,full/two.fasta,ins/i.fasta\nbarcode04,,\n")
        designs, problems = S.sheet_designs(sheet)
        self.assertEqual(problems, [])
        self.assertEqual(sorted(designs), ["barcode01", "barcode02", "barcode03"])
        self.assertEqual((designs["barcode01"].insert, designs["barcode01"].records),
                         (False, ("pA",)))
        self.assertEqual((designs["barcode02"].insert, designs["barcode02"].records),
                         (True, ("insA",)))
        self.assertEqual(designs["barcode03"].records, ("pA", "pB"))
        self.assertTrue(designs["barcode03"].insert_ignored)
        self.assertEqual(S.sheet_designs(sheet, ignore=True), ({}, []))
        self.assertEqual(sorted(S.sheet_designs(sheet, ["barcode02"])[0]), ["barcode02"])

    def test_problems(self):
        self.write("full/a.fasta", DESIGN)
        (self.tmp / "afolder").mkdir()
        sheet = self.write("sample_sheet.csv", "barcode,reference,full_reference\n"
                           "barcode01,none,full/a.fasta\n"
                           "barcode02,,/wf-clone-validation/refs/x.fasta\n"
                           "barcode03,,afolder\n")
        _, problems = S.sheet_designs(sheet)
        self.assertEqual(problems[0], "sample sheet sample_sheet.csv: barcode01's reference is "
                                      "'none' (no check), but its full_reference names a design")
        self.assertEqual(problems[1], "sample sheet sample_sheet.csv: barcode02's full_reference "
                                      "/wf-clone-validation/refs/x.fasta was not found (nor "
                                      "refs/x.fasta beside the sheet)")
        self.assertIn("is a folder, not a design file", problems[2])

    def test_the_config_follows_the_design(self):
        cfg = PipelineConfig()
        self.assertIs(cli._design_config(cfg, None), cfg)
        one = S.SheetDesign(Path("/x"), insert=False, records=("pA",))
        self.assertIs(cli._design_config(cfg, one), cfg)
        two = S.SheetDesign(Path("/x"), insert=False, records=("pA", "pB"))
        self.assertEqual(cli._design_config(cfg, two).reference_match, "closest")
        ins = S.SheetDesign(Path("/x"), insert=True, records=("insA",))
        self.assertEqual(cli._design_config(cfg, ins).reference_inserts, ("insA",))


class AutoTest(_Tmp):
    def setUp(self):
        super().setUp()
        for bc in ("barcode01", "barcode02", "barcode03"):
            (self.tmp / "in" / bc).mkdir(parents=True)
        self.tasks = []

    def _auto(self, sheet: Path, *extra):
        def fake_task(task):
            self.tasks.append(task)
            return BarcodeResult(task[0], task[2], produced=True, length=4000, circular=True)

        out = io.StringIO()
        with mock.patch.object(cli.pipeline_mod, "_run_barcode_task", fake_task), \
                mock.patch.object(cli.pipeline_mod, "publish", lambda o: None), \
                mock.patch.object(cli.qc_mod, "run", lambda run, sample_sheet=None: []), \
                mock.patch.object(cli, "_report_reference_problems", lambda o: None), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            rc = cli.main(["auto", str(self.tmp / "in"), "-o", str(self.tmp / "out"),
                           "--no-progress", "--sample-sheet", str(sheet), *extra])
        return rc, out.getvalue()

    def _sheet(self):
        self.write("inputs/references/full_reference/s1.fasta", DESIGN)
        self.write("inputs/references/inserts/s2.fasta", ">insB\nACGTACGTAAAA\n")
        self.write("inputs/references/full_reference/s3.fasta", TWO)
        self.write("inputs/references/inserts/s3.fasta", ">insC\nACGTACGTAAAA\n")
        return self.write("inputs/sample_sheet.csv",
                          "alias,barcode,approx_size,insert_reference,full_reference,cut_site\n"
                          "s1,barcode01,4000,,/wf-clone-validation/references/full_reference/s1.fasta,\n"
                          "s2,barcode02,4000,/wf-clone-validation/references/inserts/s2.fasta,,EcoRI\n"
                          "s3,barcode03,4000,/wf-clone-validation/references/inserts/s3.fasta,"
                          "/wf-clone-validation/references/full_reference/s3.fasta,EcoRI\n")

    def test_each_barcode_gets_its_sheets_design(self):
        rc, text = self._auto(self._sheet())
        self.assertEqual(rc, 0, text)
        by = {t[0]: t for t in self.tasks}
        refs = self.tmp / "inputs" / "references"
        self.assertEqual(by["barcode01"][5], (refs / "full_reference/s1.fasta").resolve())
        self.assertEqual(by["barcode01"][3], PipelineConfig.from_args(
            cli.build_parser().parse_args(["auto", "x", "-o", "y"])))
        self.assertEqual(by["barcode02"][5], (refs / "inserts/s2.fasta").resolve())
        self.assertEqual(by["barcode02"][3].reference_inserts, ("insB",))
        self.assertEqual(by["barcode03"][5], (refs / "full_reference/s3.fasta").resolve())
        self.assertEqual(by["barcode03"][3].reference_match, "closest")
        self.assertIn("warning: barcode03: insert_reference is not checked, because its "
                      "full_reference is (PlasValidate checks one design per sample)", text)
        self.assertEqual((by["barcode02"][3].cut_site, by["barcode03"][3].cut_site),
                         ("EcoRI", "EcoRI"))
        self.assertNotIn("cut_site column is not used", text)

    def test_the_override_of_references_is_said(self):
        other = self.write("other.fasta", DESIGN)
        rc, text = self._auto(self._sheet(), "--references", str(other))
        self.assertEqual(rc, 0, text)
        self.assertIn("3 barcode(s) are checked against the design file their sample sheet "
                      "names, not --references: barcode01, barcode02, barcode03", text)

    def test_a_missing_path_stops_before_the_output_folder_is_made(self):
        sheet = self.write("sheet.csv", "barcode,full_reference\nbarcode01,/nowhere/x.fasta\n"
                           "barcode02,/nowhere/refs/y.fasta\n")
        rc, text = self._auto(sheet)
        self.assertEqual(rc, 1)
        self.assertEqual(self.tasks, [])
        self.assertFalse((self.tmp / "out").exists())
        self.assertIn("error: sample sheet sheet.csv: barcode01's full_reference /nowhere/x.fasta "
                      "was not found (nor x.fasta beside the sheet).\n", text)
        self.assertIn("barcode02's full_reference /nowhere/refs/y.fasta was not found", text)
        self.assertIn("Fix the paths, or give --ignore-sheet-references to run without the "
                      "sheet's designs.", text)

    def test_ignore_sheet_references_runs_as_before(self):
        sheet = self.write("sheet.csv", "barcode,full_reference\nbarcode01,/nowhere/x.fasta\n")
        rc, text = self._auto(sheet, "--ignore-sheet-references")
        self.assertEqual(rc, 0, text)
        self.assertTrue(all(t[5] is None for t in self.tasks))

    def test_a_sheet_without_the_columns_runs_as_before(self):
        sheet = self.write("sheet.csv", "barcode,alias,approx_size\nbarcode01,s1,4000\n")
        rc, text = self._auto(sheet)
        self.assertEqual(rc, 0, text)
        self.assertTrue(all(t[5] is None for t in self.tasks))
        self.assertNotIn("sample sheet's", text)


class HostTest(AutoTest):
    """A sheet's host_reference column: the barcode's reads are filtered against that genome
    (task[4], run_barcode's host_reference), in place of --host-reference (#42)."""

    def _hosts(self):
        self.write("inputs/references/host/ecoli.fasta", ">chr\nACGT\n")
        self.write("inputs/references/host/yeast.fasta", ">chr\nTTGA\n")
        return self.write("inputs/sample_sheet.csv",
                          "alias,barcode,host_reference\n"
                          "s1,barcode01,/wf-clone-validation/references/host/ecoli.fasta\n"
                          "s2,barcode02,references/host/yeast.fasta\n"
                          "s3,barcode03,\n")

    def test_each_barcode_gets_its_sheets_host(self):
        rc, text = self._auto(self._hosts())
        self.assertEqual(rc, 0, text)
        by = {t[0]: t[4] for t in self.tasks}
        host = self.tmp / "inputs" / "references" / "host"
        self.assertEqual(by, {"barcode01": (host / "ecoli.fasta").resolve(),
                              "barcode02": (host / "yeast.fasta").resolve(),
                              "barcode03": None})
        self.assertNotIn("host_reference", text)          # read, so no "not used" warning

    def test_host_reference_fills_in_and_the_sheet_wins(self):
        run_host = self.write("k12.fasta", ">k12\nACGT\n")
        rc, text = self._auto(self._hosts(), "--host-reference", str(run_host))
        self.assertEqual(rc, 0, text)
        by = {t[0]: t[4] for t in self.tasks}
        self.assertEqual(by["barcode01"].name, "ecoli.fasta")
        self.assertEqual(by["barcode03"], run_host)
        self.assertIn("2 barcode(s) are filtered against the host genome their sample sheet "
                      "names, not --host-reference: barcode01, barcode02", text)

    def test_a_missing_host_stops_before_the_output_folder_is_made(self):
        sheet = self.write("sheet.csv", "barcode,host_reference\nbarcode01,/nowhere/h.fasta\n")
        rc, text = self._auto(sheet)
        self.assertEqual(rc, 1)
        self.assertEqual(self.tasks, [])
        self.assertFalse((self.tmp / "out").exists())
        self.assertIn("error: sample sheet sheet.csv: barcode01's host_reference /nowhere/h.fasta "
                      "was not found (nor h.fasta beside the sheet).\n", text)

    def test_a_folder_is_not_a_host(self):
        (self.tmp / "hostdir").mkdir()
        sheet = self.write("sheet.csv", f"barcode,host_reference\nbarcode01,{self.tmp / 'hostdir'}\n")
        rc, text = self._auto(sheet)
        self.assertEqual(rc, 1)
        self.assertIn("is a folder, not a genome file", text)

    def test_ignore_sheet_references_leaves_the_host_out(self):
        sheet = self.write("sheet.csv", "barcode,host_reference\nbarcode01,/nowhere/h.fasta\n")
        rc, text = self._auto(sheet, "--ignore-sheet-references")
        self.assertEqual(rc, 0, text)
        self.assertTrue(all(t[4] is None for t in self.tasks))

    def test_run_barcode_takes_its_rows_host(self):
        sheet = self._hosts()
        seen = {}

        def fake_run(barcode, raw, out, config, **kw):
            seen.update(kw)
            return BarcodeResult(barcode, out, produced=True, length=4000, circular=True)

        out = io.StringIO()
        with mock.patch.object(cli.pipeline_mod, "run_barcode", fake_run), \
                mock.patch.object(cli.qc_mod, "run", lambda run, sample_sheet=None: []), \
                mock.patch.object(cli, "_report_reference_problems", lambda o: None), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            cli.main(["run-barcode", "barcode02", "-i", str(self.tmp / "in"),
                      "-o", str(self.tmp / "rb"), "--sample-sheet", str(sheet)])
        self.assertEqual(seen.get("host_reference"),
                         (self.tmp / "inputs/references/host/yeast.fasta").resolve(), out.getvalue())

    def test_the_used_copy_keeps_the_resolved_host(self):
        sheet = self._hosts()
        out = self.tmp / "used.csv"
        S.write_sample_sheet(out, S.load_sample_sheet(sheet))
        lines = out.read_text().splitlines()
        self.assertEqual(lines[0], "barcode,alias,approx_size,reference,type,host_reference")
        self.assertEqual(lines[1], "barcode01,s1,,,test_sample,"
                         f"{(self.tmp / 'inputs/references/host/ecoli.fasta').resolve()}")


if __name__ == "__main__":
    unittest.main()

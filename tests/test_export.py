"""Unit tests for the alias-named deliverable exporter (export.py).

export.py repackages a run's per-barcode outputs into EPI2ME-style, alias-named
files. Its logic is pure filesystem plumbing: pick the most-processed FASTA
(``_final_fasta`` precedence 10b_polish > 10_reorient > 09_polish, suffix order
.fasta/.fa/.fna), rewrite it wrapped at 60 cols under the sanitized alias
(``_write_fasta``), and copy the pLannotate outputs across (``export_barcode``).
``run`` drives that over a sample sheet or, absent a sheet, over 09_polish globs.

These tests build fake run directories under ``tempfile.TemporaryDirectory`` and
call the public functions directly. The only cross-module dependencies exercised
(``sanitize_alias``, ``_longest_seq``, ``load_sample_sheet``) are themselves pure.
No bio tools, subprocesses, or network access are involved.

Run:  python -m unittest tests.test_export -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import export as export_mod
from validation_engine.export import (
    ExportResult,
    _final_fasta,
    _write_fasta,
    export_barcode,
    run,
)

from tests._support import requires_numpy

RND = random.Random(1789)


def _dna(n: int) -> str:
    return "".join(RND.choice("ACGT") for _ in range(n))


class _TmpMixin(unittest.TestCase):
    # the dot plot (<alias>.dotplot.svg) has its own tests below; these are about the rest
    DOTPLOT = False

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.root = Path(self._tmp.name)
        if not self.DOTPLOT:
            p = mock.patch.object(export_mod, "write_dotplot", return_value=None)
            p.start()
            self.addCleanup(p.stop)

    def _mk(self, rel: str) -> Path:
        """Create (and return) a subdirectory of the temp root."""
        d = self.root / rel
        d.mkdir(parents=True, exist_ok=True)
        return d

    @staticmethod
    def _seq_lines(path: Path) -> list[str]:
        lines = path.read_text(encoding="utf-8").splitlines()
        return [ln for ln in lines if not ln.startswith(">")]

    @staticmethod
    def _header(path: Path) -> str:
        return path.read_text(encoding="utf-8").splitlines()[0]


class TestWriteFasta(_TmpMixin):
    def test_wraps_at_width_and_round_trips(self):
        seq = _dna(130)
        out = self.root / "wrapped.fasta"
        _write_fasta(out, "name", seq, width=60)

        text = out.read_text(encoding="utf-8")
        lines = text.splitlines()
        self.assertEqual(lines[0], ">name")
        seq_lines = lines[1:]
        # 130 chars at width 60 -> 60 / 60 / 10.
        self.assertEqual([len(ln) for ln in seq_lines], [60, 60, 10])
        # Non-header lines concatenate back to the exact input sequence.
        self.assertEqual("".join(seq_lines), seq)
        # Every physical line is newline-terminated (header + 3 seq lines).
        self.assertEqual(text.count("\n"), 4)

    def test_default_width_is_60(self):
        seq = _dna(61)
        out = self.root / "default_width.fasta"
        _write_fasta(out, "n", seq)  # no width -> default 60
        self.assertEqual([len(ln) for ln in self._seq_lines(out)], [60, 1])

    def test_empty_sequence_writes_only_header(self):
        out = self.root / "empty.fasta"
        _write_fasta(out, "solo", "", width=60)
        self.assertEqual(out.read_text(encoding="utf-8"), ">solo\n")
        self.assertEqual(self._seq_lines(out), [])


class TestFinalFasta(_TmpMixin):
    def test_stage_precedence_10b_then_reorient_then_polish(self):
        self._mk("09_polish").joinpath("bc.fasta").write_text(">bc\nAAA\n")
        self._mk("10_reorient").joinpath("bc.fasta").write_text(">bc\nCCC\n")
        self._mk("10b_polish").joinpath("bc.fasta").write_text(">bc\nGGG\n")

        # All three present -> 10b_polish wins.
        self.assertEqual(
            _final_fasta(self.root, "bc"), self.root / "10b_polish" / "bc.fasta"
        )
        # Drop 10b_polish -> reorient wins.
        (self.root / "10b_polish" / "bc.fasta").unlink()
        self.assertEqual(
            _final_fasta(self.root, "bc"), self.root / "10_reorient" / "bc.fasta"
        )
        # Drop reorient too -> polish is the last resort.
        (self.root / "10_reorient" / "bc.fasta").unlink()
        self.assertEqual(
            _final_fasta(self.root, "bc"), self.root / "09_polish" / "bc.fasta"
        )

    def test_suffix_order_prefers_fa_over_fna(self):
        polish = self._mk("09_polish")
        polish.joinpath("bc.fna").write_text(">bc\nAAA\n")
        polish.joinpath("bc.fa").write_text(">bc\nCCC\n")
        # Loop order is .fasta, .fa, .fna; .fasta is absent so .fa is returned.
        self.assertEqual(_final_fasta(self.root, "bc"), polish / "bc.fa")

    def test_returns_none_when_no_candidate(self):
        self._mk("09_polish")  # empty dir, no bc.* file
        self.assertIsNone(_final_fasta(self.root, "bc"))
        # Also None when the barcode simply is not present anywhere.
        self.assertIsNone(_final_fasta(self.root, "missing"))


class TestExportBarcode(_TmpMixin):
    def test_happy_path_picks_longest_record(self):
        short = _dna(90)
        plasmid = _dna(250)  # the longest record -> the chosen sequence
        self._mk("09_polish").joinpath("bc.fasta").write_text(
            f">contig_short\n{short}\n>contig_plasmid\n{plasmid}\n"
        )
        out_dir = self._mk("export")

        res = export_barcode(self.root, "bc", "My Sample", out_dir)

        self.assertIsInstance(res, ExportResult)
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.barcode, "bc")
        self.assertEqual(res.alias, "My Sample")
        self.assertEqual(res.files, ["My_Sample.final.fasta"])

        final = out_dir / "My_Sample.final.fasta"
        self.assertTrue(final.exists())
        self.assertEqual(self._header(final), ">My_Sample")
        # The longest (plasmid) record's sequence was exported, wrapped at 60.
        self.assertEqual("".join(self._seq_lines(final)), plasmid)
        self.assertEqual(len(self._seq_lines(final)), 5)  # 250 / 60 = 4 x 60 + 10

    def test_blank_alias_falls_back_to_barcode_stem(self):
        seq = _dna(120)
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{seq}\n")
        out_dir = self._mk("export")

        res = export_barcode(self.root, "bc", "", out_dir)

        self.assertEqual(res.status, "ok")
        self.assertEqual(res.files, ["bc.final.fasta"])
        self.assertEqual(self._header(out_dir / "bc.final.fasta"), ">bc")

    def test_traversal_alias_is_confined_to_out_dir(self):
        # sanitize_alias is documented defence-in-depth: a crafted alias must not let
        # the deliverable escape out_dir. Path separators and '..' are neutralised, so
        # the write lands directly inside out_dir under a separator-free filename.
        seq = _dna(120)
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{seq}\n")
        out_dir = self._mk("export")

        res = export_barcode(self.root, "bc", "../../evil", out_dir)

        self.assertEqual(res.status, "ok")
        self.assertEqual(len(res.files), 1)
        name = res.files[0]
        # The deliverable filename carries no path separators (no traversal component).
        self.assertNotIn("/", name)
        self.assertNotIn("\\", name)
        self.assertEqual(Path(name).name, name)
        self.assertTrue(name.endswith(".final.fasta"))
        # It exists directly under out_dir, and nothing escaped above it.
        self.assertTrue((out_dir / name).exists())
        self.assertFalse((self.root / "evil.final.fasta").exists())
        self.assertFalse((self.root.parent / "evil.final.fasta").exists())

    def test_copies_all_plannotate_outputs(self):
        seq = _dna(120)
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{seq}\n")
        annotate = self._mk("11_annotate")
        gbk_bytes = b"LOCUS bc 120 bp DNA circular\n//\n"
        html_bytes = b"<html><body>plasmid map</body></html>"
        csv_bytes = b"feature,start,end\nori,1,50\n"
        annotate.joinpath("bc_pLann.gbk").write_bytes(gbk_bytes)
        annotate.joinpath("bc_pLann.html").write_bytes(html_bytes)
        annotate.joinpath("bc_pLann.csv").write_bytes(csv_bytes)
        out_dir = self._mk("export")

        res = export_barcode(self.root, "bc", "My Sample", out_dir)

        # final.fasta first, then gbk / html / csv in the source's fixed order.
        self.assertEqual(
            res.files,
            [
                "My_Sample.final.fasta",
                "My_Sample.annotations.gbk",
                "My_Sample.plasmid_map.html",
                "My_Sample.annotations.csv",
            ],
        )
        # the GenBank is renamed after the sample (test_genbank_title), the rest kept
        self.assertEqual((out_dir / "My_Sample.annotations.gbk").read_text(),
                         "LOCUS       My_Sample                120 bp DNA circular\n//\n")
        self.assertEqual((out_dir / "My_Sample.plasmid_map.html").read_bytes(), html_bytes)
        self.assertEqual((out_dir / "My_Sample.annotations.csv").read_bytes(), csv_bytes)

    def test_partial_plannotate_only_emits_present_files(self):
        seq = _dna(120)
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{seq}\n")
        annotate = self._mk("11_annotate")
        annotate.joinpath("bc_pLann.gbk").write_bytes(b"LOCUS\n//\n")  # only the gbk
        out_dir = self._mk("export")

        res = export_barcode(self.root, "bc", "My Sample", out_dir)

        self.assertEqual(
            res.files, ["My_Sample.final.fasta", "My_Sample.annotations.gbk"]
        )
        self.assertFalse((out_dir / "My_Sample.plasmid_map.html").exists())
        self.assertFalse((out_dir / "My_Sample.annotations.csv").exists())

    def test_no_assembly_when_no_final_fasta(self):
        out_dir = self._mk("export")  # run_dir has no stage dirs at all
        res = export_barcode(self.root, "bc", "My Sample", out_dir)
        self.assertEqual(res.status, "no_assembly")
        self.assertEqual(res.files, [])
        self.assertFalse((out_dir / "My_Sample.final.fasta").exists())

    def test_header_only_fasta_is_no_assembly(self):
        # A FASTA with a header but no sequence -> _longest_seq == '' -> no_assembly.
        self._mk("09_polish").joinpath("bc.fasta").write_text(">bc\n")
        out_dir = self._mk("export")
        res = export_barcode(self.root, "bc", "My Sample", out_dir)
        self.assertEqual(res.status, "no_assembly")
        self.assertEqual(res.files, [])
        self.assertFalse((out_dir / "My_Sample.final.fasta").exists())


class TestExportProvenance(_TmpMixin):
    """1.3.1 (P1a): provenance.json goes out as <stem>.provenance.json, as it was written."""

    PROV = b'{"schema_version": 1, "barcode": "bc"}'

    def test_copied_from_the_subtree(self):
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{_dna(120)}\n")
        self.root.joinpath("provenance.json").write_bytes(self.PROV)
        out_dir = self._mk("export")
        res = export_barcode(self.root, "bc", "My Sample", out_dir)
        self.assertEqual(res.files, ["My_Sample.final.fasta", "My_Sample.provenance.json"])
        self.assertEqual((out_dir / "My_Sample.provenance.json").read_bytes(), self.PROV)

    def test_copied_from_a_command_line_run_folder(self):
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{_dna(120)}\n")
        self._mk("barcodes/bc").joinpath("provenance.json").write_bytes(self.PROV)
        out_dir = self._mk("export")
        res = export_barcode(self.root, "bc", "bc", out_dir)
        self.assertIn("bc.provenance.json", res.files)

    def test_an_old_file_without_a_schema_is_copied_as_it_is(self):
        old = b'{"plasvalidate": "1.2.0"}'
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{_dna(120)}\n")
        self.root.joinpath("provenance.json").write_bytes(old)
        out_dir = self._mk("export")
        export_barcode(self.root, "bc", "bc", out_dir)
        self.assertEqual((out_dir / "bc.provenance.json").read_bytes(), old)

    def test_no_file_without_one(self):
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{_dna(120)}\n")
        out_dir = self._mk("export")
        res = export_barcode(self.root, "bc", "bc", out_dir)
        self.assertEqual(res.files, ["bc.final.fasta"])


@requires_numpy
class TestExportDotplot(_TmpMixin):
    """<alias>.dotplot.svg: the report's dot plot as a file, for a report or an ELN (#49)."""
    DOTPLOT = True

    def test_written_with_the_arrays_the_support_step_found(self):
        unit = _dna(150)
        seq = _dna(2000) + unit * 10 + _dna(2000)
        self._mk("10_reorient").joinpath("bc.fasta").write_text(f">c\n{seq}\n")
        self._mk("13_support").joinpath("bc.repeats.tsv").write_text(
            "start\tend\tperiod\tcopies\treads\tlengths\n2001\t3500\t150\t10.0\t5\t1500:5\n")
        out_dir = self._mk("export")
        res = export_barcode(self.root, "bc", "My Sample", out_dir)
        self.assertEqual(res.files, ["My_Sample.final.fasta", "My_Sample.dotplot.svg"])
        svg = (out_dir / "My_Sample.dotplot.svg").read_text()
        self.assertTrue(svg.startswith('<svg xmlns="http://www.w3.org/2000/svg"'))
        self.assertIn("<title>Dot plot of the 5,500 bp sequence My Sample against itself: "
                      "9 direct repeats, 0 inverted repeats, 1 repeat array</title>", svg)
        self.assertIn("repeat array</text>", svg)
        self.assertNotIn("<script", svg)

    def test_the_same_sequence_gives_the_same_file(self):
        seq = _dna(3000)
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{seq}\n")
        a, b = self._mk("a"), self._mk("b")
        export_barcode(self.root, "bc", "s", a)
        export_barcode(self.root, "bc", "s", b)
        self.assertEqual((a / "s.dotplot.svg").read_bytes(), (b / "s.dotplot.svg").read_bytes())

    def test_none_for_a_sequence_too_short_to_draw(self):
        self._mk("09_polish").joinpath("bc.fasta").write_text(">c\nACGTACGT\n")
        out_dir = self._mk("export")
        res = export_barcode(self.root, "bc", "s", out_dir)
        self.assertEqual(res.files, ["s.final.fasta"])

    def test_a_failure_never_loses_the_export(self):
        self._mk("09_polish").joinpath("bc.fasta").write_text(f">c\n{_dna(500)}\n")
        out_dir = self._mk("export")
        with mock.patch("validation_engine.dotplot.for_report", side_effect=RuntimeError("x")), \
                self.assertLogs(export_mod.log, level="WARNING"):
            res = export_barcode(self.root, "bc", "s", out_dir)
        self.assertEqual(res.files, ["s.final.fasta"])


class TestRun(_TmpMixin):
    def _write_sheet(self, text: str) -> Path:
        path = self.root / "samples.csv"
        path.write_text(text, encoding="utf-8")
        return path

    def test_with_sheet_exports_present_and_skips_missing(self):
        seq = _dna(120)
        self._mk("09_polish").joinpath("bc01.fasta").write_text(f">c\n{seq}\n")
        sheet = self._write_sheet(
            "barcode,alias,approx_size\n"
            "bc01,Plasmid A,3000\n"
            "bc99,Missing Sample,4000\n"
        )
        out_dir = self.root / "out"

        results = run(self.root, sheet, out_dir)

        # bc99 has no assembly and no final FASTA -> skipped entirely.
        self.assertEqual(len(results), 1)
        only = results[0]
        self.assertEqual(only.barcode, "bc01")
        self.assertEqual(only.alias, "Plasmid A")
        self.assertEqual(only.status, "ok")
        self.assertEqual(only.files, ["Plasmid_A.final.fasta"])
        # Alias-named deliverable was actually created in the (auto-made) out dir.
        self.assertTrue((out_dir / "Plasmid_A.final.fasta").exists())
        self.assertFalse((out_dir / "Missing_Sample.final.fasta").exists())

    def test_colliding_aliases_do_not_overwrite(self):
        # Two barcodes whose aliases sanitize to the same stem must both produce distinct
        # files, not have the second silently overwrite the first.
        self._mk("09_polish").joinpath("bc01.fasta").write_text(f">a\n{_dna(120)}\n")
        (self.root / "09_polish").joinpath("bc02.fasta").write_text(f">b\n{_dna(150)}\n")
        sheet = self._write_sheet(
            "barcode,alias,approx_size\n"
            "bc01,My/Sample,3000\n"      # -> My_Sample
            "bc02,My_Sample,3000\n"      # -> My_Sample (collision)
        )
        out_dir = self.root / "out"
        results = run(self.root, sheet, out_dir)
        self.assertEqual(len(results), 2)
        finals = sorted(p.name for p in out_dir.glob("*.final.fasta"))
        self.assertEqual(finals, ["My_Sample.final.fasta", "My_Sample__bc02.final.fasta"])

    def test_with_sheet_retains_present_but_empty_sample(self):
        # bc01: a real assembly -> ok, retained.
        self._mk("09_polish").joinpath("bc01.fasta").write_text(f">c\n{_dna(120)}\n")
        # bc02: FASTA present but header-only -> _longest_seq == '' -> no_assembly,
        # yet _final_fasta(run_dir, 'bc02') is truthy. run()'s skip clause is
        # `status == 'no_assembly' AND not _final_fasta(...)`, so bc02 (which HAS a
        # file) must be RETAINED and reported, distinguishing 'ran but empty' from
        # 'never ran'. Dropping the `and not _final_fasta(...)` clause would wrongly
        # skip bc02 and this test would fail.
        (self.root / "09_polish").joinpath("bc02.fasta").write_text(">bc02\n")
        # bc99: no FASTA anywhere -> no_assembly AND no final fasta -> skipped.
        sheet = self._write_sheet(
            "barcode,alias,approx_size\n"
            "bc01,Plasmid A,3000\n"
            "bc02,Empty Sample,3500\n"
            "bc99,Missing Sample,4000\n"
        )
        out_dir = self.root / "out"

        results = run(self.root, sheet, out_dir)

        # Order-independent: bc01 (ok) and bc02 (present-but-empty) kept; bc99 dropped.
        by_barcode = {r.barcode: r for r in results}
        self.assertEqual(set(by_barcode), {"bc01", "bc02"})
        self.assertEqual(len(results), 2)
        self.assertEqual(by_barcode["bc01"].status, "ok")
        self.assertEqual(by_barcode["bc01"].files, ["Plasmid_A.final.fasta"])
        # The present-but-empty sample is reported with no deliverables.
        self.assertEqual(by_barcode["bc02"].status, "no_assembly")
        self.assertEqual(by_barcode["bc02"].alias, "Empty Sample")
        self.assertEqual(by_barcode["bc02"].files, [])
        # No deliverable file was written for the empty sample.
        self.assertFalse((out_dir / "Empty_Sample.final.fasta").exists())

    def test_without_sheet_globs_09_polish_named_by_stem(self):
        polish = self._mk("09_polish")
        # Create the files in reverse of the expected order so that only a real
        # sorted() call in run() (not filesystem/creation order) can produce the
        # asserted ['bc01', 'bc02']; an unsorted glob would surface bc02 first.
        polish.joinpath("bc02.fasta").write_text(f">c\n{_dna(140)}\n")
        polish.joinpath("bc01.fasta").write_text(f">c\n{_dna(100)}\n")
        out_dir = self.root / "out"

        results = run(self.root, None, out_dir)

        self.assertEqual(len(results), 2)
        # sorted() glob order -> bc01 then bc02, each named by its own stem.
        self.assertEqual([r.barcode for r in results], ["bc01", "bc02"])
        self.assertEqual([r.alias for r in results], ["bc01", "bc02"])
        self.assertEqual(
            [r.files for r in results],
            [["bc01.final.fasta"], ["bc02.final.fasta"]],
        )
        self.assertTrue((out_dir / "bc01.final.fasta").exists())
        self.assertTrue((out_dir / "bc02.final.fasta").exists())

    def test_without_sheet_no_polish_dir_returns_empty(self):
        out_dir = self.root / "out"
        self.assertEqual(run(self.root, None, out_dir), [])
        # run() still creates the output directory even with nothing to export.
        self.assertTrue(out_dir.is_dir())


if __name__ == "__main__":
    unittest.main(verbosity=2)

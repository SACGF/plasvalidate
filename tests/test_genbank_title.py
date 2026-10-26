"""Each delivered GenBank is named after its sample, with the version, verdict and reference.

pLannotate names every record "construct" with the definition ".", and the export copied the
file as it was, so 96 clones imported into Benchling or Geneious were 96 records called
"construct". The exported copy now has the sample's LOCUS name (at most 16 characters), a
DEFINITION giving the alias, the PlasValidate version, the QC verdict and the reference with
its identity, and a COMMENT saying how it was made; the length, topology and features are
kept, and the annotation cache keeps pLannotate's own file.

Run:  python -m unittest tests.test_genbank_title -v
"""

from __future__ import annotations

import io
import unittest
from pathlib import Path

from validation_engine import __version__, export
from tests._support import temp_dir

REPO = Path(__file__).resolve().parents[1]
DEMO = (REPO / "plasvalidate" / "example_data" / "demo" / "barcode01.annotations.gbk").read_text()

try:
    from Bio import SeqIO
except ImportError:                                 # pragma: no cover - the genbank extra
    SeqIO = None


class TitleTest(unittest.TestCase):
    def test_the_locus_name(self):
        self.assertEqual(export.locus_name("pUC19 clone #3"), "pUC19_clone__3")
        self.assertEqual(export.locus_name("a" * 30), "a" * 16)
        self.assertEqual(export.locus_name("", "barcode07"), "barcode07")
        self.assertEqual(export.locus_name("  ", None), "plasmid")

    def test_the_header_is_rewritten_and_the_rest_kept(self):
        out = export.titled_genbank(DEMO, "clone7", "clone7, PlasValidate 1.2 consensus, "
                                    "QC PASS, vs pA 100.00%.", "Assembled from the reads.")
        lines = out.splitlines()
        date = DEMO.splitlines()[0].split()[-1]               # pLannotate's own date, kept
        self.assertEqual(lines[0], "LOCUS       clone7                  6361 bp    DNA     "
                                   f"circular SYN {date}")
        self.assertEqual(lines[1], "DEFINITION  clone7, PlasValidate 1.2 consensus, QC PASS, vs "
                                   "pA 100.00%.")
        self.assertIn("COMMENT     Annotated with pLannotate v2.0.0", lines)
        self.assertIn("            Assembled from the reads.", lines)
        self.assertEqual(out[out.index("FEATURES"):], DEMO[DEMO.index("FEATURES"):])

    def test_a_file_without_a_comment_gets_one(self):
        text = DEMO.replace("COMMENT     Annotated with pLannotate v2.0.0\n", "")
        out = export.titled_genbank(text, "x", "x.", "Made here.")
        self.assertIn("COMMENT     Made here.\nFEATURES", out)

    def test_something_else_is_left_alone(self):
        self.assertEqual(export.titled_genbank(">x\nACGT\n", "x", "d.", "c."), ">x\nACGT\n")

    @unittest.skipIf(SeqIO is None, "needs Biopython")
    def test_genbank_readers_take_it(self):
        out = export.titled_genbank(DEMO, export.locus_name("pUC19 clone #3 long name"),
                                    "pUC19 clone #3, PlasValidate 1.2 consensus, QC PASS.",
                                    "Assembled from the reads of barcode01.")
        rec = next(SeqIO.parse(io.StringIO(out), "genbank"))
        self.assertEqual(rec.name, "pUC19_clone__3_l")
        self.assertEqual(rec.description, "pUC19 clone #3, PlasValidate 1.2 consensus, QC PASS")
        self.assertEqual((len(rec.seq), rec.annotations["topology"]), (6361, "circular"))


class ExportTest(unittest.TestCase):
    def test_the_exported_copy_carries_the_title(self):
        run = temp_dir(self)
        (run / "11_annotate").mkdir()
        (run / "11_annotate" / "barcode01_pLann.gbk").write_text(DEMO)
        (run / "09_polish").mkdir()
        (run / "09_polish" / "barcode01.fasta").write_text(">barcode01\nACGTACGT\n")
        (run / "qc_summary.tsv").write_text("barcode\talias\tverdict\nbarcode01\tmy clone\tWARN\n")
        out = run / "out"
        out.mkdir()
        export.export_barcode(run, "barcode01", "my clone", out)
        text = (out / "my_clone.annotations.gbk").read_text()
        self.assertTrue(text.startswith("LOCUS       my_clone "))
        self.assertIn(f"DEFINITION  my clone, PlasValidate {__version__} consensus, QC WARN.",
                      text)
        self.assertIn("Assembled from the reads of barcode01", text)
        # pLannotate's own file (the cache's copy) is untouched
        self.assertEqual((run / "11_annotate" / "barcode01_pLann.gbk").read_text(), DEMO)


if __name__ == "__main__":
    unittest.main()


@unittest.skipIf(SeqIO is None, "needs Biopython")
class MarkedGenbankTest(unittest.TestCase):
    """The validation's marked GenBank keeps the exported name and says what was added."""

    def test_its_name_and_description(self):
        import tests_web  # noqa: F401  (the portal's throwaway test environment)
        from plasvalidate.jobs import _marked_genbank
        d = temp_dir(self)
        titled = export.titled_genbank(DEMO, "clone7", "clone7, PlasValidate 1.2 consensus, "
                                       "QC PASS.", "Made here.")
        (d / "clone7.annotations.gbk").write_text(titled)
        seq = str(next(SeqIO.parse(io.StringIO(titled), "genbank")).seq).upper()
        out = _marked_genbank(d / "clone7.final.fasta", seq, "clone7",
                              [{"plasmid_pos": 10, "kind": "SNP", "change": "A here"}])
        rec = next(SeqIO.parse(io.StringIO(out), "genbank"))
        self.assertEqual(rec.name, "clone7")
        self.assertEqual(rec.description, "clone7, PlasValidate 1.2 consensus, QC PASS; "
                                          "differences from the reference marked")
        self.assertEqual(rec.features[-1].type, "variation")

"""--references with the files labs actually have.

The lookup wanted exactly <barcode>.fasta/.fa/.fna: alias-named files (EPI2ME's convention),
.FASTA, .fa.gz and GenBank were all "no reference", and every sample then PASSed with no
reference check and no warning. A multi-record file used its longest record for every
barcode. A lower-case reference produced one fake SNP per lower-case base (6,361 on an exact
clone), N/IUPAC codes counted as variants, and a truncated assembly was reported "ok" as long
as it also had a real variant.

Run:  python -m unittest tests.test_wsb_references -v
"""

from __future__ import annotations

import gzip
import importlib.util
import random
import shutil
import tempfile
import unittest
from pathlib import Path

from validation_engine.steps import reorient as RO
from validation_engine.steps import variants as V

RND = random.Random(6361)
SEQ = "".join(RND.choice("ACGT") for _ in range(3000))


def _fasta(path: Path, *records: tuple[str, str]) -> Path:
    text = "".join(f">{name}\n{seq}\n" for name, seq in records)
    if path.name.lower().endswith(".gz"):
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path.write_text(text)
    return path


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.refs = self.tmp / "refs"
        self.refs.mkdir()


class TestFindReference(_Tmp):
    def test_alias_named_file(self):
        p = _fasta(self.refs / "sample_01.fasta", ("sample_01", SEQ))
        self.assertEqual(RO.find_reference(self.refs, "barcode01", alias="sample_01"), p)

    def test_alias_with_spaces_uses_the_sanitised_name(self):
        p = _fasta(self.refs / "my_clone.fa", ("x", SEQ))
        self.assertEqual(RO.find_reference(self.refs, "barcode01", alias="my clone"), p)

    def test_extension_case_and_gzip(self):
        a = _fasta(self.refs / "barcode01.FASTA", ("a", SEQ))
        b = _fasta(self.refs / "barcode02.fa.gz", ("b", SEQ))
        self.assertEqual(RO.find_reference(self.refs, "barcode01"), a)
        self.assertEqual(RO.find_reference(self.refs, "barcode02"), b)

    def test_unpadded_barcode_file_name(self):
        p = _fasta(self.refs / "barcode1.fasta", ("x", SEQ))
        self.assertEqual(RO.find_reference(self.refs, "barcode01"), p)

    def test_barcode_named_file_wins_over_alias_named(self):
        _fasta(self.refs / "sample_01.fasta", ("a", SEQ))
        p = _fasta(self.refs / "barcode01.fasta", ("b", SEQ))
        self.assertEqual(RO.find_reference(self.refs, "barcode01", alias="sample_01"), p)

    def test_macos_resource_forks_are_ignored(self):
        (self.refs / "._barcode01.fasta").write_bytes(b"\x00\x05\x16\x07junk")
        self.assertIsNone(RO.find_reference(self.refs, "barcode01"))

    def test_no_match(self):
        _fasta(self.refs / "barcode02.fasta", ("x", SEQ))
        self.assertIsNone(RO.find_reference(self.refs, "barcode01", alias="sample_01"))


class TestLoadReference(_Tmp):
    def test_lower_case_is_upper_cased(self):
        p = _fasta(self.tmp / "r.fasta", ("r", SEQ.lower()))
        self.assertEqual(RO.load_reference(p, "barcode01"), SEQ)

    def test_multi_record_file_picks_the_named_record(self):
        other = SEQ[::-1]
        p = _fasta(self.tmp / "all.fasta", ("sample_02", other + "ACGT" * 500), ("sample_01", SEQ))
        self.assertEqual(RO.load_reference(p, "barcode01", alias="sample_01"), SEQ)
        p2 = _fasta(self.tmp / "all2.fasta", ("barcode02", other), ("barcode01 my design", SEQ))
        self.assertEqual(RO.load_reference(p2, "barcode01"), SEQ)

    def test_multi_record_file_with_no_matching_record_is_an_error(self):
        p = _fasta(self.tmp / "all.fasta", ("x", SEQ), ("y", SEQ[::-1]))
        with self.assertRaisesRegex(RO.ReferenceError, "barcode01"):
            RO.load_reference(p, "barcode01", alias="sample_01")

    def test_gzipped_fasta(self):
        p = _fasta(self.tmp / "r.fasta.gz", ("r", SEQ))
        self.assertEqual(RO.load_reference(p, "barcode01"), SEQ)

    @unittest.skipUnless(importlib.util.find_spec("Bio"), "GenBank needs Biopython (the genbank extra)")
    def test_genbank(self):
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        p = self.tmp / "r.gb"
        rec = SeqRecord(Seq(SEQ.lower()), id="design1", name="design1",
                        annotations={"molecule_type": "DNA", "topology": "circular"})
        SeqIO.write([rec], p, "genbank")
        self.assertEqual(RO.load_reference(p, "barcode01"), SEQ)

    def test_pasted_sequence_with_numbers_and_spaces(self):
        lines = [f"{i + 1:>9} " + " ".join(SEQ[i:i + 60][j:j + 10] for j in range(0, 60, 10))
                 for i in range(0, len(SEQ), 60)]
        p = self.tmp / "pasted.fasta"
        p.write_text(">pasted\n" + "\n".join(lines) + "\n")
        self.assertEqual(RO.load_reference(p, "barcode01"), SEQ)

    def test_a_truncated_gzip_is_a_reference_error(self):
        # EOFError escaped the (ReferenceError, OSError) handlers, so every barcode errored
        # at reorient after a full assembly
        p = _fasta(self.tmp / "r.fasta.gz", ("r", SEQ))
        p.write_bytes(p.read_bytes()[:-12])
        with self.assertRaises(RO.ReferenceError):
            RO.load_reference(p, "barcode01")

    def test_a_corrupt_gzip_is_a_reference_error(self):
        p = _fasta(self.tmp / "r.fasta.gz", ("r", SEQ))
        raw = bytearray(p.read_bytes())
        raw[20:30] = b"\xff" * 10
        p.write_bytes(bytes(raw))
        with self.assertRaises(RO.ReferenceError):
            RO.load_reference(p, "barcode01")

    def test_a_broken_genbank_is_a_reference_error(self):
        p = self.tmp / "r.gb"
        p.write_text("LOCUS       x 20 bp DNA circular\nFEATURES             Location/Qualifiers\n"
                     "     CDS             join(5..\nORIGIN\n        1 acgtacgtac gtacgtacgt\n//\n")
        with self.assertRaises(RO.ReferenceError):
            RO.load_reference(p, "barcode01")

    def test_text_that_is_not_a_sequence_is_an_error(self):
        p = self.tmp / "notes.fasta"
        p.write_text(">x\nthis is my plasmid, see the attached map!\n")
        with self.assertRaises(RO.ReferenceError):
            RO.load_reference(p, "barcode01")


class TestVariantCalling(unittest.TestCase):
    def test_lower_case_reference_gives_no_fake_snps(self):
        variants, _ident, status = V.call_variants(SEQ, SEQ.lower().upper())
        self.assertEqual((variants, status), ([], "identical"))
        res_vs_lower = V.call_variants(SEQ.lower(), SEQ)
        self.assertEqual(res_vs_lower[2], "identical")

    def test_iupac_codes_in_the_reference_are_not_variants(self):
        code = "R" if SEQ[2000] in "AG" else "Y"          # a code that allows the real base
        ref = SEQ[:1000] + "N" * 5 + SEQ[1005:2000] + code + SEQ[2001:]
        variants, _ident, status = V.call_variants(SEQ, ref)
        self.assertEqual([v for v in variants if v.kind == "SNP"], [])

    def test_a_base_the_iupac_code_does_not_allow_is_a_variant(self):
        code = "Y" if SEQ[2000] in "AG" else "R"          # a code that excludes the real base
        ref = SEQ[:2000] + code + SEQ[2001:]
        variants, _ident, _status = V.call_variants(SEQ, ref)
        self.assertEqual([(v.pos, v.ref, v.kind) for v in variants], [(2001, code, "SNP")])

    def test_a_real_substitution_is_still_called(self):
        alt = {"A": "C", "C": "G", "G": "T", "T": "A"}[SEQ[1500]]
        asm = SEQ[:1500] + alt + SEQ[1501:]
        variants, _ident, status = V.call_variants(asm, SEQ)
        self.assertEqual([(v.pos, v.kind) for v in variants], [(1501, "SNP")])
        self.assertEqual(status, "ok")

    def test_a_truncation_with_a_variant_is_partial_not_ok(self):
        self.assertEqual(V._classify_variant_status(0.65, True, 1950, 3000, 0.5), "partial")
        self.assertEqual(V._classify_variant_status(0.65, False, 1950, 3000, 0.5), "partial")
        self.assertEqual(V._classify_variant_status(1.0, True, 3000, 3000, 0.5), "ok")
        self.assertEqual(V._classify_variant_status(1.0, False, 3000, 3000, 0.5), "identical")

    def test_a_called_insertion_is_ok_not_partial(self):
        # full coverage, the extra 200 bp is an insertion variant: the variants explain it
        self.assertEqual(V._classify_variant_status(1.0, True, 3200, 3000, 0.5), "ok")
        # unexplained extra length with no variant called is still flagged
        self.assertEqual(V._classify_variant_status(1.0, False, 3200, 3000, 0.5), "partial")


class TestMissingReferenceIsReported(_Tmp):
    def setUp(self):
        super().setUp()
        self.fin = self.tmp / "final"
        self.fin.mkdir()
        _fasta(self.fin / "barcode01.fasta", ("barcode01", SEQ))

    def test_variants_says_reference_not_found(self):
        _fasta(self.refs / "barcode02.fasta", ("x", SEQ))
        res = V.run(self.fin, self.tmp / "var", self.refs)
        self.assertEqual(res[0].status, "reference_not_found")

    def test_reorient_says_reference_not_found(self):
        _fasta(self.refs / "barcode02.fasta", ("x", SEQ))
        res = RO.run(self.fin, self.tmp / "ro", self.refs)
        self.assertEqual(res[0].status, "reference_not_found")

    def test_alias_named_reference_is_used_end_to_end(self):
        rotated = SEQ[700:] + SEQ[:700]
        _fasta(self.refs / "sample_01.fasta", ("sample_01", rotated.lower()))
        ro = RO.run(self.fin, self.tmp / "ro", self.refs, aliases={"barcode01": "sample_01"})
        self.assertEqual(ro[0].status, "ok")
        var = V.run(self.tmp / "ro", self.tmp / "var", self.refs,
                    aliases={"barcode01": "sample_01"})
        self.assertEqual((var[0].status, var[0].total), ("identical", 0))

    def test_an_unusable_reference_is_reported(self):
        (self.refs / "barcode01.fasta").write_text(">x\nsee attached map\n")
        res = V.run(self.fin, self.tmp / "var", self.refs)
        self.assertEqual(res[0].status, "reference_unusable")


class TestAliasReachesTheReferenceLookup(_Tmp):
    """run_barcode and auto hand each barcode's sample-sheet alias to reorient and variants."""

    def test_run_barcode_passes_the_alias(self):
        from contextlib import ExitStack
        from unittest import mock

        from validation_engine import pipeline
        try:
            from test_wsb_pipeline_wiring import FakeStages
        except ImportError:
            from tests.test_wsb_pipeline_wiring import FakeStages

        f = FakeStages()
        seen = {}

        def reorient_run(polish_dir, output_dir, references, **kw):
            seen["reorient"] = kw.get("aliases")
            return f.reorient_run(polish_dir, output_dir, references, **kw)

        def variants_run(final_dir, output_dir, references, **kw):
            seen["variants"] = kw.get("aliases")
            return f.variants_run(final_dir, output_dir, references, **kw)

        raw = self.tmp / "raw"
        raw.mkdir()
        with ExitStack() as stack:
            for p in f.patches():
                stack.enter_context(p)
            stack.enter_context(mock.patch.object(pipeline.reorient_step, "run", reorient_run))
            stack.enter_context(mock.patch.object(pipeline.variants_step, "run", variants_run))
            res = pipeline.run_barcode("barcode07", raw, self.tmp / "sub",
                                       pipeline.PipelineConfig(), references=self.refs,
                                       alias="sample_07")
        self.assertEqual(res.status, "ok")
        self.assertEqual(seen, {"reorient": {"barcode07": "sample_07"},
                                "variants": {"barcode07": "sample_07"}})

    def test_auto_puts_the_alias_in_each_task(self):
        import contextlib
        import io
        from unittest import mock

        from validation_engine import cli
        from validation_engine.pipeline import BarcodeResult

        (self.tmp / "in" / "barcode01").mkdir(parents=True)
        sheet = self.tmp / "sheet.csv"
        sheet.write_text("barcode,alias,approx_size\nbarcode01,sample_01,3000\n")
        tasks = []

        def fake_task(task):
            tasks.append(task)
            return BarcodeResult(task[0], task[2], produced=True, length=3000, circular=True)

        with mock.patch.object(cli.pipeline_mod, "_run_barcode_task", fake_task), \
                mock.patch.object(cli.pipeline_mod, "publish", lambda o: None), \
                mock.patch.object(cli.qc_mod, "run", lambda *a, **k: []), \
                contextlib.redirect_stdout(io.StringIO()):
            rc = cli.main(["auto", str(self.tmp / "in"), "-o", str(self.tmp / "out"),
                           "--no-progress", "--sample-sheet", str(sheet),
                           "--references", str(self.refs)])
        self.assertEqual(rc, 0)
        self.assertEqual(tasks[0][8], "sample_01")


class TestOriginSearchTimeout(unittest.TestCase):
    """A wedged origin search was killed at the Python child only: its blastn was left running
    (reparented) and pLannotate's temporary folder stayed behind."""

    def test_the_whole_process_tree_is_killed_and_its_temp_folder_removed(self):
        import subprocess
        from unittest import mock
        seen = {}

        class Hang:
            pid = 515151

            def __init__(self, cmd, **kw):
                seen["tmp"] = Path(kw["env"]["TMPDIR"])
                (seen["tmp"] / "plannotate-scratch").mkdir()
                self.waited = False

            def communicate(self, input=None, timeout=None):
                if not self.waited:
                    self.waited = True
                    raise subprocess.TimeoutExpired(cmd="python", timeout=timeout)
                return "", ""

        killed = []
        with mock.patch.object(RO.subprocess, "Popen", Hang), \
                mock.patch("validation_engine.steps.assemble._kill_proc_tree",
                           side_effect=killed.append):
            self.assertIsNone(RO._plannotate_origins(["ACGT" * 100]))
        self.assertEqual(killed, [515151])
        self.assertFalse(seen["tmp"].exists())


if __name__ == "__main__":
    unittest.main()

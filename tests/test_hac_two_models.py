"""hac reads are polished with Medaka's hac model, the one matched to their basecaller.

--bacteria gave hac reads the bacterial methylation model, which is trained and documented
with sup reads. Re-polishing all 384 hac benchmark drafts through this module: the bacterial
model reproduced 339 designs exactly, the hac model 343 (the bacterial model adds a base to
long C/G runs). Taking the bacterial model's call at Dam/Dcm sites as well reached 344, but
only through one GATC-repeat design (barcode50); without it that was worse than the hac model
alone, so it isn't done. sup reads, and --no-bacteria, are untouched.

Run:  python -m unittest tests.test_hac_two_models -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine.steps import polish as P


class TestWhichReads(unittest.TestCase):
    def _reads(self, header_tail):
        d = Path(tempfile.mkdtemp())
        p = d / "r.fastq"
        p.write_text(f"@a {header_tail}\nACGT\n+\nIIII\n" * 3)
        return p

    def test_hac_reads_are_recognised(self):
        self.assertTrue(P._reads_are_hac(self._reads(
            "RG:Z:fb58c531_dna_r10.4.1_e8.2_400bps_hac@v5.0.0")))
        self.assertTrue(P._reads_are_hac(self._reads(
            "basecall_model_version_id=dna_r10.4.1_e8.2_400bps_hac@v4.3.0")))

    def test_sup_and_unlabelled_reads_are_not(self):
        self.assertFalse(P._reads_are_hac(self._reads(
            "RG:Z:fb58c531_dna_r10.4.1_e8.2_400bps_sup@v5.0.0")))
        self.assertFalse(P._reads_are_hac(self._reads("runid=abc")))

    def test_missing_reads_are_not(self):
        self.assertFalse(P._reads_are_hac(Path(tempfile.mkdtemp()) / "none.fastq"))


class TestPolishBarcode(unittest.TestCase):
    """polish_barcode runs one Medaka pass, with the hac model for hac reads."""

    def _run(self, header_tail, bacteria=True, model="r1041_e82_400bps_sup_v5.0.0"):
        d = Path(tempfile.mkdtemp())
        draft = d / "bc.fasta"
        draft.write_text(">bc\nACGTACGT\n")
        reads = d / "bc.fastq"
        reads.write_text(f"@a {header_tail}\nACGT\n+\nIIII\n")
        calls = []

        def fake(barcode, draft_path, reads_path, out_dir, work_dir, **kw):
            calls.append((kw["model"], kw["bacteria"]))
            out = out_dir / f"{barcode}.fasta"
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(">bc\nACGTACGT\n")
            used = ("bacterial methylation (--bacteria)" if kw["bacteria"]
                    else "r1041_e82_400bps_hac_v5.0.0" if kw["model"] == "auto" else kw["model"])
            return out, 8, "ok", 0, "", used, 400

        with mock.patch.object(P, "_polish", side_effect=fake):
            res = P.polish_barcode("bc", draft, reads, d / "out", bacteria=bacteria, model=model)
        return res, calls

    def test_hac_reads_get_the_hac_model(self):
        res, calls = self._run("RG:Z:x_dna_r10.4.1_e8.2_400bps_hac@v5.0.0")
        self.assertEqual(calls, [("auto", False)])
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.model, "hac model, matched to the reads (r1041_e82_400bps_hac_v5.0.0)")

    def test_sup_reads_keep_the_bacterial_model(self):
        res, calls = self._run("RG:Z:x_dna_r10.4.1_e8.2_400bps_sup@v5.0.0")
        self.assertEqual(calls, [("r1041_e82_400bps_sup_v5.0.0", True)])
        self.assertEqual(res.model, "bacterial methylation (--bacteria)")

    def test_bacteria_off_is_left_as_asked(self):
        res, calls = self._run("RG:Z:x_dna_r10.4.1_e8.2_400bps_hac@v5.0.0", bacteria=False)
        self.assertEqual(calls, [("r1041_e82_400bps_sup_v5.0.0", False)])


class TestMethodsText(unittest.TestCase):
    def test_the_report_names_the_hac_model(self):
        from plasvalidate.report.generate_report import _methods
        m = _methods(cfg={}, asm_key="miniasm", asm_label="miniasm", n_attempted=4,
                     assembly_ran=True, polish={"status": "ok", "model": "hac model, matched "
                     "to the reads (r1041_e82_400bps_hac_v5.0.0)"},
                     reorient_status="origin", repolished=False, annotated=False,
                     has_reference=False, provenance=None)
        self.assertIn("Medaka's hac model, matched to the reads' basecaller", m["text"])
        self.assertNotIn("Dam and Dcm", m["text"])


if __name__ == "__main__":
    unittest.main()

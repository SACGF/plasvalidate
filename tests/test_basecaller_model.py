"""--basecaller-model, and a --medaka-model that is used (1.3.1, I3b).

--medaka-model was silently ignored under the default --bacteria, and reads whose headers
don't name their basecaller were polished with the bacterial model whatever made them. Now a
--medaka-model given polishes every barcode in one pass (no hac hybrid), and
--basecaller-model picks Medaka's model from the basecaller named:

| --medaka-model | --basecaller-model | bacteria on (default) | --no-bacteria |
| not given | not given | as 1.3.0 | as 1.3.0 |
| given X | any | X, one pass | X |
| not given | sup the bacterial model suits | bacterial model, named | NAME:consensus |
| not given | hac it suits | NAME:consensus, then the bacterial pass | NAME:consensus |
| not given | one it doesn't suit | NAME:consensus, one pass | NAME:consensus |

Run:  python -m unittest tests.test_basecaller_model -v
"""

from __future__ import annotations

import contextlib
import io
import shutil
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

from validation_engine import cli, medaka_models as M, pipeline
from validation_engine.config import PipelineConfig
from validation_engine.qc import QCRecord, evaluate
from validation_engine.steps import polish as P

from tests.test_medaka_models import HAC, SUP, fake_catalogue
from tests.test_wsb_pipeline_wiring import FakeStages

R9 = "dna_r9.4.1_e8_hac@v3.3"
BACT = "r1041_e82_400bps_bacterial_methylation"


class _Cat(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.cat = fake_catalogue(self.tmp)
        patch = mock.patch.object(M, "catalogue", lambda medaka_cmd="medaka_consensus": self.cat)
        patch.start()
        self.addCleanup(patch.stop)


class PlanTest(_Cat):
    def test_each_row(self):
        self.assertEqual(M.basecaller_plan(SUP, True, self.cat), M.Plan(
            BACT, False, False, f"bacterial methylation, for the basecaller model given ({SUP})"))
        self.assertEqual(M.basecaller_plan(HAC, True, self.cat), M.Plan(
            f"{HAC}:consensus", False, True,
            f"hac model, matched to the basecaller model given ({HAC}:consensus)"))
        self.assertEqual(M.basecaller_plan(R9, True, self.cat).model, f"{R9}:consensus")
        self.assertFalse(M.basecaller_plan(R9, True, self.cat).hybrid)
        for name in (SUP, HAC, R9):
            plan = M.basecaller_plan(name, False, self.cat)
            self.assertEqual((plan.model, plan.hybrid), (f"{name}:consensus", False))

    def test_an_unknown_name_names_the_closest(self):
        why = M.unknown_basecaller(self.cat, "dna_r10.4.1_e8.2_400bps_sup@v4.3")
        self.assertIn("is not a basecaller model Medaka knows; the closest are "
                      f"{SUP}", why)
        self.assertIsNone(M.unknown_basecaller(self.cat, SUP))


class PolishBarcodeTest(_Cat):
    """polish_barcode with Medaka's pass faked: which model each pass gets."""

    def _run(self, *, basecaller="", bacteria=True, headers_hac=False, hac_hybrid=True):
        draft = self.tmp / "d" / "bc.fasta"
        draft.parent.mkdir(exist_ok=True)
        draft.write_text(">bc\nACGT\n")
        reads = self.tmp / "reads.fastq"
        rg = f"\tRG:Z:x_{HAC}" if headers_hac else ""
        reads.write_text(f"@r1{rg}\nACGT\n+\nIIII\n")
        calls, hybrid = [], []

        def fake_polish(barcode, draft_path, reads_path, out_dir, work_dir, **kw):
            calls.append(kw)
            out = Path(out_dir) / f"{barcode}.fasta"
            out.write_text(">bc\nACGT\n")
            return out, 4, "ok", 0, "", kw["model"] or "auto", 0

        def fake_hybrid(barcode, draft_path, reads_path, out_dir, output, polisher, length,
                        note, **kw):
            hybrid.append(polisher)
            return f"{polisher}; hybrid", length, note

        with mock.patch.object(P, "_polish", fake_polish), \
                mock.patch.object(P, "_hac_strand_hybrid", fake_hybrid):
            res = P.polish_barcode("bc", draft, reads, self.tmp / "out", model="X",
                                   bacteria=bacteria, hac_hybrid=hac_hybrid,
                                   basecaller=basecaller)
        return calls, hybrid, res

    def test_without_a_basecaller_the_path_is_1_3_0s(self):
        calls, hybrid, res = self._run()
        self.assertEqual((calls[0]["model"], calls[0]["bacteria"]), ("X", True))
        self.assertNotIn("offline", calls[0])
        self.assertEqual(hybrid, [])
        calls, hybrid, res = self._run(headers_hac=True)
        self.assertEqual((calls[0]["model"], calls[0]["bacteria"]), ("auto", False))
        self.assertEqual(hybrid, ["hac model, matched to the reads (auto)"])

    def test_a_sup_basecaller_gets_the_bacterial_model_named(self):
        calls, hybrid, res = self._run(basecaller=SUP)
        self.assertEqual((calls[0]["model"], calls[0]["bacteria"]), (BACT, False))
        self.assertEqual(hybrid, [])
        self.assertEqual(res.model, f"bacterial methylation, for the basecaller model given ({SUP})")

    def test_a_hac_basecaller_gets_its_model_then_the_bacterial_pass(self):
        # the headers say sup; the flag wins
        calls, hybrid, res = self._run(basecaller=HAC)
        self.assertEqual((calls[0]["model"], calls[0]["bacteria"]), (f"{HAC}:consensus", False))
        self.assertEqual(hybrid, [f"hac model, matched to the basecaller model given "
                                  f"({HAC}:consensus)"])
        calls, hybrid, res = self._run(basecaller=HAC, hac_hybrid=False)
        self.assertEqual(hybrid, [])

    def test_an_unsupported_basecaller_uses_its_own_model_in_one_pass(self):
        calls, hybrid, res = self._run(basecaller=R9)
        self.assertEqual((calls[0]["model"], calls[0]["bacteria"]), (f"{R9}:consensus", False))
        self.assertEqual(hybrid, [])

    def test_no_bacteria_uses_the_basecallers_model(self):
        calls, hybrid, res = self._run(basecaller=SUP, bacteria=False)
        self.assertEqual(calls[0]["model"], f"{SUP}:consensus")


class _Recording(FakeStages):
    def polish_run(self, drafts_dir, reads_dir, output_dir, **kw):
        self.polish_kwargs = getattr(self, "polish_kwargs", []) + [kw]
        return super().polish_run(drafts_dir, reads_dir, output_dir, **kw)


def _config(*argv):
    return PipelineConfig.from_args(cli.build_parser().parse_args(["auto", "r", "-o", "o",
                                                                    *argv]))


class PipelineCallTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def _kwargs(self, config):
        fakes = _Recording()
        raw = self.tmp / "raw"
        raw.mkdir(exist_ok=True)
        with ExitStack() as stack:
            for p in fakes.patches():
                stack.enter_context(p)
            res = pipeline.run_barcode("barcode07", raw, self.tmp / "sub", config)
        self.assertNotEqual(res.status, "error", res.error)
        kw = fakes.polish_kwargs[0]
        return {k: kw[k] for k in ("model", "bacteria", "hac_hybrid", "basecaller", "offline")}

    def test_the_default_path_gets_1_3_0s_arguments(self):
        self.assertEqual(self._kwargs(_config()), {
            "model": "r1041_e82_400bps_sup_v5.0.0", "bacteria": True, "hac_hybrid": True,
            "basecaller": "", "offline": False})

    def test_a_model_given_turns_the_bacterial_model_and_the_hybrid_off(self):
        self.assertEqual(self._kwargs(_config("--medaka-model", "r1041_e82_400bps_sup_v5.0.0",
                                              "--basecaller-model", SUP)), {
            "model": "r1041_e82_400bps_sup_v5.0.0", "bacteria": False, "hac_hybrid": False,
            "basecaller": "", "offline": False})

    def test_the_basecaller_reaches_the_polish(self):
        self.assertEqual(self._kwargs(_config("--basecaller-model", HAC))["basecaller"], HAC)


class CliTest(_Cat):
    def _auto(self, *extra):
        (self.tmp / "in" / "barcode01").mkdir(parents=True)
        out = io.StringIO()
        with mock.patch.object(cli.pipeline_mod, "_run_barcode_task",
                               side_effect=AssertionError("ran")), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            rc = cli.main(["auto", str(self.tmp / "in"), "-o", str(self.tmp / "out"),
                           "--no-progress", *extra])
        return rc, out.getvalue()

    def test_an_unknown_basecaller_stops_at_once(self):
        rc, text = self._auto("--basecaller-model", "dna_r10.4.1_e8.2_400bps_sup@v4.3")
        self.assertEqual(rc, 1)
        self.assertIn("error: --basecaller-model 'dna_r10.4.1_e8.2_400bps_sup@v4.3' is not a "
                      "basecaller model Medaka knows; the closest are", text)
        self.assertFalse((self.tmp / "out").exists())


class QcWarnTest(unittest.TestCase):
    def _warns(self, label):
        rec = QCRecord(barcode="bc", assembled=True, circular=True, length=5000,
                       polish_model=label)
        evaluate(rec)
        return [r for r in rec.reasons if "don't name their basecaller model" in r]

    def test_the_headers_warning_goes_once_the_model_is_given(self):
        self.assertEqual(len(self._warns(f"bacterial methylation ({BACT})")), 1)
        self.assertEqual(self._warns(f"bacterial methylation, for the basecaller model given "
                                     f"({SUP})"), [])


if __name__ == "__main__":
    unittest.main()

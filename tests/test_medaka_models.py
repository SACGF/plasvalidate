"""Medaka's models before an offline run, and --offline (1.3.1, C2b).

A model the reads needed that wasn't installed made Medaka try to download it: with no
network the polish failed (a FAIL whose reason said to run the sample again), and behind a
firewall that drops packets it could hang, the download having no timeout. Now
``validation-engine models fetch`` installs the models a run can need, ``check`` lists them,
and ``--offline`` stops the run at the start naming the model and the barcodes; a resumed run
or a portal job errors the barcode instead of failing the polish. Medaka is faked here.

Run:  python -m unittest tests.test_medaka_models -v
"""

from __future__ import annotations

import contextlib
import io
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import cli, medaka_models as M, pipeline
from validation_engine.config import PipelineConfig
from validation_engine.pipeline import BarcodeResult
from validation_engine.steps import polish as P

HAC = "dna_r10.4.1_e8.2_400bps_hac@v4.2.0"
SUP = "dna_r10.4.1_e8.2_400bps_sup@v4.3.0"


def fake_catalogue(store: Path) -> M.Catalogue:
    return M.Catalogue(
        known=("r1041_e82_400bps_bacterial_methylation", "r1041_e82_400bps_sup_v5.0.0",
               "r1041_e82_400bps_sup_v5.2.0", "r1041_e82_400bps_hac_v4.2.0",
               "r1041_e82_400bps_hac_v5.0.0", "r1041_e82_400bps_sup_v4.3.0",
               "r941_min_hac_g507", "r1041_e82_400bps_sup_variant_v5.0.0"),
        basecallers={HAC: "r1041_e82_400bps_hac_v4.2.0",
                     "dna_r10.4.1_e8.2_400bps_hac@v5.0.0": "r1041_e82_400bps_hac_v5.0.0",
                     SUP: "r1041_e82_400bps_sup_v4.3.0",
                     "dna_r9.4.1_e8_hac@v3.3": "r941_min_hac_g507"},
        bacterial="r1041_e82_400bps_bacterial_methylation",
        bacterial_compatible=("r1041_e82_400bps_hac_v4.2.0", "r1041_e82_400bps_sup_v4.3.0",
                              "r1041_e82_400bps_hac_v5.0.0"),
        default_consensus="r1041_e82_400bps_sup_v5.2.0",
        stores=(str(store),))


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.store = self.tmp / "store"
        self.store.mkdir()
        self.cat = fake_catalogue(self.store)
        patch = mock.patch.object(M, "catalogue", lambda medaka_cmd="medaka_consensus": self.cat)
        patch.start()
        self.addCleanup(patch.stop)

    def install(self, *names):
        for n in names:
            (self.store / f"{n}{M.MODEL_SUFFIX}").write_bytes(b"model")

    def reads(self, bc: str, model: str | None) -> Path:
        d = self.tmp / "in" / bc
        d.mkdir(parents=True, exist_ok=True)
        rg = f"\tRG:Z:abc_{model}" if model else ""
        (d / "reads.fastq").write_text("".join(f"@r{i}{rg}\nACGT\n+\nIIII\n" for i in range(5)))
        return d


class ModelSetTest(_Tmp):
    def test_the_default_set_comes_from_the_tables(self):
        self.assertEqual(M.model_set(self.cat), [
            "r1041_e82_400bps_bacterial_methylation", "r1041_e82_400bps_sup_v5.0.0",
            "r1041_e82_400bps_sup_v5.2.0", "r1041_e82_400bps_hac_v4.2.0",
            "r1041_e82_400bps_hac_v5.0.0", "r941_min_hac_g507"])

    def test_all_is_every_consensus_model(self):
        got = M.model_set(self.cat, "all")
        self.assertIn("r1041_e82_400bps_sup_v4.3.0", got)
        self.assertNotIn("r1041_e82_400bps_sup_variant_v5.0.0", got)

    def test_installed_and_the_basecaller_form(self):
        self.install("r1041_e82_400bps_hac_v4.2.0")
        self.assertIsNotNone(M.installed(self.cat, "r1041_e82_400bps_hac_v4.2.0"))
        self.assertIsNone(M.installed(self.cat, "r1041_e82_400bps_sup_v5.0.0"))
        self.assertEqual(M.consensus_model(self.cat, f"{HAC}:consensus"),
                         "r1041_e82_400bps_hac_v4.2.0")


class ModelsCommandTest(_Tmp):
    def _main(self, *argv):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            rc = cli.main(["models", *argv])
        return rc, out.getvalue()

    def test_check_exits_1_when_any_is_missing(self):
        self.install(*M.model_set(self.cat)[:-1])
        rc, text = self._main("check")
        self.assertEqual(rc, 1)
        self.assertIn("missing    r941_min_hac_g507", text)
        self.assertIn("5 of 6 installed", text)
        self.install("r941_min_hac_g507")
        self.assertEqual(self._main("check")[0], 0)

    def test_fetch_from_a_folder_copies_and_refuses_a_file_that_doesnt_open(self):
        src = self.tmp / "other_install"
        src.mkdir()
        good, bad = "r1041_e82_400bps_hac_v4.2.0", "r941_min_hac_g507"
        (src / f"{good}{M.MODEL_SUFFIX}").write_bytes(b"a model")
        (src / f"{bad}{M.MODEL_SUFFIX}").write_bytes(b"not a model")
        self.install(*[n for n in M.model_set(self.cat) if n not in (good, bad)])

        def opens(script, *args, timeout=0):
            assert script == M._CHECK_FILE
            return {"ok": True} if good in args[0] else {"error": "BadGzipFile: no"}

        with mock.patch.object(M, "_run", opens):
            rc, text = self._main("fetch", "--from", str(src))
        self.assertEqual(rc, 1)
        self.assertIn(f"copied     {good}", text)
        self.assertIn(f"failed     {bad}  {bad}{M.MODEL_SUFFIX} doesn't open as a Medaka model "
                      "(BadGzipFile: no)", text)
        self.assertTrue((self.store / f"{good}{M.MODEL_SUFFIX}").is_file())
        self.assertFalse((self.store / f"{bad}{M.MODEL_SUFFIX}").exists())
        self.assertIn("installed  r1041_e82_400bps_bacterial_methylation", text)

    def test_fetch_downloads_with_a_timeout(self):
        self.install(*M.model_set(self.cat)[1:])
        seen = {}

        def download(script, *args, timeout=0):
            seen["script"], seen["args"] = script, args
            return {"r1041_e82_400bps_bacterial_methylation": {"path": "/x/bact.tar.gz"}}

        with mock.patch.object(M, "_run", download):
            rc, text = self._main("fetch")
        self.assertEqual(rc, 0, text)
        self.assertIn("socket.setdefaulttimeout", seen["script"])
        self.assertEqual(seen["args"][1], str(M.DOWNLOAD_TIMEOUT))
        self.assertIn("downloaded r1041_e82_400bps_bacterial_methylation  /x/bact.tar.gz", text)


class NeedsTest(_Tmp):
    def test_what_each_barcodes_reads_need(self):
        samples = {"barcode01": self.reads("barcode01", "dna_r10.4.1_e8.2_400bps_sup@v5.0.0"),
                   "barcode02": self.reads("barcode02", HAC)}
        with mock.patch.object(M, "reads_models",
                               lambda s: {bc: "r1041_e82_400bps_hac_v4.2.0" for bc in s}):
            needs = M.models_for_reads(samples, bacteria=True, model_arg=None, cat=self.cat)
            self.assertEqual(needs, {
                "barcode01": ["r1041_e82_400bps_bacterial_methylation"],
                "barcode02": ["r1041_e82_400bps_hac_v4.2.0",
                              "r1041_e82_400bps_bacterial_methylation"]})
            no_hybrid = M.models_for_reads(samples, bacteria=True, model_arg=None,
                                           hac_hybrid=False, cat=self.cat)
            self.assertEqual(no_hybrid["barcode02"], ["r1041_e82_400bps_hac_v4.2.0"])
        self.assertEqual(M.models_for_reads(samples, bacteria=False,
                                            model_arg="r1041_e82_400bps_sup_v5.0.0",
                                            cat=self.cat)["barcode02"],
                         ["r1041_e82_400bps_sup_v5.0.0"])
        # unknown reads, Medaka choosing: its default
        with mock.patch.object(M, "reads_models", lambda s: {bc: None for bc in s}):
            self.assertEqual(M.models_for_reads(samples, bacteria=False, model_arg="auto",
                                                cat=self.cat)["barcode01"],
                             ["r1041_e82_400bps_sup_v5.2.0"])
        # the basecaller given: known without reading
        self.assertEqual(M.models_for_reads(samples, bacteria=True, model_arg=None,
                                            basecaller=HAC, cat=self.cat)["barcode01"],
                         ["r1041_e82_400bps_hac_v4.2.0", "r1041_e82_400bps_bacterial_methylation"])


class PreflightTest(_Tmp):
    def _auto(self, *extra):
        def fake_task(task):
            self.tasks.append(task)
            return BarcodeResult(task[0], task[2], produced=True, length=4000, circular=True)

        self.tasks = []
        out = io.StringIO()
        with mock.patch.object(cli.pipeline_mod, "_run_barcode_task", fake_task), \
                mock.patch.object(cli.pipeline_mod, "publish", lambda o: None), \
                mock.patch.object(cli.qc_mod, "run", lambda run, sample_sheet=None: []), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            rc = cli.main(["auto", str(self.tmp / "in"), "-o", str(self.tmp / "out"),
                           "--no-progress", *extra])
        return rc, out.getvalue()

    def test_offline_stops_before_the_run_naming_the_model_and_the_barcodes(self):
        for i in range(1, 7):
            self.reads(f"barcode{i:02d}", HAC if i > 1 else SUP)
        self.install("r1041_e82_400bps_bacterial_methylation")
        with mock.patch.object(M, "reads_models",
                               lambda s: {bc: "r1041_e82_400bps_hac_v4.2.0" for bc in s}):
            rc, text = self._auto("--offline")
        self.assertEqual(rc, 1)
        self.assertEqual(self.tasks, [])
        self.assertFalse((self.tmp / "out").exists())
        self.assertIn("error: --offline: 1 Medaka model the reads need isn't installed, and an "
                      "offline run can't download it:\n"
                      "  r1041_e82_400bps_hac_v4.2.0  (barcode02, barcode03 and 3 more)\n"
                      "Install it where there is a network with 'validation-engine models fetch "
                      "--model NAME', or copy it with 'validation-engine models fetch --from "
                      "DIR'.", text)

    def test_offline_with_every_model_installed_runs(self):
        self.reads("barcode01", SUP)
        self.install("r1041_e82_400bps_bacterial_methylation")
        rc, text = self._auto("--offline")
        self.assertEqual(rc, 0, text)
        self.assertTrue(self.tasks[0][3].offline)

    def test_without_offline_no_catalogue_is_asked(self):
        self.reads("barcode01", SUP)
        with mock.patch.object(M, "catalogue", side_effect=AssertionError("asked")), \
                mock.patch.object(M, "_run", side_effect=AssertionError("subprocess")):
            rc, text = self._auto()
        self.assertEqual(rc, 0, text)
        self.assertFalse(self.tasks[0][3].offline)


class BackstopTest(_Tmp):
    """A resumed run or a portal job: the polish itself errors the barcode."""

    def _draft(self):
        draft = self.tmp / "refine" / "bc.fasta"
        draft.parent.mkdir()
        draft.write_text(">bc\nACGTACGTACGT\n")
        reads = self.tmp / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")
        return draft, reads

    def test_a_missing_model_raises_not_polish_failed(self):
        draft, reads = self._draft()
        with mock.patch.object(P, "_direct_tools", side_effect=AssertionError("Medaka ran")):
            with self.assertRaisesRegex(M.ModelMissing,
                                        "^Medaka model r1041_e82_400bps_bacterial_methylation "
                                        "isn't installed, and this run is offline$"):
                P.polish_barcode("bc", draft, reads, self.tmp / "out", bacteria=True,
                                 offline=True)

    def test_the_portal_says_server(self):
        draft, reads = self._draft()
        with mock.patch.object(P, "OFFLINE_WHERE", "server"):
            with self.assertRaisesRegex(M.ModelMissing, "this server is offline"):
                P.polish_barcode("bc", draft, reads, self.tmp / "out", bacteria=True,
                                 offline=True)

    def test_the_barcode_errors(self):
        from tests.test_wsb_pipeline_wiring import FakeStages
        from contextlib import ExitStack

        def missing(*a, **k):
            raise M.ModelMissing("Medaka model X isn't installed, and this run is offline")

        raw = self.tmp / "raw"
        raw.mkdir()
        with ExitStack() as stack:
            for p in FakeStages().patches():
                stack.enter_context(p)
            stack.enter_context(mock.patch.object(pipeline.polish_step, "run", missing))
            res = pipeline.run_barcode("barcode07", raw, self.tmp / "sub",
                                       PipelineConfig(offline=True))
        self.assertEqual(res.status, "error")
        self.assertIn("isn't installed, and this run is offline", res.error)

    def test_offline_off_asks_nothing(self):
        draft, reads = self._draft()
        with mock.patch.object(M, "catalogue", side_effect=AssertionError("asked")), \
                mock.patch.object(P, "_direct_tools", lambda cmd: None), \
                mock.patch.object(P, "_polish_wrapper", lambda *a, **k: (1, "boom", "x")):
            res = P.polish_barcode("bc", draft, reads, self.tmp / "out", bacteria=True)
        self.assertEqual(res.status, "polish_failed")


if __name__ == "__main__":
    unittest.main()

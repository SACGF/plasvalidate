"""Every way a Medaka polish can fail ends as a failure QC reports, with its cause.

When the bacterial-model pass of the hac strand hybrid failed (the GPU out of memory, say) it
was dropped with a log line, and the sample could PASS on the hac model alone, which miscalls
some methylated GATC sites (1.0 re-scan P1). The other paths were audited the same way. A
failed polish delivers the un-polished draft and FAILs; where a polished sequence is still
delivered (the hybrid's hac pass alone, or the first polish when the re-polish after rotation
fails) the sample WARNs; and the command line lists both at the end of the run. Anything that
stopped Medaka from running at all (its Python gone, the wrapper not on PATH, the portal's
Medaka host raising) errored the whole barcode; it is now a failed polish with its cause.

The paths through Medaka itself are tested with the fake medaka of test_wsc_medaka_direct
(one process per polish) and test_medaka_helper (the helper, and the portal's host); the rest
are here.

Run:  python -m unittest tests.test_polish_failure_paths -v
"""

from __future__ import annotations

import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import cli, qc
from validation_engine.steps import polish as P

GPU = "Medaka exit 1: torch.OutOfMemoryError: CUDA out of memory. Tried to allocate 2.00 GiB"
HAC_READS = "@r1 RG:Z:x_dna_r10.4.1_e8.2_400bps_hac@v4.3.0\nACGT\n+\nIIII\n"


class _Draft(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.draft = self.tmp / "bc.fasta"
        self.draft.write_text(">bc\n" + "ACGT" * 700 + "\n")
        self.reads = self.tmp / "bc.fastq"
        self.reads.write_text(HAC_READS)

    def _polish(self, fake, **kw):
        kw.setdefault("bacteria", True)
        kw.setdefault("hac_hybrid", True)
        with mock.patch.object(P, "_polish", fake):
            return P.polish_barcode("bc", self.draft, self.reads, self.tmp / "out", **kw)


def _passes(bacterial=None, hac=None):
    """A fake _polish: each pass copies the draft, unless *hac* or *bacterial* says how that
    pass fails (a 5-tuple of _polish's status and note, or an exception to raise)."""
    def fake(barcode, draft_path, reads_path, out_dir, work_dir, **kw):
        how = bacterial if out_dir.name == "_bacterial" else hac
        if isinstance(how, Exception):
            raise how
        if how is not None:
            return draft_path, 2800, "polish_failed", 0, how, kw.get("model"), 0
        out = out_dir / f"{barcode}.fasta"
        out.write_text(Path(draft_path).read_text())
        return out, 2800, "ok", 0, "", "auto", 0
    return fake


class TestTheHacStrandHybrid(_Draft):
    def test_a_failed_bacterial_pass_is_said(self):
        res = self._polish(_passes(bacterial=GPU))
        self.assertEqual(res.status, "ok")                      # the hac polish is delivered
        self.assertEqual(res.note, f"bacterial-model pass failed ({GPU}); hac model only")
        self.assertEqual(res.model, "hac model, matched to the reads (auto); hac model only")

    def test_a_bacterial_pass_that_raises_is_said(self):
        res = self._polish(_passes(bacterial=OSError("No space left on device")))
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.note, "bacterial-model pass failed (OSError: No space left on "
                                   "device); hac model only")

    def test_combining_the_two_that_fails_is_said(self):
        with mock.patch("validation_engine.steps.strand_hybrid.combine",
                        side_effect=ValueError("no reads")):
            res = self._polish(_passes())
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.note, "bacterial-model pass failed (combining the two polishes: "
                                   "ValueError: no reads); hac model only")
        # the hac polish stands, not a half-written combination
        self.assertEqual((self.tmp / "out" / "bc.fasta").read_text(), self.draft.read_text())

    def test_a_failed_hac_pass_fails_the_polish(self):
        res = self._polish(_passes(hac=GPU, bacterial=AssertionError("must not run")))
        self.assertEqual((res.status, res.note), ("polish_failed", GPU))

    def test_a_good_hybrid_has_no_failure_note(self):
        with mock.patch("validation_engine.steps.strand_hybrid.combine",
                        return_value=("ACGT" * 700, {"switched": 0, "blocks": 0})):
            res = self._polish(_passes())
        self.assertNotIn("failed", res.note)
        self.assertIn("strand rule", res.model)


class TestMedakaCannotRun(_Draft):
    """What stopped Medaka from running at all errored the whole barcode, so it never reached
    the polish summary, QC's polish reason or the list at the end of the run."""

    def _real(self, raises, **kw):
        with mock.patch.object(P, "_direct_tools", return_value=None), \
                mock.patch.object(P, "_polish_wrapper", side_effect=raises):
            return P.polish_barcode("bc", self.draft, self.reads, self.tmp / "out", **kw)

    def test_the_wrapper_not_on_path(self):
        res = self._real(RuntimeError("'medaka_consensus' not found on PATH"))
        self.assertEqual((res.status, res.polished_length), ("polish_failed", 2800))
        self.assertEqual(res.note, "Medaka could not run: RuntimeError: 'medaka_consensus' "
                                   "not found on PATH")
        delivered = (self.tmp / "out" / "bc.fasta").read_text().split("\n", 1)[1]
        self.assertEqual(delivered.replace("\n", ""), "ACGT" * 700)   # the draft

    def test_an_os_error(self):
        res = self._real(OSError("No space left on device"))
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("OSError: No space left on device", res.note)

    def test_in_the_hybrids_second_pass(self):
        def wrapper(barcode, draft_path, reads_path, out_dir, work_dir, **kw):
            if out_dir.name == "_bacterial":
                raise RuntimeError("the Medaka helper's Python is gone")
            work_dir.mkdir(parents=True, exist_ok=True)
            (work_dir / "consensus.fasta").write_text(Path(draft_path).read_text())
            return 0, "", kw["polisher"]
        res = self._real(wrapper, bacteria=True, hac_hybrid=True)
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.note, "bacterial-model pass failed (Medaka could not run: "
                                   "RuntimeError: the Medaka helper's Python is gone); hac "
                                   "model only")


def _qc(rec):
    qc.evaluate(rec, qc.QCThresholds())
    return rec


class TestQc(unittest.TestCase):
    def test_a_failed_bacterial_pass_warns(self):
        rec = _qc(qc.QCRecord(barcode="bc", assembled=True, length=5000, circular=True,
                              polish_note=f"bacterial-model pass failed ({GPU}); hac model "
                                          f"only"))
        self.assertEqual(rec.verdict, "WARN")
        reason, = [r for r in rec.reasons if "bacterial-model pass" in r]
        self.assertIn("hac model alone", reason)
        self.assertIn("CUDA_VISIBLE_DEVICES", reason)            # the GPU ran out of memory

    def test_a_failed_repolish_warns(self):
        from tests.test_qc_reasons import _assembled_run, _write
        for status in ("polish_failed", "failed"):
            d = _assembled_run()
            _write(d / "10b_polish" / "polish_summary.tsv",
                   "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n"
                   f"barcode01\t6361\t0\t{status}\t{GPU}\n")
            rec = qc.run(d)[0]
            reason, = [r for r in rec.reasons if r.startswith("the re-polish after rotation")]
            self.assertIn(GPU, reason)
            self.assertIn("first polish", reason)
            self.assertIn("CUDA_VISIBLE_DEVICES", reason)
            self.assertNotEqual(rec.verdict, "PASS")
            self.assertFalse(rec.polish_failed)          # the delivered sequence is polished

    def test_a_failed_bacterial_pass_in_the_repolish_warns(self):
        from tests.test_qc_reasons import _assembled_run, _write
        d = _assembled_run()
        _write(d / "10b_polish" / "polish_summary.tsv",
               "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n"
               "barcode01\t6361\t0\tok\tbacterial-model pass failed (Medaka exit 3: x); hac "
               "model only\n")
        rec = qc.run(d)[0]
        self.assertIn("the re-polish's bacterial-model pass failed (Medaka exit 3: x), so the "
                      "sequence is polished with the hac model alone, which miscalls some "
                      "methylated GATC sites", rec.reasons)

    def test_a_good_repolish_says_nothing(self):
        from tests.test_qc_reasons import _assembled_run, _write
        d = _assembled_run()
        _write(d / "10b_polish" / "polish_summary.tsv",
               "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n"
               "barcode01\t6361\t0\tok\t\n")
        rec = qc.run(d)[0]
        self.assertFalse(any("polish" in r for r in rec.reasons), rec.reasons)


class TestTheReport(unittest.TestCase):
    def _row(self, stage, status, note):
        from plasvalidate.report import generate_report as gr
        from tests.test_qc_reasons import _assembled_run, _write
        d = _assembled_run()
        _write(d / stage / "polish_summary.tsv",
               "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n"
               f"barcode01\t6361\t0\t{status}\t{note}\n")
        data = gr.extract(d, "barcode01")
        return next(i for i in data["checks"]["items"] if i[0] == "Consensus polished")

    def test_a_failed_bacterial_pass_is_amber(self):
        row = self._row("09_polish", "ok", f"bacterial-model pass failed ({GPU}); hac model "
                                           f"only")
        self.assertEqual(row[2], "warn")
        self.assertIn("bacterial-model pass failed", row[1])

    def test_a_failed_repolish_is_amber(self):
        row = self._row("10b_polish", "polish_failed", GPU)
        self.assertEqual(row[2], "warn")
        self.assertIn("re-polish after rotation failed", row[1])


class TestCommandLine(unittest.TestCase):
    def _run_dir(self, first, again=()):
        d = Path(tempfile.mkdtemp())
        head = "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n"
        for stage, rows in (("09_polish", first), ("10b_polish", again)):
            if rows:
                (d / stage).mkdir()
                (d / stage / "polish_summary.tsv").write_text(head + "".join(rows))
        return d

    def _report(self, d):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            n = cli._report_polish_failures(d)
        return n, buf.getvalue()

    def test_a_failed_bacterial_pass_and_repolish_are_listed(self):
        d = self._run_dir(["bc01\t5000\t0\tok\t\n",
                           f"bc02\t5000\t0\tok\tbacterial-model pass failed ({GPU}); hac model "
                           f"only\n"],
                          [f"bc03\t5000\t0\tpolish_failed\t{GPU}\n",
                           "bc04\t5000\t0\tok\tbacterial-model pass failed (x); hac model "
                           "only\n", "bc05\t5000\t0\tok\t\n"])
        n, out = self._report(d)
        self.assertEqual(n, 3)
        self.assertIn("MEDAKA FAILED PART OF THE POLISH FOR 3 SAMPLE(S)", out)
        self.assertNotIn("MEDAKA POLISHING FAILED", out)
        self.assertIn("bc02: bacterial-model pass failed", out)
        self.assertIn(f"bc03: re-polish after rotation failed ({GPU[:40]}", out)
        self.assertIn("bc04: re-polish: bacterial-model pass failed (x)", out)
        self.assertIn("CUDA_VISIBLE_DEVICES", out)

    def test_the_list_is_not_hidden_by_an_errored_barcode(self):
        from tests.test_wsb_auto_exit import TestAutoExitStatus
        case = TestAutoExitStatus()
        case.setUp()
        self.addCleanup(case.doCleanups)
        failures = [("barcode01", GPU)]
        with mock.patch.object(cli, "_polish_failures", return_value=failures):
            rc, text = case._auto({"barcode02"})
        self.assertEqual(rc, 1)
        self.assertIn("MEDAKA POLISHING FAILED FOR 1 SAMPLE(S)", text)
        self.assertIn("barcode02", text.splitlines()[-1])        # the error is still last

    def test_a_run_whose_polish_failed_exits_2(self):
        from tests.test_wsb_auto_exit import TestAutoExitStatus
        case = TestAutoExitStatus()
        case.setUp()
        self.addCleanup(case.doCleanups)
        with mock.patch.object(cli, "_polish_failures", return_value=[("barcode01", GPU)]):
            rc, text = case._auto(set())
        self.assertEqual(rc, 2)
        rc, _ = case._auto(set())
        self.assertEqual(rc, 0)

    def test_the_polish_command_exits_non_zero_when_a_polish_failed(self):
        import argparse
        results = [P.PolishResult("bc01", None, 5000, "ok"),
                   P.PolishResult("bc02", None, 5000, "ok",
                                  note=f"bacterial-model pass failed ({GPU}); hac model only"),
                   P.PolishResult("bc03", None, 5000, "polish_failed", note=GPU)]
        args = argparse.Namespace(no_progress=True, input=Path("."), reads=Path("."),
                                  output=Path(tempfile.mkdtemp()), processes=1,
                                  medaka_model=None, threads=1, medaka_cmd="medaka_consensus",
                                  polish_max_overlap=0, no_bacteria=False, medaka_timeout=0,
                                  medaka_max_depth=0)
        buf = io.StringIO()
        with mock.patch.object(cli.polish_step, "run", return_value=results), \
                contextlib.redirect_stdout(buf):
            rc = cli.cmd_polish(args)
        self.assertEqual(rc, 2)
        self.assertIn(f"bc02: bacterial-model pass failed ({GPU})", buf.getvalue())
        self.assertIn(f"bc03: {GPU}", buf.getvalue())
        with mock.patch.object(cli.polish_step, "run", return_value=results[:2]), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(cli.cmd_polish(args), 2)            # a lost pass alone
        with mock.patch.object(cli.polish_step, "run", return_value=results[:1]), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(cli.cmd_polish(args), 0)


class TestTheRepolishKeepsTheHybrid(unittest.TestCase):
    def test_the_repolish_polishes_hac_reads_with_both_models(self):
        # it ran with the hac model alone, so a repolished hac sample silently lost the
        # bacterial model's calls the first polish had
        from tests.test_wsb_pipeline_wiring import FakeStages, _Tmp, run_barcode
        from validation_engine.config import PipelineConfig
        case = _Tmp()
        case.setUp()
        self.addCleanup(case.doCleanups)
        f = FakeStages(rotate=True)
        run_barcode(f, case.sub, PipelineConfig(repolish=True))
        self.assertTrue(f.call("polish", 0)["hac_hybrid"])
        self.assertTrue(f.call("polish", 1)["hac_hybrid"])
        f = FakeStages(rotate=True)
        run_barcode(f, case.sub, PipelineConfig(repolish=True, polish_hac_hybrid=False))
        self.assertFalse(f.call("polish", 1)["hac_hybrid"])


if __name__ == "__main__":
    unittest.main(verbosity=2)

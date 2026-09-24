"""Unit tests for Feature 02 - fail-loud polishing + methylation-aware option.

Tool-free: Medaka is mocked via a fake ``subprocess.Popen`` and the mappy-dependent
self-overlap trim is stubbed, so these run under plain Windows Python. They cover:

  * polish failure -> deliver the un-polished draft, status "polish_failed" + note
    (never a zero-length success)                        (steps.polish.polish_barcode)
  * empty Medaka consensus is treated as a failure, not a silent 0 bp success
  * genuine success path still works
  * failure with no draft to fall back to -> hard "failed"
  * --bacteria builds `medaka_consensus --bacteria` and drops `-m`
  * polish_summary carries a sanitised note column                (steps.polish.write_summary)
  * QC surfaces polish_failed as a WARN and still counts the sample assembled   (qc)

Run:  python -m unittest tests.test_polish_failloud -v
"""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine.steps import polish as P
from validation_engine.steps.polish import PolishResult
from validation_engine import qc
from validation_engine.qc import QCRecord, QCThresholds, evaluate

# These fake medaka_consensus itself, so pin polish to the wrapper path: with Medaka installed
# it would otherwise run the steps directly (tests/test_wsc_medaka_direct.py covers that path).
_PIN_WRAPPER = mock.patch.dict(os.environ, {P._FORCE_WRAPPER_ENV: "1"})


def setUpModule():
    _PIN_WRAPPER.start()


def tearDownModule():
    _PIN_WRAPPER.stop()


class _FakeProc:
    def __init__(self, returncode, stdout=""):
        self.returncode = returncode
        self.stdout = stdout
        self.pid = 424242

    def communicate(self, timeout=None):
        return self.stdout, ""


def _work_dir_from_cmd(cmd):
    return Path(cmd[cmd.index("-o") + 1])


class _MedakaStub:
    """Installs a fake subprocess.run + a no-op self-overlap trim around polish_barcode.

    `mode` decides what the fake Medaka does: 'ok' writes a good consensus, 'empty'
    writes an empty consensus (rc 0), 'fail' returns rc 1 with an error line, 'nofile'
    returns rc 0 but writes nothing.
    """

    def __init__(self, mode, consensus_seq="ACGT" * 500, error="ERROR: bcftools: libgsl.so.25"):
        self.mode = mode
        self.consensus_seq = consensus_seq
        self.error = error
        self.last_cmd = None
        self._orig_run = None
        self._orig_trim = None

    def _fake_run(self, cmd, **kw):
        self.last_cmd = cmd
        wd = _work_dir_from_cmd(cmd)
        wd.mkdir(parents=True, exist_ok=True)
        if self.mode == "ok":
            (wd / "consensus.fasta").write_text(f">c\n{self.consensus_seq}\n")
            return _FakeProc(0)
        if self.mode == "empty":
            (wd / "consensus.fasta").write_text(">c\n\n")
            return _FakeProc(0)
        if self.mode == "nofile":
            return _FakeProc(0)
        return _FakeProc(1, self.error)   # 'fail'

    def __enter__(self):
        self._orig_run = P.subprocess.Popen
        self._orig_trim = P._trim_self_overlap
        P.subprocess.Popen = self._fake_run
        P._trim_self_overlap = lambda seq, max_overlap=1000, min_identity=0.9: (seq, 0)
        return self

    def __exit__(self, *exc):
        P.subprocess.Popen = self._orig_run
        P._trim_self_overlap = self._orig_trim


def _draft(tmp: Path, seq="ACGT" * 500) -> Path:
    d = tmp / "draft.fasta"
    d.write_text(f">draft\n{seq}\n")
    return d


class TestPolishFailLoud(unittest.TestCase):
    def test_failure_delivers_unpolished_draft(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp, "A" * 3000)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        with _MedakaStub("fail"):
            res = P.polish_barcode("bc", draft, reads, tmp / "out", max_overlap=0)
        self.assertEqual(res.status, "polish_failed")
        self.assertIsNotNone(res.output)
        self.assertEqual(res.polished_length, 3000)          # draft length, not zero
        self.assertIn("libgsl", res.note)
        self.assertEqual(P._fasta_length(res.output), 3000)  # a real sequence was written

    def test_timeout_kills_subtree_and_delivers_unpolished_draft(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp, "T" * 2800)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")

        class _HangingProc:
            pid = 999999
            returncode = None

            def communicate(self, timeout=None):
                if timeout is not None:
                    raise P.subprocess.TimeoutExpired(cmd="medaka", timeout=timeout)
                return "", ""       # the post-kill drain

        def _fake_popen(cmd, **kw):
            _work_dir_from_cmd(cmd).mkdir(parents=True, exist_ok=True)
            return _HangingProc()

        killed: list[int] = []
        orig_popen, orig_kill = P.subprocess.Popen, P._kill_proc_tree
        orig_trim = P._trim_self_overlap
        P.subprocess.Popen = _fake_popen
        P._kill_proc_tree = lambda pid: killed.append(pid)   # don't actually SIGKILL anything
        P._trim_self_overlap = lambda seq, max_overlap=1000, min_identity=0.9: (seq, 0)
        try:
            res = P.polish_barcode("bc", draft, reads, tmp / "out",
                                   timeout=5, max_overlap=0)
        finally:
            P.subprocess.Popen, P._kill_proc_tree = orig_popen, orig_kill
            P._trim_self_overlap = orig_trim

        self.assertEqual(killed, [999999])            # only Medaka's subtree, once
        self.assertEqual(res.status, "polish_failed")
        self.assertEqual(res.polished_length, 2800)   # un-polished draft delivered, not zero
        self.assertIn("timeout", res.note.lower())

    def test_empty_consensus_is_not_silent_success(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp, "C" * 2500)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        with _MedakaStub("empty"):
            res = P.polish_barcode("bc", draft, reads, tmp / "out", max_overlap=0)
        self.assertEqual(res.status, "polish_failed")        # NOT "ok" with length 0
        self.assertEqual(res.polished_length, 2500)
        self.assertIn("empty", res.note.lower())

    def test_success_path(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        with _MedakaStub("ok", consensus_seq="G" * 4200):
            res = P.polish_barcode("bc", draft, reads, tmp / "out", max_overlap=0)
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.polished_length, 4200)
        self.assertEqual(res.note, "")

    def test_failure_no_draft_is_hard_failed(self):
        tmp = Path(tempfile.mkdtemp())
        empty_draft = tmp / "draft.fasta"; empty_draft.write_text("")   # nothing to fall back to
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        with _MedakaStub("fail"):
            res = P.polish_barcode("bc", empty_draft, reads, tmp / "out", max_overlap=0)
        self.assertEqual(res.status, "failed")
        self.assertIsNone(res.output)

    def test_bacteria_flag_builds_command(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        with _MedakaStub("ok") as stub:
            P.polish_barcode("bc", draft, reads, tmp / "out",
                             model="r1041_e82_400bps_sup_v5.0.0", bacteria=True, max_overlap=0)
        self.assertIn("--bacteria", stub.last_cmd)
        self.assertNotIn("-m", stub.last_cmd)                # --bacteria overrides the model

    def test_model_used_without_bacteria(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        with _MedakaStub("ok") as stub:
            P.polish_barcode("bc", draft, reads, tmp / "out",
                             model="mymodel", bacteria=False, max_overlap=0)
        self.assertIn("-m", stub.last_cmd)
        self.assertIn("mymodel", stub.last_cmd)
        self.assertNotIn("--bacteria", stub.last_cmd)

    def test_summary_has_sanitised_note(self):
        tmp = Path(tempfile.mkdtemp())
        out = tmp / "polish_summary.tsv"
        P.write_summary(out, [
            PolishResult("bc", tmp / "bc.fasta", 3000, "polish_failed", 1.0, 0,
                         "Medaka exit 1:\tERROR\nlibgsl"),
        ])
        lines = out.read_text().splitlines()
        self.assertEqual(
            lines[0],
            "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\tmodel\treads_sampled")
        # note field must not have leaked tabs/newlines (would corrupt the columns)
        self.assertEqual(len(lines), 2)
        self.assertEqual(lines[1].count("\t"), 6)
        self.assertIn("libgsl", lines[1])

    def test_bacteria_sets_model_field(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        with _MedakaStub("ok"):
            res = P.polish_barcode("bc", draft, reads, tmp / "out", bacteria=True, max_overlap=0)
        self.assertIn("--bacteria", res.model)


class TestQcPolishFailed(unittest.TestCase):
    def test_evaluate_polish_failed_is_warn(self):
        rec = QCRecord(barcode="bc", assembled=True, length=5000, circular=True,
                       polish_failed=True, polish_note="Medaka exit 1: libgsl")
        evaluate(rec, QCThresholds())
        self.assertEqual(rec.verdict, "WARN")
        self.assertTrue(any("polish failed" in r.lower() for r in rec.reasons))

    def test_evaluate_ok_polish_no_warn(self):
        rec = QCRecord(barcode="bc", assembled=True, length=5000, circular=True,
                       polish_failed=False)
        evaluate(rec, QCThresholds())
        self.assertEqual(rec.verdict, "PASS")

    def test_qc_run_reads_polish_failed(self):
        run_dir = Path(tempfile.mkdtemp())
        (run_dir / "04_predict").mkdir()
        (run_dir / "05_subsample").mkdir()
        (run_dir / "08_reconcile").mkdir()
        (run_dir / "09_polish").mkdir()
        (run_dir / "04_predict" / "predicted_sizes.tsv").write_text(
            "barcode\tpredicted_size\tread_estimate\tsource\nbc01\t5000\t4950\treads\n")
        (run_dir / "05_subsample" / "subsample_summary.tsv").write_text(
            "barcode\tachieved_coverage\tunique_coverage\nbc01\t60\t150\n")
        (run_dir / "08_reconcile" / "reconcile_summary.tsv").write_text(
            "barcode\tconsensus_length\tcircular\tstatus\nbc01\t5000\tyes\tok\n")
        (run_dir / "09_polish" / "polish_summary.tsv").write_text(
            "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n"
            "bc01\t5000\t0\tpolish_failed\tMedaka exit 1: libgsl\n")
        # A non-repetitive sequence so the tandem-concatemer check doesn't (correctly) FAIL it.
        import random
        rnd = random.Random(42)
        seq = "".join(rnd.choice("ACGT") for _ in range(5000))
        (run_dir / "09_polish" / "bc01.fasta").write_text(">bc01\n" + seq + "\n")

        records = qc.run(run_dir)
        self.assertEqual(len(records), 1)
        r = records[0]
        self.assertTrue(r.assembled)          # delivered draft counts as assembled
        self.assertTrue(r.polish_failed)
        self.assertEqual(r.length, 5000)
        self.assertEqual(r.verdict, "WARN")
        self.assertTrue(any("polish failed" in x.lower() for x in r.reasons))

class TestWorkDirPruning(unittest.TestCase):
    """Medaka's read alignment (~60 MB) is dead weight once the consensus is out, and in the
    portal it sits in tmpfs (RAM) until the whole barcode ends."""

    def test_heavy_files_are_removed_and_the_consensus_kept(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp, "A" * 3000)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")

        def _write(cmd):
            w = _work_dir_from_cmd(cmd); w.mkdir(parents=True, exist_ok=True)
            (w / "consensus.fasta").write_text(">c\n" + "A" * 2990 + "\n")
            (w / "calls_to_draft.bam").write_bytes(b"x" * 4096)
            (w / "calls_to_draft.bam.bai").write_bytes(b"x" * 64)
            (w / "consensus_probs.hdf").write_bytes(b"x" * 2048)
            (w / "draft.mmi").write_bytes(b"x" * 1024)

        class _Proc:
            def __init__(self, cmd):
                self.pid = 1; self.returncode = 0
                _write(cmd)

            def communicate(self, timeout=None):
                return "", ""

        orig_popen, orig_trim = P.subprocess.Popen, P._trim_self_overlap
        P.subprocess.Popen = lambda cmd, **kw: _Proc(cmd)
        P._trim_self_overlap = lambda seq, max_overlap=1000, min_identity=0.9: (seq, 0)
        try:
            res = P.polish_barcode("bc", draft, reads, tmp / "out", max_overlap=0)
        finally:
            P.subprocess.Popen, P._trim_self_overlap = orig_popen, orig_trim
        work = tmp / "out" / "bc"
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.polished_length, 2990)
        self.assertTrue((tmp / "out" / "bc.fasta").exists())      # the deliverable
        self.assertTrue((work / "consensus.fasta").exists())      # kept for provenance
        for gone in ("calls_to_draft.bam", "calls_to_draft.bam.bai",
                     "consensus_probs.hdf", "draft.mmi"):
            self.assertFalse((work / gone).exists(), gone)


class TestBacteriaModelRetry(unittest.TestCase):
    """Reads with stripped headers make --bacteria refuse; polish retries with the same
    bacterial methylation model named explicitly rather than delivering an un-polished draft."""

    ERR = ("ERROR: --bacteria was specified but input data was not compatible. If you wish to "
           "proceed anyway, please provide a bacterial model explicitly using -m.")

    def _run(self, retry_ok=True):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp, "G" * 3200)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        calls = []

        class _Proc:
            def __init__(self, cmd):
                self.cmd = cmd
                self.pid = 4242
                first = "--bacteria" in cmd
                self.returncode = 1 if first else (0 if retry_ok else 1)
                self._out = TestBacteriaModelRetry.ERR if first else ("" if retry_ok else "boom")
                if not first and retry_ok:
                    w = _work_dir_from_cmd(cmd); w.mkdir(parents=True, exist_ok=True)
                    (w / "consensus.fasta").write_text(">c\n" + "G" * 3190 + "\n")

            def communicate(self, timeout=None):
                return self._out, ""

        def _popen(cmd, **kw):
            calls.append(cmd)
            return _Proc(cmd)

        orig_popen, orig_trim = P.subprocess.Popen, P._trim_self_overlap
        P.subprocess.Popen = _popen
        P._trim_self_overlap = lambda seq, max_overlap=1000, min_identity=0.9: (seq, 0)
        try:
            res = P.polish_barcode("bc", draft, reads, tmp / "out", bacteria=True, max_overlap=0)
        finally:
            P.subprocess.Popen, P._trim_self_overlap = orig_popen, orig_trim
        return res, calls

    def test_retry_uses_the_named_bacterial_model_and_succeeds(self):
        res, calls = self._run()
        self.assertEqual(len(calls), 2)
        self.assertIn("--bacteria", calls[0])
        self.assertNotIn("--bacteria", calls[1])
        self.assertEqual(calls[1][calls[1].index("-m") + 1], P._BACTERIAL_MODEL)
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.polished_length, 3190)
        self.assertIn(P._BACTERIAL_MODEL, res.model)

    def test_retry_failure_still_delivers_the_unpolished_draft(self):
        res, calls = self._run(retry_ok=False)
        self.assertEqual(len(calls), 2)
        self.assertEqual(res.status, "polish_failed")
        self.assertEqual(P._fasta_length(res.output), 3200)

    def test_no_retry_for_other_failures(self):
        tmp = Path(tempfile.mkdtemp())
        draft = _draft(tmp, "T" * 3000)
        reads = tmp / "r.fastq"; reads.write_text("@x\nACGT\n+\n!!!!\n")
        with _MedakaStub("fail", error="ERROR: libgsl.so.25 not found") as stub:
            res = P.polish_barcode("bc", draft, reads, tmp / "out", bacteria=True, max_overlap=0)
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("libgsl", res.note)


if __name__ == "__main__":
    unittest.main(verbosity=2)

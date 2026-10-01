"""A failed Medaka polish FAILs the sample and is said loudly, with the cause.

It was a WARN, and the run ended quietly: on a machine whose GPU another job was using, 71 of
384 hac polishes ran out of GPU memory and delivered un-polished drafts, and the run looked
like a regression of the engine. The sample now FAILs, the reason names the cause (and, for a
GPU that ran out of memory, what to do), the report's polish row is red, and the command line
lists the failed samples at the end and exits non-zero.

Run:  python -m unittest tests.test_polish_failure_fails -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from validation_engine import qc

GPU_NOTE = ("Medaka exit 1: torch.OutOfMemoryError: CUDA out of memory. Tried to allocate "
            "112.00 MiB")


def _rec(note):
    rec = qc.QCRecord(barcode="bc", assembled=True, length=5000, circular=True,
                      polish_failed=True, polish_note=note)
    qc.evaluate(rec, qc.QCThresholds())
    return rec


class TestQc(unittest.TestCase):
    def test_a_failed_polish_fails(self):
        rec = _rec("Medaka exit 1: something broke")
        self.assertEqual(rec.verdict, "FAIL")
        reason = next(r for r in rec.reasons if r.startswith("Medaka polish failed"))
        self.assertIn("un-polished draft", reason)
        self.assertNotIn("GPU", reason)

    def test_a_gpu_out_of_memory_says_what_to_do(self):
        reason = next(r for r in _rec(GPU_NOTE).reasons if r.startswith("Medaka polish failed"))
        self.assertIn("the GPU ran out of memory", reason)
        self.assertIn("CUDA_VISIBLE_DEVICES", reason)

    def test_a_cudnn_error_is_a_gpu_failure_too(self):
        rec = _rec("Medaka exit 1: RuntimeError: cuDNN error: "
                   "CUDNN_STATUS_INTERNAL_ERROR_DEVICE_ALLOCATION_FAILED")
        self.assertTrue(any("the GPU ran out of memory" in r for r in rec.reasons))


class TestCommandLine(unittest.TestCase):
    def _run_dir(self, rows):
        d = Path(tempfile.mkdtemp())
        (d / "09_polish").mkdir()
        (d / "09_polish" / "polish_summary.tsv").write_text(
            "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n" + "".join(rows))
        return d

    def test_failed_polishes_are_listed(self):
        from validation_engine import cli
        d = self._run_dir(["bc01\t5000\t0\tok\t\n", f"bc02\t5000\t0\tpolish_failed\t{GPU_NOTE}\n",
                           "bc03\t5000\t0\tpolish_failed\tMedaka exit 1: other\n"])
        failed = cli._polish_failures(d)
        self.assertEqual([b for b, _ in failed], ["bc02", "bc03"])
        import io, contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            n = cli._report_polish_failures(d)
        self.assertEqual(n, 2)
        out = buf.getvalue()
        self.assertIn("MEDAKA POLISHING FAILED FOR 2 SAMPLE(S)", out)
        self.assertIn("bc02", out)
        self.assertIn("GPU", out)

    def test_none_says_nothing(self):
        from validation_engine import cli
        d = self._run_dir(["bc01\t5000\t0\tok\t\n"])
        import io, contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self.assertEqual(cli._report_polish_failures(d), 0)
        self.assertEqual(buf.getvalue(), "")


if __name__ == "__main__":
    unittest.main(verbosity=2)

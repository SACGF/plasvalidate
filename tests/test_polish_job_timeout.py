"""The portal's job time limit ends the job, even while Medaka runs.

The job queue (RQ) stops an overrunning job by raising its timeout inside it, and that is an
Exception: the polish's catch-alls took it for a failed polish, so the sample was a FAIL (or,
in the hac second pass, a WARN) and the job ran on through annotation past its limit.

Run:  python -m unittest tests.test_polish_job_timeout -v
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine.steps import polish as P

try:
    from rq.timeouts import JobTimeoutException
except ImportError:                                  # the command line runs without rq
    JobTimeoutException = None


@unittest.skipIf(JobTimeoutException is None, "needs rq")
class JobTimeoutTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.draft = self.tmp / "draft.fasta"
        self.draft.write_text(">bc\n" + "ACGT" * 500 + "\n")
        self.reads = self.tmp / "reads.fastq"
        self.reads.write_text("@r\n" + "ACGT" * 500 + "\n+\n" + "I" * 2000 + "\n")
        self.out = self.tmp / "out"
        self.out.mkdir()

    def _polish(self):
        return P._polish("bc", self.draft, self.reads, self.out, self.out / "bc",
                         model="auto", threads=1, medaka_cmd="medaka_consensus",
                         max_overlap=0, bacteria=False, timeout=0, max_depth=0)

    def test_the_limit_inside_medaka_is_not_a_failed_polish(self):
        with mock.patch.object(P, "_direct_tools", lambda cmd: None), \
                mock.patch.object(P, "_polish_wrapper",
                                  side_effect=JobTimeoutException("Task exceeded maximum timeout")):
            with self.assertRaises(JobTimeoutException):
                self._polish()

    def test_any_other_error_is_still_a_failed_polish(self):
        with mock.patch.object(P, "_direct_tools", lambda cmd: None), \
                mock.patch.object(P, "_polish_wrapper", side_effect=RuntimeError("no Medaka")):
            res = self._polish()
        self.assertIn("Medaka could not run: RuntimeError: no Medaka", res[4])

    def _hybrid(self):
        output = self.out / "bc.fasta"
        output.write_text(">bc\n" + "ACGT" * 500 + "\n")
        return P._hac_strand_hybrid("bc", self.draft, self.reads, self.out, output, "hac",
                                    2000, "", threads=1, medaka_cmd="medaka_consensus",
                                    max_overlap=0, timeout=0, max_depth=0)

    def test_the_limit_in_the_second_pass_is_not_a_failed_pass(self):
        with mock.patch.object(P, "_polish",
                               side_effect=JobTimeoutException("Task exceeded maximum timeout")):
            with self.assertRaises(JobTimeoutException):
                self._hybrid()

    def test_the_limit_while_combining_is_not_a_failed_pass(self):
        out_b = self.out / "_bacterial" / "bc.fasta"

        def second(*a, **k):
            out_b.parent.mkdir(parents=True, exist_ok=True)
            out_b.write_text(">bc\n" + "ACGT" * 500 + "\n")
            return out_b, 2000, "ok", 0, "", "bacterial", 1
        from validation_engine.steps import strand_hybrid
        with mock.patch.object(P, "_polish", side_effect=second), \
                mock.patch.object(strand_hybrid, "combine",
                                  side_effect=JobTimeoutException("Task exceeded maximum timeout")):
            with self.assertRaises(JobTimeoutException):
                self._hybrid()

    def test_another_error_in_the_second_pass_still_keeps_the_hac_polish(self):
        with mock.patch.object(P, "_polish", side_effect=RuntimeError("GPU gone")):
            polisher, _, note = self._hybrid()
        self.assertIn("hac model only", polisher)
        self.assertIn(P.HYBRID_PASS_FAILED, note)


if __name__ == "__main__":
    unittest.main()

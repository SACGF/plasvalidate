"""The portal's tandem auto re-run (and the multi-size ranking) asks the same question QC
does: is this a concatemer by the READS, not only by the sequence? barcode75's exact design
is two identical 2,325 bp copies with reads peaking at the full 4,690 bp; re-running it at
2,345 bp and ranking that above it would replace a right answer with a wrong one."""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from tests_web import harness   # noqa: F401  (sets the temp-DB env, imports plasvalidate)

from plasvalidate import jobs

RND = random.Random(75)
UNIT = "".join(RND.choice("ACGT") for _ in range(2325))
JA, JB = "".join(RND.choice("ACGT") for _ in range(20)), "".join(RND.choice("ACGT") for _ in range(20))


def _subtree(seq: str, read_estimate: int) -> Path:
    sub = Path(tempfile.mkdtemp())
    (sub / "04_predict").mkdir()
    (sub / "09_polish").mkdir()
    (sub / "04_predict" / "predicted_sizes.tsv").write_text(
        "barcode\tpredicted_size\tread_estimate\tsource\n"
        f"barcode75\t{read_estimate}\t{read_estimate}\treads\n")
    (sub / "09_polish" / "barcode75.fasta").write_text(f">barcode75\n{seq}\n")
    return sub


class TandemRerunGateTest(unittest.TestCase):
    def test_read_supported_repeat_is_not_a_tandem(self):
        sub = _subtree(JA + UNIT + JB + UNIT, 4650)
        self.assertEqual(jobs._tandem_copies_of(sub, "barcode75"), 1)

    def test_a_concatemer_by_the_reads_still_is(self):
        sub = _subtree((JA + UNIT) * 2, 2340)
        self.assertEqual(jobs._tandem_copies_of(sub, "barcode75"), 2)

    def test_no_sequence_is_one_copy(self):
        self.assertEqual(jobs._tandem_copies_of(Path(tempfile.mkdtemp()), "barcode75"), 1)


if __name__ == "__main__":
    unittest.main()

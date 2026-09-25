"""The reads, not the sequence alone, decide what is redundant at the seam.

Refine and polish each trimmed any exact prefix == suffix of 20 bp or more as wrap-around
redundancy. A correct draft whose linear start falls inside an exact tandem array starts and
ends with the same units, so they were cut: a 7 kb plasmid with a 24 x 50 bp array lost 50-750
bp from 15.7% of start positions. Refine aligns the reads to the doubled draft, so a real
duplicated seam already shows as reads skipping the second copy, and the pileup deletes it.

Run:  python -m unittest tests.test_refine_seam -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from tests._support import requires_mappy
from validation_engine.steps import refine


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _reads(truth: str, n: int, seed: int) -> list[str]:
    """Rapid-kit reads of a circle: a random cut, the whole molecule."""
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        k = rng.randrange(len(truth))
        out.append(truth[k:] + truth[:k])
    return out


def _refine(draft: str, reads: list[str]) -> str:
    d = Path(tempfile.mkdtemp())
    (d / "barcode01.fasta").write_text(f">barcode01\n{draft}\n")
    with open(d / "barcode01.fastq", "w") as fh:
        for i, r in enumerate(reads):
            fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
    refine.refine_barcode("barcode01", d / "barcode01.fasta", d / "barcode01.fastq", d / "out")
    return refine._load_single_fasta(d / "out" / "barcode01.fasta")[1]


def _same_circle(a: str, b: str) -> bool:
    return len(a) == len(b) and a in b + b


@requires_mappy
class TestSeam(unittest.TestCase):
    def test_a_start_inside_a_tandem_array_keeps_every_unit(self):
        unit = _plain(50, 3)
        truth = _plain(3000, 1) + unit * 24 + _plain(2800, 2)
        start = 3000 + 7 * 50 + 13                  # the draft starts inside the array
        draft = truth[start:] + truth[:start]
        out = _refine(draft, _reads(truth, 60, 9))
        self.assertTrue(_same_circle(out, truth), (len(out), len(truth)))

    def test_a_real_duplicated_seam_is_still_removed_by_the_reads(self):
        truth = _plain(4000, 4)
        for k in (20, 60, 200):
            draft = truth + truth[:k]               # the assembler's over-read at the seam
            out = _refine(draft, _reads(truth, 60, k))
            self.assertTrue(_same_circle(out, truth), (k, len(out), len(truth)))


class TestPolishKeepsTheSeam(unittest.TestCase):
    """Polish trimmed the same exact start == end (and a looser one aligned by mappy) after
    refine: another 150 bp of units off the same draft. Medaka is faked here."""

    UNIT = _plain(50, 3)
    TRUTH = _plain(3000, 1) + UNIT * 24 + _plain(2800, 2)
    START = 3000 + 7 * 50 + 13
    ARRAY_START = TRUTH[START:] + TRUTH[:START]      # starts and ends with the same units

    def _polish(self, mode):
        import os
        from unittest import mock
        from validation_engine.steps import polish as P
        d = Path(tempfile.mkdtemp())
        seq = self.ARRAY_START
        (d / "draft.fasta").write_text(f">d\n{seq}\n")
        (d / "r.fastq").write_text("@x\nACGT\n+\nIIII\n")

        class Proc:
            pid = 424242

            def __init__(self, rc):
                self.returncode = rc

            def communicate(self, timeout=None):
                return "", ""

        def popen(cmd, **kw):
            wd = Path(cmd[cmd.index("-o") + 1])
            wd.mkdir(parents=True, exist_ok=True)
            if mode == "ok":
                (wd / "consensus.fasta").write_text(f">c\n{seq}\n")
                return Proc(0)
            return Proc(1)

        with mock.patch.dict(os.environ, {P._FORCE_WRAPPER_ENV: "1"}), \
                mock.patch.object(P.subprocess, "Popen", popen):
            res = P.polish_barcode("bc", d / "draft.fasta", d / "r.fastq", d / "out",
                                   max_overlap=1000)
        return res, len(seq)

    def test_the_polished_sequence_keeps_every_unit(self):
        self.assertEqual(self.ARRAY_START[:350], self.ARRAY_START[-350:])
        res, n = self._polish("ok")
        self.assertEqual((res.status, res.polished_length, res.trimmed_overlap), ("ok", n, 0))

    def test_the_unpolished_draft_keeps_every_unit(self):
        res, n = self._polish("fail")
        self.assertEqual((res.status, res.polished_length), ("polish_failed", n))


if __name__ == "__main__":
    unittest.main()

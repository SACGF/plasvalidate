"""Polish's two accuracy guards, where polish_barcode actually applies them.

The Medaka substitution guard (a Medaka substitution is reverted when the reads behind the
draft base were >= 90% at >= 20x) and the seam trim (a wrap-around repeat of the start at the
end is removed, never a chance repeat under 20 bp) are unit-tested as helpers. But every
polish_barcode test stubbed the trim, and none gave the guard refine's read support, so
deleting either call from polish, or loosening the floor, left the suite green. These run the
real polish_barcode with only Medaka's process faked: fake Medaka writes a chosen consensus,
and the delivered FASTA shows whether the guard and the trim acted on it.

Run:  python -m unittest tests.test_polish_call_sites -v
"""

from __future__ import annotations

import os
import random
import unittest
from pathlib import Path
from unittest import mock

from validation_engine.config import PipelineConfig
from validation_engine.steps import polish as P
from validation_engine.steps.refine import CALLS_SUFFIX

from tests._support import requires_mappy, temp_dir

MAX_OVERLAP = PipelineConfig().polish_max_overlap


def _random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(base: str) -> str:
    return {"A": "C", "C": "G", "G": "T", "T": "A"}[base]


class _FakeMedaka:
    """Stands in for Medaka's process: writes ``consensus`` where Medaka would (-o)."""

    def __init__(self, consensus: str):
        self.consensus = consensus

    def __call__(self, cmd, **kw):
        work_dir = Path(cmd[cmd.index("-o") + 1])
        work_dir.mkdir(parents=True, exist_ok=True)
        (work_dir / "consensus.fasta").write_text(f">bc\n{self.consensus}\n")

        class _Proc:
            returncode = 0
            pid = 424242

            def communicate(self, timeout=None):
                return "", ""
        return _Proc()


@requires_mappy
class _PolishCase(unittest.TestCase):
    def setUp(self):
        # Fake Medaka's own process; with Medaka installed polish would run its steps
        # directly instead (tests/test_wsc_medaka_direct.py covers that path).
        patch = mock.patch.dict(os.environ, {P._FORCE_WRAPPER_ENV: "1"})
        patch.start()
        self.addCleanup(patch.stop)
        self.tmp = temp_dir(self)
        self.draft_seq = _random_seq(3000, seed=11)
        self.draft = self.tmp / "refine" / "bc.fasta"
        self.draft.parent.mkdir()
        self.draft.write_text(f">bc\n{self.draft_seq}\n")
        self.reads = self.tmp / "reads.fastq"
        self.reads.write_text("@r1\nACGT\n+\nIIII\n")

    def _support(self, agreement_at: dict[int, float]) -> None:
        """Refine's per-base calls beside the draft: 200x everywhere, 99% agreement unless
        *agreement_at* says otherwise."""
        rows = ["pos\tdepth\tagreement"]
        rows += [f"{i}\t200\t{agreement_at.get(i, 0.99)}" for i in range(len(self.draft_seq))]
        (self.draft.parent / f"bc.{CALLS_SUFFIX}").write_text("\n".join(rows) + "\n")

    def _polish(self, consensus: str):
        with mock.patch.object(P.subprocess, "Popen", _FakeMedaka(consensus)):
            res = P.polish_barcode("bc", self.draft, self.reads, self.tmp / "polish",
                                   max_overlap=MAX_OVERLAP, max_depth=0)
        self.assertEqual(res.status, "ok", res.note)
        return res, "".join(P._read_fasta(res.output)[0][1].split())


class TestMedakaGuardAtTheCallSite(_PolishCase):
    POS = 1500

    def _substituted(self) -> str:
        s = list(self.draft_seq)
        s[self.POS] = _mutate(s[self.POS])
        return "".join(s)

    def test_a_substitution_against_overwhelming_read_support_is_reverted(self):
        self._support({})
        _, delivered = self._polish(self._substituted())
        self.assertEqual(delivered, self.draft_seq)

    def test_a_substitution_where_the_reads_were_split_stands(self):
        self._support({self.POS: 0.6})
        _, delivered = self._polish(self._substituted())
        self.assertEqual(delivered, self._substituted())


class TestSeamTrimAtTheCallSite(_PolishCase):
    def setUp(self):
        super().setUp()
        self._support({})

    def test_the_consensus_is_delivered_without_a_sequence_only_trim(self):
        # Refine settles the seam from the reads before Medaka. Trimming any exact
        # start == end after it cut whole units off a plasmid starting inside an exact
        # tandem array, and a chance repeat under 20 bp cut real bases; a duplication that
        # got through is left for the read checks, which see the reads skip it.
        for extra in (40, 12):
            consensus = self.draft_seq + self.draft_seq[:extra]
            res, delivered = self._polish(consensus)
            self.assertEqual(delivered, consensus)
            self.assertEqual(res.trimmed_overlap, 0)


if __name__ == "__main__":
    unittest.main()

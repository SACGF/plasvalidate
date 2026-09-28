"""hac reads: combine the hac-model and bacterial-model polishes by strand (experiment branch).

On hac reads each Medaka model gets different clones right: the hac model long C/G runs less
often, the bacterial model the Dam/Dcm sites (barcode50). The full strand rule takes, at each
place the two polishes differ, the bacterial version in a homopolymer only when it has more
reads than the hac version on EACH strand separately, and elsewhere the version the weaker
strand supports more (maximin). Chosen on half the benchmark's designs (+6/-0 of 180 clones)
and then held-out on the other half (+3/-0 of 204) against 1.0.

Run:  python -m unittest tests.test_strand_hybrid -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from tests._support import requires_mappy
from validation_engine.steps import strand_hybrid as H


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _rc(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _block(run, plus, minus):
    """A block with per-strand votes: plus/minus = (reads for A, reads for B)."""
    return {"run": run, "reads": {"+": {"h": plus[0], "b": plus[1], "n": sum(plus)},
                                  "-": {"h": minus[0], "b": minus[1], "n": sum(minus)}}}


class TestRule(unittest.TestCase):
    def test_in_a_run_b_needs_both_strands(self):
        self.assertEqual(H.choose(_block(("C", 9, 10), (40, 60), (45, 55))), "b")
        self.assertEqual(H.choose(_block(("C", 9, 10), (20, 80), (60, 40))), "a")

    def test_outside_runs_the_weaker_strand_decides(self):
        # A: 90% on +, 40% on -  (min 0.40);  B: 10% on +, 60% on - (min 0.10) -> A
        self.assertEqual(H.choose(_block(None, (90, 10), (40, 60))), "a")
        # A: 45%/48% (min 0.45); B: 55%/52% (min 0.52) -> B
        self.assertEqual(H.choose(_block(None, (45, 55), (48, 52))), "b")

    def test_a_tie_keeps_the_hac_model(self):
        self.assertEqual(H.choose(_block(None, (50, 50), (50, 50))), "a")
        self.assertEqual(H.choose(_block(None, (0, 0), (0, 0))), "a")


class TestBlocks(unittest.TestCase):
    def test_blocks_and_run_info(self):
        base = _plain(200, 1)
        a = base[:100] + "A" + "C" * 9 + "T" + base[100:]
        b = base[:100] + "A" + "C" * 10 + "T" + base[100:]
        (bl,) = H.blocks(a, b)
        self.assertEqual(H.run_info(a, b, *bl)[0], "C")
        self.assertEqual(sorted(H.run_info(a, b, *bl)[1:]), [9, 10])
        self.assertEqual(H.build(a, b, [bl], ["b"]), b)
        self.assertEqual(H.build(a, b, [bl], ["a"]), a)


@requires_mappy
class TestCombine(unittest.TestCase):
    def test_the_version_both_strands_back_wins(self):
        left, right = _plain(1500, 2), _plain(1500, 3)
        a = left + "A" + "C" * 9 + "T" + right     # hac polish
        b = left + "A" + "C" * 10 + "T" + right    # bacterial polish, the truth here
        d = Path(tempfile.mkdtemp())
        rng = random.Random(4)
        with open(d / "r.fastq", "w") as fh:
            for i in range(160):
                r = b if i % 10 else a        # 90% of reads carry C10, on both strands
                k = rng.randrange(len(r))
                r = r[k:] + r[:k]
                if i % 2:
                    r = _rc(r)
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        out, stats = H.combine(a, b, d / "r.fastq")
        self.assertEqual(out, b)
        self.assertEqual((stats["blocks"], stats["switched"]), (1, 1))

    def test_identical_polishes_need_no_reads(self):
        out, stats = H.combine("ACGT" * 100, "ACGT" * 100, Path("/nonexistent"))
        self.assertEqual((out, stats["blocks"]), ("ACGT" * 100, 0))


if __name__ == "__main__":
    unittest.main()


@requires_mappy
class TestPolishUsesTheHybrid(unittest.TestCase):
    """polish_barcode on hac reads runs the bacterial model too and combines by strand."""

    LEFT, RIGHT = _plain(1500, 5), _plain(1500, 6)
    A = LEFT + "A" + "C" * 9 + "T" + RIGHT        # what the hac model returns
    Bq = LEFT + "A" + "C" * 10 + "T" + RIGHT      # what the bacterial model returns (the truth)

    def _run(self, *, hac_reads=True, hybrid=True):
        import os
        from unittest import mock
        from validation_engine.steps import polish as P
        d = Path(tempfile.mkdtemp())
        (d / "draft.fasta").write_text(f">d\n{self.A}\n")
        tag = "hac@v5.0.0" if hac_reads else "sup@v5.0.0"
        rng = random.Random(7)
        with open(d / "r.fastq", "w") as fh:
            for i in range(160):
                r = self.Bq if i % 10 else self.A
                k = rng.randrange(len(r))
                r = r[k:] + r[:k]
                if i % 2:
                    r = _rc(r)
                fh.write(f"@r{i} RG:Z:x_dna_r10.4.1_e8.2_400bps_{tag}\n{r}\n+\n{'I' * len(r)}\n")
        calls = []

        class Proc:
            pid = 424242
            returncode = 0

            def communicate(self, timeout=None):
                return "", ""

        def popen(cmd, **kw):
            calls.append(cmd)
            wd = Path(cmd[cmd.index("-o") + 1])
            wd.mkdir(parents=True, exist_ok=True)
            seq = self.Bq if P._BACTERIAL_MODEL in cmd else self.A
            (wd / "consensus.fasta").write_text(f">c\n{seq}\n")
            return Proc()

        with mock.patch.dict(os.environ, {P._FORCE_WRAPPER_ENV: "1"}), \
                mock.patch.object(P.subprocess, "Popen", popen):
            res = P.polish_barcode("bc", d / "draft.fasta", d / "r.fastq", d / "out",
                                   bacteria=True, hac_hybrid=hybrid)
        seq = "".join(l.strip() for l in open(res.output) if not l.startswith(">"))
        return res, seq, calls

    def test_hac_reads_get_both_models_and_the_strand_rule(self):
        res, seq, calls = self._run()
        self.assertEqual(seq, self.Bq)
        self.assertEqual(len(calls), 2)
        self.assertIn("strand", res.model)

    def test_off_means_one_hac_pass(self):
        res, seq, calls = self._run(hybrid=False)
        self.assertEqual((seq, len(calls)), (self.A, 1))

    def test_sup_reads_are_untouched(self):
        res, seq, calls = self._run(hac_reads=False)
        self.assertEqual(len(calls), 1)

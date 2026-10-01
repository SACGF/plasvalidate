"""Refine and the structural pass count each read at most once round the circle.

Both align reads to the doubled sequence (sequence + sequence) so a read can run across the
origin. A tandem dimer then aligns across ~2L, and a read longer than the plasmid that starts
part-way round covers its first stretch twice, so without a cap every such read would be
counted twice there: refine's per-base depth and agreement, the structural pass's SV support
and the mean depth its circularity call compares against. Each read is capped at one pass
(span_cap = min(ref_span, L)). The caps had no test at the call site: removing either left
the suite green. These run refine_barcode and structural.analyze_barcode on reads aligned by
minimap2 for real, with no errors in them, so the expected depth is exact.

Run:  python -m unittest tests.test_one_pass_caps -v
"""

from __future__ import annotations

import random
import unittest
from pathlib import Path

from tests._support import requires_mappy, requires_numpy, temp_dir


def _random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _fastq(path: Path, reads: list[str]) -> Path:
    path.write_text("".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(reads)))
    return path


@requires_mappy
@requires_numpy
class TestRefineCountsEachReadOnce(unittest.TestCase):
    """A dimer read whose alignment is split by an indel reaches its second copy in a separate
    CIGAR operation, so without the cap it adds to every position twice, and its indel twice.
    (Within one long match NumPy's fancy-indexed += counts a repeated position once anyway,
    which is why exact dimers alone could not show it.)"""

    POS = 1000

    def setUp(self):
        self.tmp = temp_dir(self)
        self.seq = _random_seq(3000, seed=3)
        self.draft = self.tmp / "bc.draft.fasta"
        self.draft.write_text(f">bc\n{self.seq}\n")

    def _refine(self, reads: list[str]):
        from validation_engine.steps import refine

        out = self.tmp / "refine"
        out.mkdir()
        res = refine.refine_barcode("bc", self.draft, _fastq(self.tmp / "reads.fastq", reads),
                                    out, use_all_reads=True)
        refined = "".join((out / "bc.fasta").read_text().split("\n")[1:])
        return res, refined, out / "bc.fasta"

    def _inserted(self) -> str:
        """The plasmid with one extra base at POS, unlike either neighbour so the aligner
        places it exactly there."""
        seq = self.seq
        extra = next(b for b in "ACGT" if b not in (seq[self.POS - 1], seq[self.POS]))
        return seq[:self.POS] + extra + seq[self.POS:]

    def _monomers(self, n: int) -> list[str]:
        L = len(self.seq)
        return [self.seq[s:] + self.seq[:s] for s in range(0, L, L // n)][:n]

    def test_each_read_adds_one_to_each_position(self):
        from validation_engine.steps.polish import _read_base_calls

        insert_dimer = self._inserted() * 2
        res, _, refined_path = self._refine(self._monomers(5) + [insert_dimer] * 5)
        self.assertEqual(res.reads_used, 10)
        depths = {d for d, _ in _read_base_calls(refined_path).values()}
        self.assertEqual(depths, {10.0})                    # 10 reads, 10x, every position

    def test_an_insertion_in_half_the_reads_is_not_doubled_into_a_majority(self):
        # 5 of 10 reads carry the insertion, under refine's 60% bar. Counted twice on the
        # dimers it would read as 10 of 15 (67%) and be written into the plasmid.
        res, refined, _ = self._refine(self._monomers(5) + [self._inserted() * 2] * 5)
        self.assertEqual(res.inserted_bp, 0)
        self.assertEqual(refined, self.seq)


@requires_mappy
class TestStructuralCountsEachReadOnce(unittest.TestCase):
    def setUp(self):
        from validation_engine.steps import structural

        self.structural = structural
        self.tmp = temp_dir(self)
        self.seq = _random_seq(3000, seed=5)
        self.final = self.tmp / "bc.fasta"
        self.final.write_text(f">bc\n{self.seq}\n")

    def _analyse(self, reads: list[str]):
        path = _fastq(self.tmp / "reads.fastq", reads)
        return self.structural.analyze_barcode("bc", self.final, path, self.tmp / "out")

    def test_an_sv_carried_by_dimer_reads_counts_once_per_read(self):
        seq, L = self.seq, len(self.seq)
        monomers = [seq[s:] + seq[:s] for s in range(0, L, 250)]     # 12 clean molecules
        deleted = seq[:1500] + seq[1800:]                             # 300 bp deletion
        res = self._analyse(monomers + [deleted + deleted] * 4)      # 4 dimers carrying it
        self.assertEqual(res.verdict, "structural_variant")
        top = res.top
        self.assertEqual((top.kind, top.length, top.support), ("DEL", 300, 4))
        # of the reads spanning the event's ends (300 bp either side): the 4 dimers and the 12
        # monomers, less those starting inside an end's window (3 for one end, 2 for the
        # other: 13 and 14 spanning, 13.5 on average); each dimer counts once
        self.assertAlmostEqual(top.fraction, 4 / 13.5, places=3)

    def test_the_mean_depth_counts_a_dimer_once(self):
        seq = self.seq
        res = self._analyse([seq + seq] * 8 + [seq[s:] + seq[:s] for s in range(0, 3000, 375)])
        self.assertEqual(res.mean_depth, 16.0)                      # 16 reads, one turn each


if __name__ == "__main__":
    unittest.main()

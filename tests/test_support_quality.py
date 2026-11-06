"""Read-support quality (1.3.1, F4): a per-base quality from PlasValidate's own pileup.

Q = clamp(floor(-10 log10(min(1, (e + 1) / (d + 2))) + 0.5), 0, 60), with e the reads that
disagree at the base (another base, a deletion, or extra bases after it) and d the depth; Q0
where there are no reads or the base isn't A, C, G or T. The mean goes through the error
probabilities, as the reads' mean quality does. It is written only onto the bases its track
was made on.

Run:  python -m unittest tests.test_support_quality -v
"""

from __future__ import annotations

import math
import shutil
import tempfile
import unittest
from pathlib import Path

from validation_engine import support_quality as sq
from validation_engine.export import export_barcode
from validation_engine.fastq import mean_quality

BC = "barcode01"


def _track(run_dir: Path, rows, *, status="ok", reads_used=500, ins_col=True,
           folder="13_support") -> Path:
    """Write a support track of *rows* ``(base, depth, count, ins)`` (the other reads put on
    the next base round) and its summary row."""
    d = run_dir / folder
    d.mkdir(parents=True, exist_ok=True)
    head = "pos\tbase\tdepth\tA\tC\tG\tT\tmd" + ("\tins" if ins_col else "") + "\n"
    lines = []
    for i, (base, depth, count, ins) in enumerate(rows):
        counts = dict.fromkeys("ACGT", 0)
        if base in counts:
            counts[base] = count
            other = "ACGT"[("ACGT".index(base) + 1) % 4]
            counts[other] = depth - count
        cells = [str(i), base, str(depth), *(str(counts[b]) for b in "ACGT"), "0"]
        if ins_col:
            cells.append(str(ins))
        lines.append("\t".join(cells))
    (d / f"{BC}.base_support.tsv").write_text(head + "\n".join(lines) + "\n")
    (d / "support_summary.tsv").write_text(
        "barcode\tlength\treads_total\treads_used\tmean_depth\tstatus\n"
        f"{BC}\t{len(rows)}\t1000\t{reads_used}\t100\t{status}\n")
    return d / f"{BC}.base_support.tsv"


class BaseQualityTest(unittest.TestCase):
    def test_all_reads_agreeing_at_2000x_is_q33(self):
        self.assertEqual(sq.base_quality("A", 2000, 2000, 0), 33)

    def test_20x_is_q13(self):
        self.assertEqual(sq.base_quality("C", 20, 20, 0), 13)

    def test_mismatches_deletions_and_insertions_each_lower_it(self):
        clean = sq.base_quality("G", 100, 100, 0)
        self.assertEqual(clean, 20)
        # another base or a deletion: both are depth less the delivered base's count
        self.assertLess(sq.base_quality("G", 100, 90, 0), clean)
        self.assertEqual(sq.base_quality("G", 100, 90, 0), 10)     # (10+1)/102
        # extra bases after it
        self.assertLess(sq.base_quality("G", 100, 100, 10), clean)
        self.assertEqual(sq.base_quality("G", 100, 100, 10), 10)

    def test_p_above_one_clamps_to_q0(self):
        self.assertEqual(sq.base_quality("T", 10, 0, 20), 0)

    def test_no_reads_or_not_a_base_is_q0(self):
        self.assertEqual(sq.base_quality("A", 0, 0, 0), 0)
        self.assertEqual(sq.base_quality("N", 100, 0, 0), 0)
        self.assertEqual(sq.base_quality("R", 100, 50, 0), 0)

    def test_the_fastq_guard_is_q60(self):
        self.assertEqual(sq.base_quality("A", 10 ** 8, 10 ** 8, 0), 60)

    def test_lower_case_is_a_base(self):
        self.assertEqual(sq.base_quality("a", 20, 20, 0), 13)


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)


class ForSequenceTest(_Tmp):
    def test_the_qualities_and_their_mean(self):
        _track(self.root, [("A", 2000, 2000, 0), ("C", 20, 20, 0), ("G", 0, 0, 0)])
        qual, mean = sq.for_sequence(self.root, BC, "ACG")
        self.assertEqual(qual, chr(33 + 33) + chr(33 + 13) + chr(33))
        # the mean is over error probabilities: -10 log10(mean(10^(-Q/10)))
        want = -10 * math.log10((10 ** -3.3 + 10 ** -1.3 + 1) / 3)
        self.assertAlmostEqual(mean, round(want, 1))
        self.assertEqual(mean, round(mean_quality(qual), 1))

    def test_a_track_of_other_bases_gives_none(self):
        _track(self.root, [("A", 20, 20, 0), ("C", 20, 20, 0)])
        self.assertIsNone(sq.for_sequence(self.root, BC, "AG"))
        self.assertIsNone(sq.for_sequence(self.root, BC, "ACA"))

    def test_no_track_or_a_support_step_without_reads_gives_none(self):
        self.assertIsNone(sq.for_sequence(self.root, BC, "AC"))
        _track(self.root, [("A", 20, 20, 0), ("C", 20, 20, 0)], reads_used=0)
        self.assertIsNone(sq.for_sequence(self.root, BC, "AC"))
        _track(self.root, [("A", 20, 20, 0), ("C", 20, 20, 0)], status="no_reads")
        self.assertIsNone(sq.for_sequence(self.root, BC, "AC"))

    def test_a_track_without_the_ins_column_counts_none(self):
        _track(self.root, [("A", 20, 20, 0)], ins_col=False)
        self.assertEqual(sq.for_sequence(self.root, BC, "A")[0], chr(33 + 13))

    def test_a_command_line_run_folder(self):
        _track(self.root, [("A", 20, 20, 0)], folder=f"barcodes/{BC}/13_support")
        self.assertIsNotNone(sq.for_sequence(self.root, BC, "A"))


class ExportFastqTest(_Tmp):
    def _seq(self, seq):
        (self.root / "09_polish").mkdir(exist_ok=True)
        (self.root / "09_polish" / f"{BC}.fasta").write_text(f">x\n{seq}\n")

    def test_written_beside_the_fasta_with_its_bases(self):
        seq = "ACGT" * 40
        self._seq(seq)
        _track(self.root, [(b, 100, 99, 0) for b in seq])
        out = self.root / "out"
        out.mkdir()
        res = export_barcode(self.root, BC, "My Sample", out)
        self.assertEqual(res.files[:2], ["My_Sample.final.fasta", "My_Sample.final.fastq"])
        lines = (out / "My_Sample.final.fastq").read_text().splitlines()
        self.assertEqual(lines[0], "@My_Sample quality=read-support")
        fasta = "".join(l for l in (out / "My_Sample.final.fasta").read_text().splitlines()
                        if not l.startswith(">"))
        self.assertEqual(lines[1], fasta)
        self.assertEqual(lines[2], "+")
        self.assertEqual(len(lines[3]), len(seq))
        self.assertEqual(len(lines), 4)

    def test_not_written_without_a_matching_track(self):
        self._seq("ACGT" * 40)
        _track(self.root, [(b, 100, 99, 0) for b in "ACGA" * 40])
        out = self.root / "out"
        out.mkdir()
        res = export_barcode(self.root, BC, "s", out)
        self.assertEqual(res.files[0], "s.final.fasta")
        self.assertNotIn("s.final.fastq", res.files)         # (its dot plot may follow)
        self.assertFalse((out / "s.final.fastq").exists())


if __name__ == "__main__":
    unittest.main()

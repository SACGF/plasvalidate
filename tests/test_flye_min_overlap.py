"""Flye's own minimum overlap can be as long as the plasmid; then use the predicted size.

Flye sets its minimum read overlap to the reads' N90 rounded to the nearest 1,000 bp. Given
whole-plasmid reads, N90 sits just under the plasmid's length, so for a plasmid whose length
ends in 500 to 999 bp the rounding goes past the plasmid itself: no two reads of the circle can
overlap that much, and Flye assembles nothing. In the Flye-first benchmark that emptied 40 of
the 43 runs where it happened; FBC24981 barcode53 (3,792 bp) got a 4,000 bp overlap and no
assembly, and the same reads at 3,000 bp gave the 3,792 bp circle.

Where Flye's own overlap would be at least 90% of the predicted size, PlasValidate now sets it
to 80% of the predicted size (never under Flye's floor of 1,000).
If that run gives no circle of about the predicted size, Flye runs again with its own setting,
and the run that has one is kept.

Run:  python -m unittest tests.test_flye_min_overlap -v
"""

from __future__ import annotations

import unittest
from pathlib import Path

import validation_engine.steps.assemble as assemble_step
from validation_engine.fastq import FastqRecord, open_text, write_record
from validation_engine.steps.assemble import (
    assemble_barcode, flye_auto_overlap, flye_min_overlap,
)
from tests._support import temp_dir


def _reads(path: Path, lengths) -> Path:
    with open_text(path, "wt") as fh:
        for i, n in enumerate(lengths):
            write_record(fh, FastqRecord(f"@r{i}", "A" * n, "+", "I" * n))
    return path


class TestTheOverlap(unittest.TestCase):
    def test_flyes_own_overlap_is_the_n90_rounded_to_1000(self):
        self.assertEqual(flye_auto_overlap([4644] * 60), 5000)
        self.assertEqual(flye_auto_overlap([3400] * 60), 3000)
        self.assertEqual(flye_auto_overlap([800] * 60), 1000)          # Flye's floor
        self.assertEqual(flye_auto_overlap([12000] * 60), 10000)       # and its ceiling
        # N90: the length at which the longest reads first pass 90% of the bases
        self.assertEqual(flye_auto_overlap([9000] * 9 + [2000] * 10), 2000)

    def test_capped_when_flye_would_ask_for_about_the_whole_plasmid(self):
        reads = _reads(temp_dir(self) / "r.fastq", [4650] * 60)
        self.assertEqual(flye_min_overlap(reads, 4690), 3752)          # Flye's own: 5,000

    def test_left_to_flye_when_its_overlap_fits_inside_the_plasmid(self):
        reads = _reads(temp_dir(self) / "r.fastq", [4650] * 30 + [2600] * 60)
        self.assertEqual(flye_auto_overlap([4650] * 30 + [2600] * 60), 3000)
        self.assertIsNone(flye_min_overlap(reads, 4690))                # 3,000 < 0.9 x 4,690

    def test_never_under_flyes_floor(self):
        reads = _reads(temp_dir(self) / "r.fastq", [2600] * 60)
        self.assertEqual(flye_min_overlap(reads, 1100), 1000)          # not 880

    def test_no_predicted_size_leaves_it_to_flye(self):
        reads = _reads(temp_dir(self) / "r.fastq", [4650] * 60)
        self.assertIsNone(flye_min_overlap(reads, None))


class TestTheRetry(unittest.TestCase):
    """Flye is mocked: each call writes the contigs the test scripts for it."""

    def _run(self, reads_lengths, predicted, plan):
        tmp = temp_dir(self)
        reads = _reads(tmp / "reads.fastq", reads_lengths)
        calls = []

        class _Proc:
            returncode = 0

            def communicate(self, timeout=None):
                return "", None

        def _popen(cmd, **kwargs):
            out = Path(cmd[cmd.index("--out-dir") + 1])
            calls.append(cmd)
            out.mkdir(parents=True, exist_ok=True)
            contigs = plan[len(calls) - 1]
            if contigs:
                (out / "assembly_info.txt").write_text(
                    "#seq_name\tlength\tcov.\tcirc.\n"
                    + "".join(f"contig_{i}\t{n}\t60\t{'Y' if c else 'N'}\n"
                              for i, (n, c) in enumerate(contigs)))
                (out / "assembly.fasta").write_text(
                    "".join(f">contig_{i}\n{'A' * n}\n" for i, (n, _) in enumerate(contigs)))
            return _Proc()

        orig = assemble_step.subprocess.Popen
        assemble_step.subprocess.Popen = _popen
        try:
            res = assemble_barcode("bc01", reads, tmp / "asm", predicted=predicted,
                                   deconcat_reads=False)
        finally:
            assemble_step.subprocess.Popen = orig
        return res, calls, tmp / "asm" / "bc01"

    @staticmethod
    def _overlap(cmd):
        return int(cmd[cmd.index("--min-overlap") + 1]) if "--min-overlap" in cmd else None

    def test_a_capped_run_that_assembles_the_plasmid_is_kept(self):
        res, calls, _ = self._run([4650] * 60, 4690, [[(4690, True)]])
        self.assertEqual([self._overlap(c) for c in calls], [3752])
        self.assertEqual([(c.length, c.circular) for c in res.contigs], [(4690, True)])

    def test_a_capped_run_with_no_plasmid_falls_back_to_flyes_own_setting(self):
        res, calls, bc_dir = self._run([4650] * 60, 4690, [[], [(4690, True)]])
        self.assertEqual([self._overlap(c) for c in calls], [3752, None])
        self.assertEqual([(c.length, c.circular) for c in res.contigs], [(4690, True)])
        # the kept run is where the rest of the pipeline looks for it
        self.assertEqual(res.output, bc_dir / "assembly.fasta")
        self.assertIn("contig_0\t4690", (bc_dir / "assembly_info.txt").read_text())

    def test_the_capped_run_stays_when_the_retry_does_no_better(self):
        res, calls, bc_dir = self._run([4650] * 60, 4690, [[(9380, True)], []])
        self.assertEqual(len(calls), 2)
        self.assertEqual([c.length for c in res.contigs], [9380])
        self.assertEqual(res.output, bc_dir / "assembly.fasta")

    def test_no_cap_means_one_ordinary_run(self):
        res, calls, _ = self._run([4650] * 30 + [2600] * 60, 4690, [[(4690, True)]])
        self.assertEqual([self._overlap(c) for c in calls], [None])


if __name__ == "__main__":
    unittest.main()

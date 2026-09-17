"""Unit tests for the de-concatenation step (validation_engine/steps/deconcat.py).

These are pure-stdlib tests: they run under a bare Python (no mappy, Flye, medaka,
etc.) by monkeypatching the two module-level seams that would import mappy --
``deconcat._identity`` and ``deconcat._trim_terminal_redundancy`` -- with plain
lambdas (the house monkeypatch style from test_fallback_assembly.py). The pure
classifier short-circuits (predicted None/0, empty seq) need no patch, and the
file-writing / FASTA helpers are exercised directly against tmpdir FASTAs.

Covered:
  * deconcatenate  -- short-circuits, clean 2x/3x collapse, identity-too-low,
                      period-out-of-tolerance, the trimmed overshoot path, and
                      the exact tolerance/identity boundaries ('<=' and '>=')
  * write_summaries -- both TSV outputs incl. None (absent) rows
  * deconcat_subassembly -- real FASTA round-trip, the collapse-write path (the
                      shorter unit is written, not the input), + missing-file
  * run            -- both FileNotFoundError guards, a tool-free happy path, and
                      the parallel (processes>1) branch with sorted output
  * _longest_seq   -- picks the longer record; '' when there are no records
  * DeconcatResult -- the .status property mirrors .action

Run:  python -m unittest tests.test_deconcat -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from validation_engine.steps import deconcat
from validation_engine.steps.deconcat import (
    DeconcatResult,
    deconcat_subassembly,
    deconcatenate,
    write_summaries,
    _longest_seq,
)


def _dna(n: int, seed: int) -> str:
    """Deterministic DNA string of length *n*."""
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _write_fasta(directory: Path, name: str, records: list[tuple[str, str]]) -> Path:
    """Write a (multi-record) FASTA and return its path."""
    path = directory / name
    with open(path, "w", encoding="utf-8") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
    return path


# --------------------------------------------------------------------------
# 1. deconcatenate: the pure classifier + monkeypatched collapse/trim seams
# --------------------------------------------------------------------------
class TestDeconcatenate(unittest.TestCase):
    def setUp(self):
        # Preserve the real seams so an accidental mappy import can never happen.
        self._orig_identity = deconcat._identity
        self._orig_trim = deconcat._trim_terminal_redundancy

    def tearDown(self):
        deconcat._identity = self._orig_identity
        deconcat._trim_terminal_redundancy = self._orig_trim

    # --- 1. short-circuits (no patch needed: never reach the seams) ---------
    def test_predicted_none_is_unchanged(self):
        seq = _dna(3000, 1)
        self.assertEqual(deconcatenate(seq, None), (seq, 1, "unchanged"))

    def test_predicted_zero_is_unchanged(self):
        seq = _dna(3000, 2)
        self.assertEqual(deconcatenate(seq, 0), (seq, 1, "unchanged"))

    def test_empty_sequence_is_unchanged(self):
        self.assertEqual(deconcatenate("", 3000), ("", 1, "unchanged"))

    # --- 2/3. clean tandem collapse (identity forced high) ------------------
    def test_clean_2x_collapse(self):
        deconcat._identity = lambda a, b: 1.0
        seq = _dna(6000, 33)
        self.assertEqual(deconcatenate(seq, 3000), (seq[:3000], 2, "collapsed"))

    def test_clean_3x_collapse(self):
        deconcat._identity = lambda a, b: 1.0
        seq = _dna(9000, 34)
        self.assertEqual(deconcatenate(seq, 3000), (seq[:3000], 3, "collapsed"))

    # --- 2b/3b. exact boundaries (lock '<=' and '>=', not '<'/'>') ----------
    def test_period_error_exactly_at_tolerance_still_collapses(self):
        # length 7200, predicted 3000 -> k = round(2.4) = 2, period = 3600.
        # abs(3600-3000)/3000 == 0.2 == size_tol, so '<=' must still collapse.
        deconcat._identity = lambda a, b: 1.0
        seq = _dna(7200, 38)
        self.assertEqual(deconcatenate(seq, 3000), (seq[:3600], 2, "collapsed"))

    def test_identity_exactly_at_min_still_collapses(self):
        # _identity returns exactly min_identity (0.85) -> '>=' must collapse.
        deconcat._identity = lambda a, b: 0.85
        seq = _dna(6000, 39)
        self.assertEqual(deconcatenate(seq, 3000), (seq[:3000], 2, "collapsed"))

    # --- 4. clean period but identity too low -> falls through --------------
    def test_identity_too_low_falls_through(self):
        deconcat._identity = lambda a, b: 0.0
        deconcat._trim_terminal_redundancy = lambda s, p, **kw: None
        seq = _dna(6000, 35)
        self.assertEqual(deconcatenate(seq, 3000), (seq, 1, "unchanged"))

    # --- 5. period out of tolerance -> collapse skipped entirely ------------
    def test_period_out_of_tolerance_is_unchanged(self):
        # k = round(7500/3000) = 2, period = 3750, 25% off > size_tol 0.2.
        # _identity must NOT be consulted; make it explode to prove it.
        def _boom(a, b):  # pragma: no cover - asserted not to run
            raise AssertionError("_identity should not be called for a bad period")

        deconcat._identity = _boom
        deconcat._trim_terminal_redundancy = lambda s, p, **kw: None
        seq = _dna(7500, 36)
        self.assertEqual(deconcatenate(seq, 3000), (seq, 1, "unchanged"))

    # --- 6. terminal-redundancy trim path -----------------------------------
    def test_trimmed_overshoot_path(self):
        # length 3100, predicted 3000 -> k = 1, so no clean tandem is tried;
        # the trim seam returns a shortened sequence -> action "trimmed".
        seq = _dna(3100, 37)
        deconcat._trim_terminal_redundancy = lambda s, p, **kw: s[:3050]
        self.assertEqual(deconcatenate(seq, 3000), (seq[:3050], 1, "trimmed"))


# --------------------------------------------------------------------------
# 2. write_summaries: both TSV outputs, including absent (None) rows
# --------------------------------------------------------------------------
class TestWriteSummaries(unittest.TestCase):
    def test_writes_both_summaries_with_none_rows(self):
        out = Path(tempfile.mkdtemp())
        results = [
            DeconcatResult("barcode01", 6000, 3000, 2, "collapsed", True, None),
            DeconcatResult("barcode02", None, None, 1, "unchanged", False, None),
        ]
        write_summaries(out, results)

        # .status property mirrors .action.
        self.assertEqual(results[0].status, "collapsed")

        deconcat_lines = (out / deconcat.SUMMARY_FILENAME).read_text().splitlines()
        self.assertEqual(
            deconcat_lines,
            [
                "subassembly\tlength_before\tlength_after\tcopies\tstatus",
                "barcode01\t6000\t3000\t2\tcollapsed",
                "barcode02\t\t\t1\tunchanged",
            ],
        )

        assembly_lines = (out / deconcat.ASSEMBLY_SUMMARY).read_text().splitlines()
        self.assertEqual(
            assembly_lines,
            [
                "barcode\tn_contigs\tlength\tcircular",
                "barcode01\t1\t3000\tyes",
                "barcode02\t0\t\tno",
            ],
        )


# --------------------------------------------------------------------------
# 3. deconcat_subassembly: real FASTA round-trip + missing file
# --------------------------------------------------------------------------
class TestDeconcatSubassembly(unittest.TestCase):
    def setUp(self):
        # Preserve the real seams so an accidental mappy import can never happen.
        self._orig_identity = deconcat._identity
        self._orig_trim = deconcat._trim_terminal_redundancy

    def tearDown(self):
        deconcat._identity = self._orig_identity
        deconcat._trim_terminal_redundancy = self._orig_trim

    def test_collapse_writes_shorter_unit_not_input(self):
        # Drive the collapse-write integration: the SHORTER collapsed unit must be
        # what gets wrapped and written, and copies/length_after must flow out.
        deconcat._identity = lambda a, b: 1.0
        d = Path(tempfile.mkdtemp())
        out_dir = Path(tempfile.mkdtemp())
        unit = _dna(3000, 72)
        seq = unit + unit  # 6000bp genuine tandem repeat
        fasta = _write_fasta(d, "in.fasta", [("contig_1", seq)])

        res = deconcat_subassembly("sampleC", fasta, 3000, True, out_dir)

        self.assertEqual(res.length_before, 6000)
        self.assertEqual(res.length_after, 3000)
        self.assertEqual(res.copies, 2)
        self.assertEqual(res.action, "collapsed")
        self.assertTrue(res.circular)

        out_fasta = out_dir / "sampleC" / "assembly.fasta"
        self.assertEqual(res.output, out_fasta)
        self.assertTrue(out_fasta.exists())

        lines = out_fasta.read_text().splitlines()
        self.assertEqual(lines[0], ">sampleC")
        body = "".join(lines[1:])
        self.assertEqual(body, unit)          # the 3000bp unit ...
        self.assertNotEqual(body, seq)        # ... NOT the 6000bp input

    def test_roundtrip_writes_wrapped_fasta(self):
        d = Path(tempfile.mkdtemp())
        out_dir = Path(tempfile.mkdtemp())
        seq = _dna(3100, 71)
        fasta = _write_fasta(d, "in.fasta", [("contig_1", seq)])

        # predicted_size=None -> deconcatenate short-circuits, no mappy touched.
        res = deconcat_subassembly("sampleA", fasta, None, True, out_dir)

        self.assertIsInstance(res, DeconcatResult)
        self.assertEqual(res.subname, "sampleA")
        self.assertEqual(res.length_before, len(seq))
        self.assertEqual(res.length_after, len(seq))
        self.assertEqual(res.copies, 1)
        self.assertEqual(res.action, "unchanged")
        self.assertTrue(res.circular)

        expected_out = out_dir / "sampleA" / "assembly.fasta"
        self.assertEqual(res.output, expected_out)
        self.assertTrue(expected_out.exists())

        # File is 80-col wrapped and round-trips to the original sequence.
        lines = expected_out.read_text().splitlines()
        self.assertEqual(lines[0], ">sampleA")
        body = lines[1:]
        self.assertTrue(all(len(ln) <= 80 for ln in body))
        self.assertTrue(any(len(ln) == 80 for ln in body))  # actually wrapped
        self.assertEqual("".join(body), seq)

    def test_collapse_marks_linear_input_circular(self):
        # A genuine tandem multimer reported LINEAR by the assembler must come out
        # circular once collapsed to its monomer.
        deconcat._identity = lambda a, b: 1.0
        d = Path(tempfile.mkdtemp())
        out_dir = Path(tempfile.mkdtemp())
        unit = _dna(3000, 82)
        fasta = _write_fasta(d, "in.fasta", [("contig_1", unit + unit)])

        res = deconcat_subassembly("linCollapse", fasta, 3000, False, out_dir)

        self.assertEqual(res.action, "collapsed")
        self.assertTrue(res.circular)          # flipped from the linear input

    def test_trim_marks_linear_input_circular(self):
        # A terminal-redundant overshoot reported LINEAR must come out circular
        # once the redundant seam is trimmed.
        deconcat._trim_terminal_redundancy = lambda s, p, **kw: s[:3000]
        d = Path(tempfile.mkdtemp())
        out_dir = Path(tempfile.mkdtemp())
        fasta = _write_fasta(d, "in.fasta", [("contig_1", _dna(3100, 83))])

        res = deconcat_subassembly("linTrim", fasta, 3000, False, out_dir)

        self.assertEqual(res.action, "trimmed")
        self.assertTrue(res.circular)          # flipped from the linear input

    def test_unchanged_preserves_linear_flag(self):
        # No collapse/trim -> the incoming circular flag is untouched.
        d = Path(tempfile.mkdtemp())
        out_dir = Path(tempfile.mkdtemp())
        fasta = _write_fasta(d, "in.fasta", [("contig_1", _dna(3000, 84))])

        res = deconcat_subassembly("unch", fasta, None, False, out_dir)

        self.assertEqual(res.action, "unchanged")
        self.assertFalse(res.circular)

    def test_missing_fasta_yields_none_fields(self):
        out_dir = Path(tempfile.mkdtemp())
        missing = Path(tempfile.mkdtemp()) / "does_not_exist.fasta"
        self.assertFalse(missing.exists())

        res = deconcat_subassembly("sampleB", missing, 3000, False, out_dir)

        self.assertIsNone(res.length_before)
        self.assertIsNone(res.length_after)
        self.assertIsNone(res.output)
        self.assertEqual(res.copies, 1)
        self.assertEqual(res.action, "unchanged")
        self.assertFalse(res.circular)
        # Nothing should have been written for an absent input.
        self.assertFalse((out_dir / "sampleB").exists())


# --------------------------------------------------------------------------
# 4. _longest_seq: picks the longer record; '' on no records
# --------------------------------------------------------------------------
class TestLongestSeq(unittest.TestCase):
    def test_returns_longer_of_two_records(self):
        d = Path(tempfile.mkdtemp())
        short = _dna(120, 5)
        long = _dna(400, 6)
        fasta = _write_fasta(d, "multi.fasta", [("a", short), ("b", long)])
        self.assertEqual(_longest_seq(fasta), long)

    def test_empty_file_returns_empty_string(self):
        d = Path(tempfile.mkdtemp())
        empty = d / "empty.fasta"
        empty.write_text("", encoding="utf-8")
        self.assertEqual(_longest_seq(empty), "")


# --------------------------------------------------------------------------
# 5. run: guard clauses + a tool-free (predicted_size=None) happy path
# --------------------------------------------------------------------------
class TestRun(unittest.TestCase):
    def setUp(self):
        # Preserve the real seams so an accidental mappy import can never happen.
        self._orig_identity = deconcat._identity
        self._orig_trim = deconcat._trim_terminal_redundancy

    def tearDown(self):
        deconcat._identity = self._orig_identity
        deconcat._trim_terminal_redundancy = self._orig_trim

    @staticmethod
    def _write_summary(assemble_dir: Path, rows: list[tuple[str, int, str]]) -> None:
        text = "barcode\tn_contigs\tlength\tcircular\n" + "".join(
            f"{name}\t1\t{length}\t{circ}\n" for name, length, circ in rows
        )
        (assemble_dir / deconcat.ASSEMBLY_SUMMARY).write_text(text, encoding="utf-8")

    @staticmethod
    def _write_sizes(path: Path, names: list[str]) -> None:
        # Empty size cells -> read_predicted_sizes maps each to None (no mappy).
        text = "barcode\tpredicted_size\n" + "".join(f"{n}\t\n" for n in names)
        path.write_text(text, encoding="utf-8")

    def test_missing_assembly_summary_raises(self):
        assemble_dir = Path(tempfile.mkdtemp())  # no assembly_summary.tsv present
        sizes_path = Path(tempfile.mkdtemp()) / "predicted_sizes.tsv"
        out_dir = Path(tempfile.mkdtemp())
        self.assertFalse((assemble_dir / deconcat.ASSEMBLY_SUMMARY).exists())
        with self.assertRaises(FileNotFoundError):
            deconcat.run(assemble_dir, sizes_path, out_dir)

    def test_missing_sizes_path_raises(self):
        assemble_dir = Path(tempfile.mkdtemp())
        # Summary present so the first guard passes and the second one fires.
        self._write_summary(assemble_dir, [("sampleA", 3100, "yes")])
        sizes_path = Path(tempfile.mkdtemp()) / "does_not_exist.tsv"
        out_dir = Path(tempfile.mkdtemp())
        self.assertFalse(sizes_path.exists())
        with self.assertRaises(FileNotFoundError):
            deconcat.run(assemble_dir, sizes_path, out_dir)

    def test_happy_path_writes_both_summaries(self):
        assemble_dir = Path(tempfile.mkdtemp())
        out_dir = Path(tempfile.mkdtemp())
        seq = _dna(3100, 91)
        sub_dir = assemble_dir / "sampleA"
        sub_dir.mkdir()
        _write_fasta(sub_dir, "assembly.fasta", [("contig_1", seq)])
        self._write_summary(assemble_dir, [("sampleA", 3100, "yes")])
        sizes_path = assemble_dir / "predicted_sizes.tsv"
        self._write_sizes(sizes_path, ["sampleA"])

        results = deconcat.run(assemble_dir, sizes_path, out_dir)

        self.assertEqual(len(results), 1)
        r = results[0]
        self.assertEqual(r.subname, "sampleA")
        self.assertEqual(r.action, "unchanged")
        self.assertEqual(r.copies, 1)
        self.assertEqual(r.length_before, 3100)
        self.assertEqual(r.length_after, 3100)
        self.assertTrue(r.circular)

        deconcat_lines = (out_dir / deconcat.SUMMARY_FILENAME).read_text().splitlines()
        self.assertEqual(
            deconcat_lines,
            [
                "subassembly\tlength_before\tlength_after\tcopies\tstatus",
                "sampleA\t3100\t3100\t1\tunchanged",
            ],
        )
        assembly_lines = (out_dir / deconcat.ASSEMBLY_SUMMARY).read_text().splitlines()
        self.assertEqual(
            assembly_lines,
            [
                "barcode\tn_contigs\tlength\tcircular",
                "sampleA\t1\t3100\tyes",
            ],
        )
        self.assertTrue((out_dir / "sampleA" / "assembly.fasta").exists())

    def test_parallel_path_writes_all_rows_sorted(self):
        # Drive the processes>1 / imap_unordered / results.sort branch (stdlib mp,
        # deterministic: predicted None so workers never import mappy).
        assemble_dir = Path(tempfile.mkdtemp())
        out_dir = Path(tempfile.mkdtemp())
        specs = [("sampleA", 3100, "yes", 100), ("sampleB", 3200, "no", 101)]
        for name, length, _circ, seed in specs:
            sub = assemble_dir / name
            sub.mkdir()
            _write_fasta(sub, "assembly.fasta", [("c", _dna(length, seed))])
        self._write_summary(assemble_dir, [(n, ln, c) for n, ln, c, _ in specs])
        sizes_path = assemble_dir / "predicted_sizes.tsv"
        self._write_sizes(sizes_path, ["sampleA", "sampleB"])

        results = deconcat.run(assemble_dir, sizes_path, out_dir, processes=2)

        # run() sorts the (unordered) parallel results by subname.
        self.assertEqual([r.subname for r in results], ["sampleA", "sampleB"])
        self.assertEqual({r.length_before for r in results}, {3100, 3200})
        self.assertTrue(all(r.action == "unchanged" for r in results))

        assembly_lines = (out_dir / deconcat.ASSEMBLY_SUMMARY).read_text().splitlines()
        self.assertEqual(
            assembly_lines,
            [
                "barcode\tn_contigs\tlength\tcircular",
                "sampleA\t1\t3100\tyes",
                "sampleB\t1\t3200\tno",
            ],
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)

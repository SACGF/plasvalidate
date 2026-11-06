"""Unit tests for the de-concatenation step (validation_engine/steps/deconcat.py).

These are pure-stdlib tests: they run under a bare Python (no mappy, Flye, medaka,
etc.) by monkeypatching the module-level seams that would import mappy --
``deconcat._identity``, ``deconcat._trim_terminal_redundancy`` and
``deconcat._self_offsets`` -- with plain lambdas (the house monkeypatch style from
test_fallback_assembly.py); only the synthetic-contig class needs mappy. The pure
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
  * the measured period -- the cut chooser on given offsets, the branch rules, and
                      (with mappy) synthetic contigs: whole multimers cut as before,
                      1.8 copies, and spirals with an extra repeat copy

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
        # Nothing recurs at the predicted size -> the equal split, as before the
        # measured period (tested on its own below); keeps these tests free of mappy.
        self._orig_offsets = deconcat._self_offsets
        deconcat._self_offsets = lambda seq, predicted, size_tol: []

    def tearDown(self):
        deconcat._identity = self._orig_identity
        deconcat._trim_terminal_redundancy = self._orig_trim
        deconcat._self_offsets = self._orig_offsets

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
        # Nothing recurs at the predicted size -> the equal split, as before the
        # measured period (tested on its own below); keeps these tests free of mappy.
        self._orig_offsets = deconcat._self_offsets
        deconcat._self_offsets = lambda seq, predicted, size_tol: []

    def tearDown(self):
        deconcat._identity = self._orig_identity
        deconcat._trim_terminal_redundancy = self._orig_trim
        deconcat._self_offsets = self._orig_offsets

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
        # Nothing recurs at the predicted size -> the equal split, as before the
        # measured period (tested on its own below); keeps these tests free of mappy.
        self._orig_offsets = deconcat._self_offsets
        deconcat._self_offsets = lambda seq, predicted, size_tol: []

    def tearDown(self):
        deconcat._identity = self._orig_identity
        deconcat._trim_terminal_redundancy = self._orig_trim
        deconcat._self_offsets = self._orig_offsets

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


# --------------------------------------------------------------------------
# 7. The measured period: the cut chooser and the branch rules (no mappy)
# --------------------------------------------------------------------------
class TestMeasuredCuts(unittest.TestCase):
    def test_commonest_spacing_wins_and_cuts_come_earliest_first(self):
        offsets = [(6000, 3000), (6002, 500), (6001, 1000), (5500, 0), (5501, 200)]
        self.assertEqual(deconcat._measured_cuts(offsets, 5600),
                         [(6002, 500), (6001, 1000), (6000, 3000)])

    def test_a_tie_goes_to_the_spacing_nearest_the_predicted_size(self):
        offsets = [(5000, 0), (5001, 500), (6000, 1000), (6001, 1500)]
        self.assertEqual(deconcat._measured_cuts(offsets, 5900), [(6000, 1000), (6001, 1500)])

    def test_one_cut_per_start(self):
        self.assertEqual(deconcat._measured_cuts([(6000, 10), (6003, 10)], 6000), [(6000, 10)])

    def test_no_offsets_no_cuts(self):
        self.assertEqual(deconcat._measured_cuts([], 6000), [])


class TestMeasuredBranch(unittest.TestCase):
    def setUp(self):
        self._orig = (deconcat._identity, deconcat._trim_terminal_redundancy,
                      deconcat._self_offsets)
        deconcat._trim_terminal_redundancy = lambda s, p, **kw: None

    def tearDown(self):
        (deconcat._identity, deconcat._trim_terminal_redundancy,
         deconcat._self_offsets) = self._orig

    def test_start_recurring_at_an_equal_share_keeps_the_equal_split(self):
        # 13,000 bp, predicted 6,000: k = 2, share 6,500. The start recurs at 6,500, so the
        # first share is cut, as before, although another spacing is commoner elsewhere.
        deconcat._identity = lambda a, b: 1.0
        deconcat._self_offsets = lambda s, p, t: [(6500, 0)] + [(6000, x) for x in range(500, 4000, 500)]
        seq = _dna(13000, 40)
        self.assertEqual(deconcatenate(seq, 6000), (seq[:6500], 2, "collapsed"))

    def test_spacing_off_the_equal_share_cuts_one_measured_turn(self):
        deconcat._identity = lambda a, b: 1.0
        deconcat._self_offsets = lambda s, p, t: [(7000, 900), (7001, 1400), (4500, 0)]
        seq = _dna(16000, 41)
        self.assertEqual(deconcatenate(seq, 6800), (seq[900:7900], 2, "collapsed"))

    def test_a_failed_measured_cut_never_falls_back_to_the_equal_split(self):
        seen = []

        def ident(a, b):
            seen.append(len(a))
            return 0.0

        deconcat._identity = ident
        deconcat._self_offsets = lambda s, p, t: [(7000, 0), (7000, 300)]
        seq = _dna(13000, 42)
        self.assertEqual(deconcatenate(seq, 6800), (seq, 1, "unchanged"))
        self.assertNotIn(6500, seen)       # the off-size equal share is never tried
        self.assertEqual(len(seen), 2)     # one try per measured cut

    def test_a_partial_next_copy_is_compared_over_what_overlaps(self):
        pairs = []

        def ident(a, b):
            pairs.append((len(a), len(b)))
            return 1.0

        deconcat._identity = ident
        deconcat._self_offsets = lambda s, p, t: [(3631, 0)]
        seq = _dna(6588, 43)               # 1.8 copies of 3,631
        self.assertEqual(deconcatenate(seq, 3624), (seq[:3631], 2, "collapsed"))
        self.assertEqual(pairs, [(2957, 2957)])


# --------------------------------------------------------------------------
# 8. The measured period on synthetic contigs (real mappy)
# --------------------------------------------------------------------------
try:
    import mappy  # noqa: F401
    HAVE_MAPPY = True
except ImportError:  # pragma: no cover - the conda env has it
    HAVE_MAPPY = False


def _mutate(seq: str, n: int, seed: int) -> str:
    """*n* scattered substitutions, as polished copies of one plasmid differ."""
    rng = random.Random(seed)
    s = list(seq)
    for i in rng.sample(range(len(s)), n):
        s[i] = "ACGT"[("ACGT".index(s[i]) + 1) % 4]
    return "".join(s)


def _legacy(seq: str, predicted: int):
    """The 1.3.1 rule for a whole multimer: the first of k equal shares."""
    k = round(len(seq) / predicted)
    return seq[: round(len(seq) / k)], k, "collapsed"


@unittest.skipUnless(HAVE_MAPPY, "mappy not installed")
class TestSyntheticContigs(unittest.TestCase):
    """A = 3,000 bp of backbone, R = a 1,500 bp direct repeat: the plasmid is A R R
    (6,000 bp). A turn with an extra R is 7,500 bp, outside the 20% size tolerance."""

    A = _dna(3000, 50)
    R = _dna(1500, 51)
    P = A + R + R
    EXTRA = A + R + R + R

    def assertIsRotation(self, unit, plasmid):
        self.assertEqual(len(unit), len(plasmid))
        self.assertIn(unit, plasmid + plasmid)

    def test_whole_dimer_is_cut_as_before(self):
        seq = self.P * 2
        self.assertEqual(deconcatenate(seq, 6000), _legacy(seq, 6000))
        self.assertEqual(deconcatenate(seq, 5900), _legacy(seq, 5900))

    def test_whole_trimer_with_differing_copies_is_cut_as_before(self):
        seq = self.P + _mutate(self.P, 20, 1) + _mutate(self.P, 20, 2)
        self.assertEqual(deconcatenate(seq, 6100), _legacy(seq, 6100))

    def test_plain_multimer_without_repeats_is_cut_as_before(self):
        plasmid = _dna(4000, 52)
        for copies in (2, 3, 5):
            seq = plasmid * copies
            self.assertEqual(deconcatenate(seq, 3950), _legacy(seq, 3950))

    def test_one_point_eight_copies_gives_the_whole_plasmid(self):
        # The barcode56 case: 1.8 copies were halved to a unit 10% short.
        plasmid = _dna(3631, 53)
        seq = plasmid + plasmid[:2957]
        self.assertEqual(len(_legacy(seq, 3624)[0]), 3294)
        unit, copies, action = deconcatenate(seq, 3624)
        self.assertEqual((unit, action), (plasmid, "collapsed"))
        self.assertEqual(copies, 2)

    def test_spiral_with_an_extra_repeat_copy_gives_one_plain_turn(self):
        # The barcode37 case: two turns, one carrying an extra R (13,500 bp). The equal
        # split gives 6,750 bp, 12.5% over the plasmid.
        seq = self.P + self.EXTRA
        unit, copies, action = deconcatenate(seq, 6000)
        self.assertEqual(action, "collapsed")
        self.assertIsRotation(unit, self.P)
        self.assertEqual(copies, 2)

    def test_spiral_starting_on_the_extra_turn_gives_one_plain_turn(self):
        seq = self.EXTRA + self.P + self.P
        unit, _copies, action = deconcatenate(seq, 6000)
        self.assertEqual(action, "collapsed")
        self.assertIsRotation(unit, self.P)

    def test_three_turn_spiral_with_noise_gives_one_plain_turn(self):
        seq = self.P + _mutate(self.EXTRA, 15, 3) + _mutate(self.P, 15, 4)
        unit, copies, action = deconcatenate(seq, 6050)
        self.assertEqual(action, "collapsed")
        self.assertEqual(len(unit), 6000)
        self.assertEqual(copies, 3)

    def test_monomer_with_its_own_repeat_is_unchanged(self):
        self.assertEqual(deconcatenate(self.P, 6000), (self.P, 1, "unchanged"))

    def test_unrelated_sequence_twice_the_size_is_unchanged(self):
        seq = _dna(12000, 54)
        self.assertEqual(deconcatenate(seq, 6000), (seq, 1, "unchanged"))


if __name__ == "__main__":
    unittest.main(verbosity=2)

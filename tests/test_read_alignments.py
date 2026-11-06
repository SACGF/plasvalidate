"""Each sample's read alignments are kept, so any insertion or deletion gets a read share (#7).

A design given after the run (or a second clone in Compare) brings insertions and deletions
the run never measured, and the reads are gone by then. The support step now keeps where each
read it piled up aligned (start, strand, CIGAR: ``13_support/<bc>.read_alignments.tsv.gz``),
and any stretch is measured from it afterwards by the same rule the run uses, so the share is
the one the same design given with the run reports.

Run:  python -m unittest tests.test_read_alignments -v
"""

from __future__ import annotations

import gzip
import random
import unittest

from tests._support import requires_mappy, temp_dir


def _plain(n: int, seed: int = 7) -> str:
    """Random bases with no run of three, so a change is never in a homopolymer."""
    rng = random.Random(seed)
    out: list[str] = []
    while len(out) < n:
        b = rng.choice("ACGT")
        if len(out) >= 2 and out[-1] == out[-2] == b:
            continue
        out.append(b)
    return "".join(out)


def _write(path, seq, rows, cap_bp=0.0):
    from validation_engine import read_alignments as ra
    w = ra.Writer(path, seq, cap_bp)
    w.add(rows)
    w.close()
    return w


class MeasureTest(unittest.TestCase):
    """The measure on hand-made alignments (no mappy)."""

    def test_a_deletion_and_its_absence(self):
        from validation_engine import read_alignments as ra
        L = 1000
        # the plasmid lacks 3 bases after 499 (0-based) that the design has: the span is the
        # empty stretch between 499 and 500 (lo = 500, hi = 499)
        same = (100, [(800, "M")])                                  # carries the plasmid's
        design = (100, [(400, "M"), (3, "I"), (400, "M")])          # carries the design's
        other = (100, [(200, "M"), (1, "D"), (600, "M")])           # a base short elsewhere
        (c,) = ra.measure([same, same, design, other], L, [(500, 499)])
        self.assertEqual(dict(c), {0: 3, 3: 1})

    def test_a_read_must_hold_both_flanks(self):
        from validation_engine import read_alignments as ra
        short = (100, [(300, "M")])                                 # ends at 399
        gap = (100, [(399, "M"), (2, "D"), (300, "M")])             # the flank before deleted
        (c,) = ra.measure([short, gap], 1000, [(500, 499)])
        self.assertEqual(sum(c.values()), 0)
        (c,) = ra.measure([gap], 1000, [(450, 460)])                # 11 bases, both flanks in
        self.assertEqual(dict(c), {11: 1})

    def test_across_base_1_on_the_doubled_sequence(self):
        from validation_engine import read_alignments as ra
        L = 1000
        # a read starting at 900 runs over the join (base 1000 = 0) into the second copy
        read = (900, [(150, "M"), (2, "I"), (300, "M")])            # 2 extra after 1049 (= 49)
        (c,) = ra.measure([read], L, [(50, 49)])
        self.assertEqual(dict(c), {2: 1})
        # and only one pass over the circle: a dimer read counts once
        dimer = (0, [(2 * L, "M")])
        (c,) = ra.measure([dimer], L, [(500, 509)])
        self.assertEqual(dict(c), {10: 1})

    def test_the_file_is_for_one_sequence(self):
        from validation_engine import read_alignments as ra
        seq = _plain(1000)
        d = temp_dir(self)
        _write(d / "bc.read_alignments.tsv.gz", seq, [(10, 1, [[900, 0]])])
        self.assertEqual(ra.load(d / "bc.read_alignments.tsv.gz", seq), [(10, [(900, "M")])])
        other = seq[:500] + ("A" if seq[500] != "A" else "C") + seq[501:]
        self.assertIsNone(ra.load(d / "bc.read_alignments.tsv.gz", other))
        self.assertIsNone(ra.load(d / "missing.tsv.gz", seq))

    def test_the_writer_stops_at_its_cap(self):
        seq = _plain(1000)
        d = temp_dir(self)
        w = _write(d / "x.tsv.gz", seq, [(0, 1, [[1000, 0]])] * 50, cap_bp=10 * 1000)
        self.assertEqual(w.kept, 10)
        with gzip.open(d / "x.tsv.gz", "rt") as fh:
            self.assertEqual(len(fh.read().splitlines()), 2 + 10)

    def test_read_runs_measures_what_the_run_did_not(self):
        from validation_engine.read_alignments import ReadRuns
        seq = _plain(1000)
        d = temp_dir(self)
        rows = [(100, 1, [[800, 0]])] * 7 + [(100, 1, [[400, 0], [3, 1], [400, 0]])] * 3
        _write(d / "bc.read_alignments.tsv.gz", seq, rows)
        runs = ReadRuns({(10, 15): (5, {6: 5})}, path=d / "bc.read_alignments.tsv.gz", seq=seq)
        self.assertEqual(runs.get((10, 15)), (5, {6: 5}))          # the run's own, first
        self.assertEqual(runs.get((501, 500)), (10, {0: 7, 3: 3}))
        self.assertTrue(ReadRuns(path=d / "bc.read_alignments.tsv.gz", seq=seq))
        old = ReadRuns(path=d / "missing.tsv.gz", seq=seq)
        self.assertFalse(old)
        self.assertIsNone(old.get((501, 500)))

    def test_describe_gives_a_deletion_its_share(self):
        from validation_engine.read_alignments import ReadRuns
        from validation_engine.reference_support import describe
        design = _plain(1000)
        seq = design[:500] + design[503:]                            # 3 bases gone
        d = temp_dir(self)
        rows = [(50, 1, [[900, 0]])] * 8 + [(50, 1, [[450, 0], [3, 1], [450, 0]])] * 2
        _write(d / "bc.read_alignments.tsv.gz", seq, rows)
        diff = {"ref_pos": "500", "plasmid_pos": "500", "kind": "DEL",
                "ref": design[499:503], "alt": design[499], "strand": "+"}
        (plain,) = describe([diff], seq, None, {})
        self.assertIsNone(plain["plasmid_share"])                    # an old sample: "-"
        runs = ReadRuns(path=d / "bc.read_alignments.tsv.gz", seq=seq)
        (got,) = describe([diff], seq, None, runs)
        self.assertEqual(got["depth"], 10)
        self.assertAlmostEqual(got["plasmid_share"], 0.8)
        self.assertAlmostEqual(got["reference_share"], 0.2)


class SpanTest(unittest.TestCase):
    """Which stretch an insertion or deletion is measured over."""

    def test_a_change_in_a_repeat_is_measured_over_all_it_could_be(self):
        from validation_engine.reference_support import indel_spans
        seq = "GGACGTTGCATCATCAGGTCA"                # one of three CATs lost after base 7
        (span,) = indel_spans(seq, [{"kind": "DEL", "plasmid_pos": "8", "ref": "GCAT",
                                     "alt": "G"}])
        self.assertEqual(span, (8, 15))                # CATCATCA: anywhere along it
        (narrow,) = indel_spans(seq, [{"kind": "DEL", "plasmid_pos": "8", "ref": "GCAT",
                                       "alt": "G"}], slide=False)
        self.assertEqual(narrow, (8, 7))               # where the run measured it before
        # an insertion of CAT in TCATC: its copies either side
        seq = "GGACGTTGCATCAGGTCA"
        (span,) = indel_spans(seq, [{"kind": "INS", "plasmid_pos": "9", "ref": "G",
                                     "alt": "GCAT"}])
        self.assertEqual(span, (8, 12))                 # CATCA (CAT, ATC or TCA added)

    def test_a_homopolymer_is_its_run_as_before(self):
        from validation_engine.reference_support import indel_spans
        seq = "ACGTTGCAAC" * 20 + "G" + "A" * 6 + "C" + "TGCATGCAAC" * 20
        row = {"kind": "DEL", "plasmid_pos": "201", "ref": "GA", "alt": "G"}
        self.assertEqual(indel_spans(seq, [row]), indel_spans(seq, [row], slide=False))
        self.assertEqual(indel_spans(seq, [row]), [(201, 206)])

    def test_placed_from_the_other_strand(self):
        # a deletion placed at the base after its gap, an insertion at its last base, with
        # the design's bases (the plasmid turned onto a design on its other strand)
        from validation_engine.reference_support import indel_spans
        seq = "GGACGTTGCATCTTGAGGTCAGTA"
        # TGG lost after base 12 (C, 0-based 11), given as the design reads it: CCA after
        # its anchor A (the complement of seq[12], T, the base after the gap)
        (span,) = indel_spans(seq, [{"kind": "DEL", "plasmid_pos": "13", "ref": "ACCA",
                                     "alt": "A"}], slide=False)
        self.assertEqual(span, (12, 11))
        # GCA (seq[7:10]) extra here, given at its last base with the design's bases
        (span,) = indel_spans(seq, [{"kind": "INS", "plasmid_pos": "10", "ref": "A",
                                     "alt": "ATGC"}], slide=False)
        self.assertEqual(span, (7, 9))

    def test_a_sample_measured_before_is_found_where_it_was(self):
        # lengths stored under the change itself (before the stretch was widened)
        from validation_engine.reference_support import describe
        seq = "GGACGTTGCATCATCAGGTCA" + "ACGTTGCAAC" * 10
        row = {"ref_pos": "8", "plasmid_pos": "8", "kind": "DEL", "ref": "GCAT", "alt": "G"}
        (d,) = describe([row], seq, None, {(9, 8): (100, {0: 90, 3: 10})})
        self.assertAlmostEqual(d["plasmid_share"], 0.9)
        self.assertAlmostEqual(d["reference_share"], 0.1)


@requires_mappy
class KeptByThePileupTest(unittest.TestCase):
    """The support step's kept alignments measure a stretch as the run itself does."""

    def _reads(self, d, seq, design, n=120):
        from validation_engine.fastq import FastqRecord, open_text, write_record
        rng = random.Random(3)
        with open_text(d / "reads.fastq", "wt") as fh:
            for i in range(n):
                read = design if i % 4 == 0 else seq                 # 25% the design's
                rot = rng.randrange(len(read))
                read = read[rot:] + read[:rot]
                if i % 3 == 0:                                       # a fragment now and then
                    read = read[:int(len(read) * 0.85)]
                write_record(fh, FastqRecord(f"@r{i}", read, "+", "I" * len(read)))

    def test_the_kept_file_gives_the_runs_own_counts(self):
        from validation_engine import read_alignments as ra
        from validation_engine.reference_support import read_runs
        from validation_engine.steps import support

        design = _plain(3000)
        ins = "GTA" if design[1499:1502] != "GTA" else "CAG"
        seq = design[:1500] + design[1505:2200] + ins + design[2200:]   # -5 and +3 vs design
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        self._reads(d, seq, design)
        spans = [(1500, 1499), (2195, 2197), (100, 120)]
        for threads in (1, 2):
            out = d / f"out{threads}"
            support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", out,
                                   min_mapq=0, spans=spans, threads=threads)
            measured = read_runs(out / "bc.indel_runs.tsv")
            kept = ra.load(ra.path_for(out, "bc"), seq)
            self.assertIsNotNone(kept)
            for (lo, hi), c in zip(spans, ra.measure(kept, len(seq), spans)):
                reads, counts = measured[(lo + 1, hi + 1)]
                self.assertEqual((sum(c.values()), dict(c)), (reads, counts), (lo, hi))
            # and the share is the design's quarter
            reads, counts = measured[(1501, 1500)]
            self.assertGreater(reads, 80)
            self.assertAlmostEqual(counts.get(5, 0) / reads, 0.25, delta=0.08)

    def test_a_design_given_afterwards_on_either_strand(self):
        # the design given after the run, as it is or on its other strand: the same shares.
        # From the other strand the plasmid is turned onto the design to compare, which
        # placed an insertion at its last base and a deletion after the gap, so the stretch
        # measured was the wrong one
        from validation_engine import read_alignments as ra
        from validation_engine.reference_validation import reference_verdict
        from validation_engine.steps import support

        comp = str.maketrans("ACGT", "TGCA")
        design = _plain(3000, seed=11)
        seq = design[:1000] + design[1004:2000] + "CAT" + design[2000:]  # -4 and +3
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        self._reads(d, seq, design)
        support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out",
                               min_mapq=0)
        runs = ra.ReadRuns(path=ra.path_for(d / "out", "bc"), seq=seq)
        rows = [{"base": b, "depth": "100", b: "100"} for b in seq]
        shares = []
        for ref in (design, design[::-1].translate(comp)):
            check = reference_verdict(seq, ref, support_rows=rows, runs=runs)
            got = {x["kind"]: (x["plasmid_share"], x["reference_share"])
                   for x in check.differences}
            self.assertEqual(sorted(got), ["DEL", "INS"])
            for ps, rs in got.values():
                self.assertAlmostEqual(rs, 0.25, delta=0.08)
                self.assertAlmostEqual(ps + rs, 1.0, delta=0.02)
            shares.append(got)
        self.assertEqual(shares[0], shares[1])


if __name__ == "__main__":
    unittest.main()

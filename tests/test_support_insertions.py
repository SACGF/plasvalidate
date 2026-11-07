"""The base-support track counts reads with extra bases, not only substitutions and gaps.

To say how many reads back a difference from the reference, each kind of difference needs
its own count. A base the plasmid has but the design lacks shows as reads that DELETE it
(already counted); a base the design has but the plasmid lacks shows as reads with an
INSERTION there, which the pileup used to skip. The track now has an ``ins`` column: reads
with extra bases just after each position.

Run:  python -m unittest tests.test_support_insertions -v
"""

from __future__ import annotations

import csv
import random
import unittest

from tests._support import requires_mappy, temp_dir


def _plain(n: int, seed: int = 7) -> str:
    rng = random.Random(seed)
    out = []
    while len(out) < n:
        b = rng.choice("ACGT")
        if len(out) >= 2 and out[-1] == out[-2] == b:
            continue
        out.append(b)
    return "".join(out)


@requires_mappy
class TestInsertionCounts(unittest.TestCase):
    def test_reads_with_an_extra_base_are_counted_where_it_sits(self):
        from validation_engine.fastq import FastqRecord, open_text, write_record
        from validation_engine.steps import support

        seq = _plain(3000)
        pos = 1500
        extra = next(b for b in "ACGT" if b not in (seq[pos - 1], seq[pos]))
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        with open_text(d / "reads.fastq", "wt") as fh:
            for i in range(100):
                read = seq[:pos] + extra + seq[pos:] if i % 10 < 3 else seq    # 30% carry it
                # start each read at a different point of the circle (a read starting at 0
                # maps equally well to both copies of the doubled reference), keeping the
                # extra base well inside the read
                rot = 200 + (i * 97) % 1000
                read = read[rot:] + read[:rot]
                write_record(fh, FastqRecord(f"@r{i}", read, "+", "I" * len(read)))

        support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out")
        rows = list(csv.DictReader(open(d / "out" / "bc.base_support.tsv"), delimiter="\t"))
        self.assertIn("ins", rows[0])
        ins = [int(r["ins"]) for r in rows]
        self.assertEqual(ins[pos - 1], 30)                       # after the base before it
        self.assertEqual(sum(ins) - ins[pos - 1], 0)             # and nowhere else


    def test_run_lengths_are_measured_read_by_read(self):
        # a run of 6 A in the plasmid; 30% of reads carry 7. Summing gaps over a noisy run
        # double-counts reads that miss two bases, so the lengths are measured per read
        # between the bases either side of the run.
        from validation_engine.fastq import FastqRecord, open_text, write_record
        from validation_engine.steps import support

        left, right = _plain(1500), _plain(1500, 9)
        left = left[:-1] + ("C" if left[-1] == "A" else left[-1])
        right = ("G" if right[0] == "A" else right[0]) + right[1:]
        seq = left + "A" * 6 + right
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        with open_text(d / "reads.fastq", "wt") as fh:
            for i in range(100):
                read = left + "A" * (7 if i % 10 < 3 else 6) + right
                rot = 200 + (i * 97) % 1000
                read = read[rot:] + read[:rot]
                write_record(fh, FastqRecord(f"@r{i}", read, "+", "I" * len(read)))
        lo, hi = len(left), len(left) + 5                  # the run, 0-based inclusive
        support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out",
                               spans=[(lo, hi)])
        rows = list(csv.DictReader(open(d / "out" / "bc.indel_runs.tsv"), delimiter="\t"))
        self.assertEqual(len(rows), 1)
        self.assertEqual((rows[0]["start"], rows[0]["end"], rows[0]["reads"]),
                         (str(lo + 1), str(hi + 1), "100"))
        self.assertEqual(rows[0]["lengths"], "6:70;7:30")


    def test_every_homopolymer_of_four_or_more_is_measured(self):
        # no reference needed: every run of 4+ identical bases in the delivered plasmid gets
        # each read's length, so QC can see whether the reads back it (hac reads miscount
        # long runs, and a consensus one base off used to PASS)
        from validation_engine.fastq import FastqRecord, open_text, write_record
        from validation_engine.steps import support

        a, b, c = _plain(1000), _plain(1000, 9), _plain(1000, 5)
        a = a[:-1] + ("T" if a[-1] == "G" else a[-1])
        b = ("T" if b[0] == "G" else b[0]) + b[1:-1] + ("T" if b[-1] == "C" else b[-1])
        c = ("T" if c[0] == "C" else c[0]) + c[1:]
        seq = a + "G" * 7 + b + "C" * 5 + c                     # a 7 G run and a 5 C run
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        with open_text(d / "reads.fastq", "wt") as fh:
            for i in range(100):
                read = a + "G" * (6 if i % 10 < 4 else 7) + b + "C" * 5 + c     # 40% one short
                rot = 1200 + (i * 97) % 500
                read = read[rot:] + read[:rot]
                write_record(fh, FastqRecord(f"@r{i}", read, "+", "I" * len(read)))
        support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out")
        rows = list(csv.DictReader(open(d / "out" / "bc.homopolymers.tsv"), delimiter="\t"))
        rows = [r for r in rows if int(r["length"]) >= 5]        # the plain parts' own runs of 4
        self.assertEqual(len(rows), 2)                            # from 1.3.3 a 5 C run is too
        r, c5 = rows
        self.assertEqual((r["start"], r["end"], r["base"], r["length"], r["reads"]),
                         (str(len(a) + 1), str(len(a) + 7), "G", "7", "100"))
        self.assertEqual(r["lengths"], "6:40;7:60")
        # and with two bases either side, where a base lost beside the run shows
        self.assertEqual((r["wide_start"], r["wide_end"], r["wide_lengths"]),
                         (str(len(a) - 1), str(len(a) + 9), "10:40;11:60"))
        self.assertEqual((c5["base"], c5["length"], c5["lengths"]), ("C", "5", "5:100"))


if __name__ == "__main__":
    unittest.main()


@requires_mappy
class TestLargeInsertionAtAMethylationSite(unittest.TestCase):
    """The pileup tells a large insertion from a small one, so a 9-base disagreement at a GATC
    (limits-of-detection mixtures: the one wrong sequence that passed) is reported while a
    1-base slip there, what methylation does to reads, stays exempt."""

    def _run(self, extra: str, share_tenths: int):
        from validation_engine.fastq import FastqRecord, open_text, write_record
        from validation_engine.steps import support

        base = _plain(3000, seed=11).replace("GATC", "GTTC")
        pos = 1500
        seq = base[:pos - 2] + "GATC" + base[pos + 2:]          # GATC at 1498-1501
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        with open_text(d / "reads.fastq", "wt") as fh:
            for i in range(100):
                read = seq[:pos] + extra + seq[pos:] if i % 10 < share_tenths else seq
                rot = 200 + (i * 97) % 1000
                read = read[rot:] + read[:rot]
                write_record(fh, FastqRecord(f"@r{i}", read, "+", "I" * len(read)))
        return support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out",
                                      min_mapq=0)

    def test_nine_extra_bases_in_half_the_reads_are_reported(self):
        res = self._run("TGACCGTAA", 5)
        self.assertEqual([(s.alt, round(s.fraction, 1)) for s in res.split_sites], [("+", 0.5)])

    def test_one_extra_base_there_stays_exempt(self):
        res = self._run("T", 5)
        self.assertEqual(res.split_sites, [])


@requires_mappy
class TestSitesNeedBothStrands(unittest.TestCase):
    """The pileup counts each strand's reads apart, so a change carried by the forward reads
    only (a hac miscall) isn't a second version, while one carried by both strands is."""

    def _run(self, fwd_share: int, rev_share: int):
        from validation_engine.fastq import FastqRecord, open_text, write_record
        from validation_engine.steps import support
        from mappy import revcomp

        seq = _plain(3000, seed=13)
        pos = 1500
        alt = next(b for b in "ACGT" if b not in (seq[pos], seq[pos - 1], seq[pos + 1]))
        varied = seq[:pos] + alt + seq[pos + 1:]
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        with open_text(d / "reads.fastq", "wt") as fh:
            for i in range(120):
                reverse = i % 2 == 1
                share = rev_share if reverse else fwd_share
                read = varied if (i // 2) % 10 < share else seq
                rot = 200 + (i * 97) % 1000
                read = read[rot:] + read[:rot]
                if reverse:
                    read = revcomp(read)
                write_record(fh, FastqRecord(f"@r{i}", read, "+", "I" * len(read)))
        return support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out",
                                      min_mapq=0)

    def test_a_change_in_half_the_forward_reads_only_is_not_reported(self):
        self.assertEqual(self._run(5, 0).split_sites, [])

    def test_a_change_in_a_third_of_both_strands_is(self):
        self.assertEqual([round(s.fraction, 1) for s in self._run(3, 3).split_sites], [0.3])


@requires_mappy
class TestLargeInsertionsMustBeOnBothStrands(unittest.TestCase):
    """At a GATC a site counts only for its large insertions, so the strand vote counts large
    insertions only: 1-base slips on the reverse reads don't make it a two-strand site."""

    def test_large_on_forward_and_slips_on_reverse_is_not_a_site(self):
        from mappy import revcomp
        from validation_engine.fastq import FastqRecord, open_text, write_record
        from validation_engine.steps import support

        base = _plain(3000, seed=17).replace("GATC", "GTTC")
        pos = 1500
        seq = base[:pos - 2] + "GATC" + base[pos + 2:]
        d = temp_dir(self)
        (d / "final.fasta").write_text(f">bc\n{seq}\n")
        with open_text(d / "reads.fastq", "wt") as fh:
            for i in range(120):
                reverse = i % 2 == 1
                k = (i // 2) % 10
                extra = ("G" if k < 4 else "") if reverse else ("GCCGTGACG" if k < 5 else "")
                read = seq[:pos] + extra + seq[pos:]
                rot = 200 + (i * 97) % 1000
                read = read[rot:] + read[:rot]
                if reverse:
                    read = revcomp(read)
                write_record(fh, FastqRecord(f"@r{i}", read, "+", "I" * len(read)))
        res = support.pileup_barcode("bc", d / "final.fasta", d / "reads.fastq", d / "out",
                                     min_mapq=0)
        self.assertEqual(res.split_sites, [])

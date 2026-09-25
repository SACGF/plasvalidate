"""Circularity is judged on the delivered sequence, by whether reads run across its ends.

QC used to take "circular" from the reconcile draft, before refine repaired its seam, so a
correct plasmid could ship with "assembly not circularised": all 16 correct-but-WARN clones
in the Flye benchmark were this case, with 67-74% of their reads running straight across the
final sequence's origin. The structural stage already aligns every read to the doubled final
sequence; a read that aligns across the junction of the two copies runs across the origin.
For a circle, about as many reads cross the origin as cover any other point (the mean depth);
for a sequence whose ends don't join, almost none do.

Run:  python -m unittest tests.test_seam_circularity -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

try:
    import mappy  # noqa: F401
    HAVE_MAPPY = True
except ImportError:
    HAVE_MAPPY = False

from validation_engine import qc
from validation_engine.steps import structural as S

RND = random.Random(907)
PLASMID = "".join(RND.choice("ACGT") for _ in range(5000))


def _write_reads(path: Path, reads) -> Path:
    with open(path, "w") as fh:
        for i, s in enumerate(reads):
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
    return path


def _analyse(reads):
    d = Path(tempfile.mkdtemp())
    (d / "bc01.fasta").write_text(f">bc01\n{PLASMID}\n")
    return S.analyze_barcode("bc01", d / "bc01.fasta", _write_reads(d / "r.fastq", reads), d / "o")


@unittest.skipUnless(HAVE_MAPPY, "needs mappy")
class TestSeamEvidence(unittest.TestCase):
    def test_reads_of_a_circle_cross_the_origin(self):
        reads = []
        for _ in range(80):                          # rapid-kit reads: a random cut, full length
            k = RND.randrange(len(PLASMID))
            reads.append(PLASMID[k:] + PLASMID[:k])
        res = _analyse(reads)
        self.assertEqual(res.circular, "yes")
        self.assertGreater(res.seam_reads, 40)

    def test_reads_of_a_linear_molecule_never_cross_its_ends(self):
        reads = []
        for _ in range(120):                         # fragments of a linear molecule
            a = RND.randrange(0, 2500)
            reads.append(PLASMID[a:a + RND.randrange(2000, 2500)])
        res = _analyse(reads)
        self.assertEqual(res.circular, "no")
        self.assertEqual(res.seam_reads, 0)

    def test_a_linear_molecule_rotated_to_its_origin_is_still_linear(self):
        # every sequence is rotated (to its origin, or a fixed frame) before this check, so a
        # linear molecule's ends became an interior point and reads ran straight across the
        # new start: it was reported circular. The assembly's own ends are what count.
        d = Path(tempfile.mkdtemp())
        (d / "draft.fasta").write_text(f">bc01\n{PLASMID}\n")          # as assembled
        rotated = PLASMID[2000:] + PLASMID[:2000]                         # to its "origin"
        (d / "bc01.fasta").write_text(f">bc01\n{rotated}\n")
        reads = []
        for _ in range(120):                         # fragments of the linear molecule
            a = RND.randrange(0, 2500)
            reads.append(PLASMID[a:a + RND.randrange(2000, 2500)])
        res = S.analyze_barcode("bc01", d / "bc01.fasta", _write_reads(d / "r.fastq", reads),
                                d / "o", draft_fasta=d / "draft.fasta")
        self.assertEqual((res.circular, res.seam_reads), ("no", 0))
        self.assertEqual(res.seam_at, 3001)          # where the assembly's ends meet (1-based)

    def test_a_circle_rotated_to_its_origin_is_still_circular(self):
        d = Path(tempfile.mkdtemp())
        (d / "draft.fasta").write_text(f">bc01\n{PLASMID}\n")
        rotated = PLASMID[2000:] + PLASMID[:2000]
        (d / "bc01.fasta").write_text(f">bc01\n{rotated}\n")
        reads = []
        for _ in range(80):
            k = RND.randrange(len(PLASMID))
            reads.append(PLASMID[k:] + PLASMID[:k])
        res = S.analyze_barcode("bc01", d / "bc01.fasta", _write_reads(d / "r.fastq", reads),
                                d / "o", draft_fasta=d / "draft.fasta")
        self.assertEqual(res.circular, "yes")

    def test_the_join_is_found_on_either_strand(self):
        comp = str.maketrans("ACGT", "TGCA")
        rotated = PLASMID[2000:] + PLASMID[:2000]
        self.assertEqual(S._assembly_join(rotated, PLASMID), 3000)
        flipped = rotated.translate(comp)[::-1]                     # origin on the other strand
        j = S._assembly_join(flipped, PLASMID)
        self.assertEqual(flipped[j - 1] + flipped[j],
                         PLASMID[0].translate(comp) + PLASMID[-1].translate(comp))

    def test_whole_molecule_reads_are_counted(self):
        # reads running end to end over the whole sequence resolve near-identical copies
        whole = []
        for _ in range(30):
            k = RND.randrange(len(PLASMID))
            whole.append(PLASMID[k:] + PLASMID[:k])
        parts = [PLASMID[a:a + 2000] for a in range(0, 3000, 100)]
        self.assertEqual(_analyse(whole).full_span_reads, 30)
        self.assertEqual(_analyse(parts).full_span_reads, 0)

    def test_too_few_reads_is_unknown(self):
        res = _analyse([PLASMID[:3000]])
        self.assertEqual(res.circular, "")


def _run_dir(reconcile_circular: str, structural_row: str | None) -> Path:
    d = Path(tempfile.mkdtemp())
    for sub in ("04_predict", "05_subsample", "08_reconcile", "09_polish", "15_structural"):
        (d / sub).mkdir()
    (d / "04_predict" / "predicted_sizes.tsv").write_text(
        "barcode\tpredicted_size\tread_estimate\tsource\nbc01\t5000\t5000\treads\n")
    (d / "05_subsample" / "subsample_summary.tsv").write_text(
        "barcode\tachieved_coverage\tunique_coverage\nbc01\t60\t150\n")
    (d / "08_reconcile" / "reconcile_summary.tsv").write_text(
        f"barcode\tconsensus_length\tcircular\tstatus\nbc01\t5000\t{reconcile_circular}\tok\n")
    (d / "09_polish" / "polish_summary.tsv").write_text(
        "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\nbc01\t5000\t0\tok\t\n")
    (d / "09_polish" / "bc01.fasta").write_text(f">bc01\n{PLASMID}\n")
    if structural_row is not None:
        (d / "15_structural" / "structural_summary.tsv").write_text(
            "barcode\tverdict\tn_events\ttop_kind\ttop_pos\ttop_len\ttop_fraction\tstatus\t"
            "seam_reads\tmean_depth\tcircular\n" + structural_row)
    return d


class TestQcUsesTheDeliveredSequence(unittest.TestCase):
    def test_reads_across_the_origin_clear_a_stale_reconcile_flag(self):
        rec = qc.run(_run_dir("no", "bc01\tnone\t0\t\t\t\t\tok\t71\t80.0\tyes\n"))[0]
        self.assertTrue(rec.circular)
        self.assertNotIn("assembly not circularised", rec.reasons)

    def test_ends_that_do_not_join_are_reported(self):
        rec = qc.run(_run_dir("no", "bc01\tnone\t0\t\t\t\t\tok\t0\t80.0\tno\n"))[0]
        self.assertFalse(rec.circular)
        self.assertIn("assembly not circularised", rec.reasons)

    def test_an_assembler_circle_the_reads_do_not_back_says_so(self):
        # the assembler called it circular, but at 80x only 1 read runs across its ends
        rec = qc.run(_run_dir("yes", "bc01\tnone\t0\t\t\t\t\tok\t1\t80.0\tno\n"))[0]
        self.assertFalse(rec.circular)
        self.assertIn("circularity not supported by the reads: only 1 read runs across the "
                      "assembly's ends at 80x depth", rec.reasons)

    def test_no_seam_evidence_falls_back_to_reconcile(self):
        rec = qc.run(_run_dir("yes", "bc01\tnone\t0\t\t\t\t\tok\t1\t2.0\t\n"))[0]
        self.assertTrue(rec.circular)
        rec = qc.run(_run_dir("no", None))[0]
        self.assertFalse(rec.circular)


if __name__ == "__main__":
    unittest.main()

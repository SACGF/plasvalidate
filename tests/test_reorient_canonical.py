"""Reference-free canonical orientation: every plasmid starts at its origin of replication.

The same barcode must come out byte-identical run after run, whatever subsamples the assembly
drew and wherever its draft happened to start (0 of 94 exact clones used to be written
identically across the four benchmark flow cells). dnaapler, which looked for dnaA/repA/terL,
rotated nothing on any cloning vector (768 of 768 runs). Now the sequence is rotated so its
highest-ranked bacterial origin of replication starts at base 1 on the forward strand, using
pLannotate's rotate_to_origin in its own process; when no origin is recognised, or pLannotate
is unavailable, it is put in a fixed sequence-based frame (the least rotation over both
strands), which is the same for any rotation or strand of the same circle.

pLannotate is injected (``runner``) so most of these run without it; the last class uses the
real one when it is installed.

Run:  python -m unittest tests.test_reorient_canonical -v
"""

from __future__ import annotations

import random
import shutil
import tempfile
import unittest
from pathlib import Path

from validation_engine.steps import reorient
from validation_engine.steps.reorient import (
    _least_rotation,
    canonical_rotate_barcode,
    read_fasta_records,
    revcomp,
    run_canonical,
    sequence_canonical,
)

RND = random.Random(515)
SEQ = "".join(RND.choice("ACGT") for _ in range(3000))


def _write(path: Path, name: str, seq: str) -> None:
    path.write_text(f">{name}\n{seq}\n", encoding="utf-8")


def _read(path: Path) -> str:
    return "".join(read_fasta_records(path)[0][1:])


def runner_origin(offset: int = 400, name: str = "ori"):
    """A pLannotate that finds an origin and rotates to it."""
    def _run(seqs):
        return [{"seq": s[offset:] + s[:offset], "ori": name, "found": True} for s in seqs]
    return _run


def runner_no_origin(seqs):
    return [{"seq": s, "ori": None, "found": False} for s in seqs]


def runner_unavailable(seqs):
    return None


def runner_error(seqs):
    return [{"error": "blastn: command not found"} for s in seqs]


def runner_corrupt(seqs):
    return [{"seq": s[:-5], "ori": "ori", "found": True} for s in seqs]    # not a rotation


class TestLeastRotation(unittest.TestCase):
    def test_matches_brute_force(self):
        for _ in range(200):
            s = "".join(RND.choice("AC") for _ in range(RND.randrange(1, 30)))
            brute = min(range(len(s)), key=lambda i: (s[i:] + s[:i], i))
            self.assertEqual(s[_least_rotation(s):] + s[:_least_rotation(s)],
                             s[brute:] + s[:brute], s)

    def test_sequence_canonical_ignores_rotation_and_strand(self):
        base, _ = sequence_canonical(SEQ)
        for k in (0, 17, 1500, 2999):
            rot = SEQ[k:] + SEQ[:k]
            self.assertEqual(sequence_canonical(rot)[0], base)
            self.assertEqual(sequence_canonical(revcomp(rot))[0], base)


class TestDuplicatedOrigins(unittest.TestCase):
    """barcode75 carries two identical copies of a unit that holds its origin, so the origin
    occurs twice; pLannotate breaks the tie by earliest position, which depends on where the
    input started, and two flow cells wrote the same plasmid in two different frames."""

    def _plasmid_with_two_origins(self):
        ori, unit_rest = SEQ[:600], SEQ[600:2325]
        return ori + unit_rest + "ACGTTGCAAGTC" + ori + unit_rest + "TTGACCAGTAAG"

    def test_either_copy_as_the_start_gives_the_same_frame(self):
        seq = self._plasmid_with_two_origins()
        second = seq.index(SEQ[:600], 1)
        at_second_copy = seq[second:] + seq[:second]
        self.assertNotEqual(seq, at_second_copy)
        self.assertEqual(reorient._break_origin_ties(seq), reorient._break_origin_ties(at_second_copy))

    def test_a_single_origin_is_left_alone(self):
        self.assertEqual(reorient._break_origin_ties(SEQ), SEQ)

    def test_the_chosen_frame_still_starts_at_an_origin(self):
        out = reorient._break_origin_ties(self._plasmid_with_two_origins())
        self.assertTrue(out.startswith(SEQ[:600]))


class TestCanonicalRotateBarcode(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.draft = self.tmp / "bc01.fasta"
        _write(self.draft, "bc01", SEQ)
        self.out = self.tmp / "out.fasta"

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_origin_found_rotates_to_it(self):
        r = canonical_rotate_barcode("bc01", self.draft, self.out, runner=runner_origin(400))
        self.assertEqual((r.status, r.anchor), ("origin", "ori"))
        self.assertEqual(_read(self.out), SEQ[400:] + SEQ[:400])
        self.assertEqual(r.length, len(SEQ))

    def test_no_origin_uses_the_sequence_frame(self):
        r = canonical_rotate_barcode("bc01", self.draft, self.out, runner=runner_no_origin)
        self.assertEqual((r.status, r.anchor), ("sequence_canonical", ""))
        self.assertEqual(_read(self.out), sequence_canonical(SEQ)[0])

    def test_without_plannotate_uses_the_sequence_frame_and_says_why(self):
        # the report said "No origin of replication was recognised" when no search ran
        # (pLannotate or its blastn missing): the wrong reason
        for runner in (runner_unavailable, runner_error):
            with self.subTest(runner=runner.__name__):
                r = canonical_rotate_barcode("bc01", self.draft, self.out, runner=runner)
                self.assertEqual(r.status, "sequence_unsearched")
                self.assertEqual(_read(self.out), sequence_canonical(SEQ)[0])

    def test_an_answer_that_is_not_a_rotation_is_refused(self):
        r = canonical_rotate_barcode("bc01", self.draft, self.out, runner=runner_corrupt)
        self.assertEqual(r.status, "sequence_canonical")
        self.assertEqual(len(_read(self.out)), len(SEQ))

    def test_empty_input_is_empty_status_no_output(self):
        empty = self.tmp / "empty.fasta"
        empty.write_text("")
        r = canonical_rotate_barcode("bc01", empty, self.out, runner=runner_origin())
        self.assertEqual(r.status, "empty")
        self.assertFalse(self.out.exists())


class TestRunCanonical(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.indir = self.tmp / "in"
        self.indir.mkdir()
        _write(self.indir / "bc01.fasta", "bc01", SEQ)
        _write(self.indir / "bc02.fasta", "bc02", SEQ[100:] + SEQ[:100])
        self.outdir = self.tmp / "out"

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_run_writes_summary_with_the_anchor(self):
        results = run_canonical(self.indir, self.outdir, runner=runner_origin(11, "p15A ori"))
        self.assertEqual({r.barcode for r in results}, {"bc01", "bc02"})
        header, *rows = (self.outdir / reorient.SUMMARY_FILENAME).read_text().strip().splitlines()
        self.assertIn("anchor", header.split("\t"))
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(r.split("\t")[header.split("\t").index("anchor")] == "p15A ori"
                            for r in rows))

    def test_empty_input_dir_skips_gracefully(self):
        empty = self.tmp / "empty"
        empty.mkdir()
        results = run_canonical(empty, self.tmp / "out2", runner=runner_origin())
        self.assertEqual(results, [])
        self.assertTrue((self.tmp / "out2" / reorient.SUMMARY_FILENAME).exists())

    def test_reference_run_on_failed_assembly_returns_empty_not_raise(self):
        empty = self.tmp / "empty_ref"
        empty.mkdir()
        out = self.tmp / "out3"
        results = reorient.run(empty, out)
        self.assertEqual(results, [])
        self.assertTrue((out / reorient.SUMMARY_FILENAME).exists())


try:
    import plannotate  # noqa: F401
    HAVE_PLANNOTATE = True
except ImportError:
    HAVE_PLANNOTATE = False


@unittest.skipUnless(HAVE_PLANNOTATE, "needs pLannotate")
class TestRealOriginRotation(unittest.TestCase):
    """pUC-type backbone from the bundled example design: any rotation or strand of the same
    plasmid comes out byte-identical, starting at its origin."""

    def test_rotation_and_strand_do_not_matter(self):
        example = next((Path(reorient.__file__).parents[2] / "plasvalidate" / "example_data")
                       .rglob("*.final.fasta"), None)
        if example is None:
            self.skipTest("no example plasmid bundled")
        seq = "".join(read_fasta_records(example)[0][1:]).upper()
        tmp = Path(tempfile.mkdtemp())
        outs = set()
        for i, variant in enumerate((seq, seq[1234:] + seq[:1234], revcomp(seq),
                                     revcomp(seq[4000:] + seq[:4000]))):
            _write(tmp / f"in{i}.fasta", "bc", variant)
            r = canonical_rotate_barcode("bc", tmp / f"in{i}.fasta", tmp / f"out{i}.fasta")
            self.assertEqual(r.status, "origin")
            outs.add(_read(tmp / f"out{i}.fasta"))
        self.assertEqual(len(outs), 1)


class TestReadFastaRecords(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_whitespace_only_header_does_not_crash(self):
        # Regression: '>' followed by only spaces gave line[1:].split()[0] -> IndexError.
        fa = self.tmp / "ws.fasta"
        fa.write_text(">  \nACGTACGT\n")
        (name, seq), = read_fasta_records(fa)
        self.assertEqual(name, "")                    # empty name, not a crash
        self.assertEqual(seq, "ACGTACGT")

    def test_named_header_still_takes_first_token(self):
        fa = self.tmp / "ok.fasta"
        fa.write_text(">bc01 extra description\nACGT\n")
        (name, seq), = read_fasta_records(fa)
        self.assertEqual(name, "bc01")
        self.assertEqual(seq, "ACGT")


if __name__ == "__main__":
    unittest.main(verbosity=2)

"""Checking each barcode against the closest of several references.

A run's references can be a set the samples are drawn from (4 plasmids x 12 clones, a parent
and its mutants, inserts in one backbone). With --reference-match closest, each barcode is
checked against the design its plasmid differs from least, whatever the records are called,
and reorient and variants both use that one. A reference marked as an insert is checked as a
region of the plasmid unless it is about the plasmid's own length (then it is the whole design),
and the comparison says which stretch of the plasmid it covered.

Run:  python -m unittest tests.test_reference_match -v
"""

from __future__ import annotations

import json
import random
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import reference_match as rm
from validation_engine.steps import variants as vs
from validation_engine.steps.reorient import revcomp

from tests._support import temp_dir


def _plain(n: int, seed: int) -> str:
    """Random sequence with no runs over 3 (so no homopolymer context muddies a call)."""
    rng = random.Random(seed)
    out: list[str] = []
    while len(out) < n:
        b = rng.choice("ACGT")
        if len(out) >= 3 and out[-1] == out[-2] == out[-3] == b:
            continue
        out.append(b)
    return "".join(out)


def _snp(seq: str, i: int) -> str:
    other = next(b for b in "ACGT" if b != seq[i] and b not in (seq[i - 1], seq[i + 1]))
    return seq[:i] + other + seq[i + 1:]


def _rotate(seq: str, k: int) -> str:
    return seq[k:] + seq[:k]


class RankTest(unittest.TestCase):
    def test_the_mutant_clone_matches_the_mutant_not_its_parent(self):
        parent = _plain(5000, 1)
        mutant = _snp(parent, 2400)
        clone = revcomp(_rotate(mutant, 1234))         # any start, either strand
        best, runner = rm.rank(clone, [("parent", parent), ("mutant", mutant)])
        self.assertEqual(best.name, "mutant")
        self.assertEqual(best.differences, 0)
        self.assertEqual((runner.name, runner.differences), ("parent", 1))

    def test_the_closest_of_several_unrelated_designs(self):
        designs = [(f"p{i}", _plain(4000 + 500 * i, 10 + i)) for i in range(4)]
        clone = _rotate(_snp(designs[2][1], 1000), 777)
        ranked = rm.rank(clone, designs)
        self.assertEqual(ranked[0].name, "p2")
        self.assertEqual(ranked[0].differences, 1)
        self.assertTrue(all(c.tier == 2 for c in ranked[1:]), "unrelated designs don't align")

    def test_a_whole_design_is_preferred_to_an_insert_it_contains(self):
        plasmid = _plain(6000, 3)
        design = _snp(plasmid, 4500)                      # one difference, outside the insert
        insert = plasmid[1000:2000]                       # matches exactly
        best, second = rm.rank(plasmid, [("insert", insert), ("design", design)])
        self.assertEqual((best.name, best.tier), ("design", 0))
        self.assertEqual((second.name, second.tier, second.insert), ("insert", 1, True))

    def test_inserts_alone_are_ranked_by_their_own_differences(self):
        backbone = _plain(5000, 4)
        inserts = [(f"g{i}", _plain(800, 20 + i)) for i in range(5)]
        plasmid = backbone[:2500] + inserts[3][1] + backbone[2500:]
        ranked = rm.rank(plasmid, inserts)
        self.assertEqual(ranked[0].name, "g3")
        self.assertEqual(ranked[0].differences, 0, "the backbone around an insert isn't counted")

    def test_an_iupac_code_in_the_design_is_not_a_difference(self):
        plasmid = _plain(4000, 5)
        design = plasmid[:2000] + "N" + plasmid[2001:]
        (c,) = rm.rank(plasmid, [("d", design)])
        self.assertEqual(c.differences, 0)

    def test_a_marked_insert_is_one_whatever_its_length(self):
        plasmid = _plain(4000, 6)
        (c,) = rm.rank(plasmid, [("big", plasmid[:3000])], inserts=["big"])
        self.assertTrue(c.insert)
        (c,) = rm.rank(plasmid, [("big", plasmid[:3000])])
        self.assertFalse(c.insert)

    def test_a_marked_insert_of_the_plasmids_own_length_is_the_whole_design(self):
        plasmid = _plain(4000, 6)
        (c,) = rm.rank(plasmid, [("whole", plasmid)], inserts=["whole"])
        self.assertFalse(c.insert)
        self.assertEqual(c.tier, 0)


class ResolveTest(unittest.TestCase):
    def setUp(self):
        self.tmp = temp_dir(self)

    def _fasta(self, name: str, records: list[tuple[str, str]]) -> Path:
        p = self.tmp / name
        p.write_text("".join(f">{n} some description\n{s}\n" for n, s in records))
        return p

    def test_closest_writes_the_chosen_design_and_every_candidate(self):
        parent = _plain(3000, 7)
        mutant = _snp(parent, 1500)
        refs = self._fasta("set.fasta", [("parent", parent), ("mutant", mutant)])
        out = self.tmp / "10a_reference"
        path = rm.resolve(refs, "barcode05", _rotate(mutant, 50), out, mode="closest")
        self.assertEqual(path.read_text().splitlines()[0], ">mutant")
        rec = rm.read_match(out, "barcode05")
        self.assertEqual(rec["mode"], "closest")
        self.assertEqual(rec["chosen"], "mutant")
        self.assertEqual([c["name"] for c in rec["candidates"]], ["mutant", "parent"])
        self.assertEqual(rec["candidates"][1]["differences"], 1)

    def test_by_name_a_set_still_needs_the_barcode_in_a_record_name(self):
        a, b = _plain(3000, 8), _plain(3000, 9)
        refs = self._fasta("set.fasta", [("barcode01", a), ("barcode02", b)])
        out = self.tmp / "10a_reference"
        path = rm.resolve(refs, "barcode02", b, out, mode="name")
        self.assertEqual(path.read_text().splitlines()[0], ">barcode02")
        self.assertIsNone(rm.resolve(refs, "barcode03", b, out, mode="name"))

    def test_a_folder_of_designs_is_one_set(self):
        folder = self.tmp / "designs"
        folder.mkdir()
        a, b = _plain(3000, 10), _plain(3500, 11)
        (folder / "alpha.fasta").write_text(f">alpha\n{a}\n")
        (folder / "beta.fa").write_text(f"{''}>\n{b}\n")      # no name: the file's
        path = rm.resolve(folder, "barcode01", b, self.tmp / "out", mode="closest")
        self.assertEqual(path.read_text().splitlines()[0], ">beta")

    def test_an_unreadable_set_gives_none_so_the_steps_report_it(self):
        bad = self.tmp / "bad.fasta"
        bad.write_text(">x\nNOT-DNA!\n")
        self.assertIsNone(rm.resolve(bad, "barcode01", _plain(2000, 12), self.tmp / "out",
                                     mode="closest"))

    def test_an_unknown_mode_is_refused(self):
        with self.assertRaises(ValueError):
            rm.resolve(self.tmp, "barcode01", "ACGT", self.tmp / "out", mode="best")


class InsertAndSpanTest(unittest.TestCase):
    def test_a_marked_insert_of_70_percent_is_checked_as_a_region(self):
        plasmid = _plain(5000, 13)
        design = plasmid[500:4000]                         # 70%: a full check by length
        full = vs.compare(plasmid, design)
        self.assertNotEqual(full.status, "region")
        region = vs.compare(plasmid, design, insert=True)
        self.assertEqual(region.status, "region")
        self.assertEqual(region.variants, [])
        self.assertEqual(region.plasmid_span, (501, 4000))

    def test_the_span_of_an_insert_on_the_other_strand_and_across_base_1(self):
        plasmid = _plain(5000, 14)
        insert = (plasmid + plasmid)[4600:5400]            # crosses base 1
        c = vs.compare(plasmid, revcomp(insert))
        self.assertEqual(c.status, "region")
        self.assertEqual(c.plasmid_span, (4601, 400))

    def test_a_whole_design_spans_the_whole_plasmid(self):
        plasmid = _plain(4000, 15)
        c = vs.compare(revcomp(_rotate(plasmid, 900)), _snp(plasmid, 2000))
        self.assertEqual(c.plasmid_span, (1, 4000))

    def test_the_variant_step_names_the_reference_and_honours_inserts(self):
        tmp = temp_dir(self)
        plasmid = _plain(5000, 16)
        (tmp / "in").mkdir()
        (tmp / "in" / "barcode01.fasta").write_text(f">barcode01\n{plasmid}\n")
        ref = tmp / "ref.fasta"
        ref.write_text(f">partial_design\n{plasmid[100:3800]}\n")
        (r,) = vs.run(tmp / "in", tmp / "out", ref, inserts=("partial_design",))
        self.assertEqual((r.status, r.ref_name, r.insert), ("region", "partial_design", True))
        row = (tmp / "out" / vs.SUMMARY_FILENAME).read_text().splitlines()[1].split("\t")
        self.assertEqual(row[-3:], ["partial_design", "yes", "101-3800"])

    def test_the_variant_step_can_pick_the_closest_itself(self):
        tmp = temp_dir(self)
        parent = _plain(4000, 17)
        mutant = _snp(parent, 900)
        (tmp / "in").mkdir()
        (tmp / "in" / "barcode01.fasta").write_text(f">barcode01\n{parent}\n")
        ref = tmp / "set.fasta"
        ref.write_text(f">mutant\n{mutant}\n>parent\n{parent}\n")
        (r,) = vs.run(tmp / "in", tmp / "out", ref, match="closest")
        self.assertEqual((r.ref_name, r.status), ("parent", "identical"))
        rec = json.loads((tmp / "out" / "reference_match" / "barcode01.match.json").read_text())
        self.assertEqual(rec["chosen"], "parent")


class PipelineTest(unittest.TestCase):
    """run_barcode picks the reference once, before reorient, and variants uses the same."""

    def test_reorient_and_variants_both_use_the_closest_design(self):
        from validation_engine import pipeline
        from validation_engine.config import PipelineConfig

        tmp = temp_dir(self)
        parent = _plain(4000, 18)
        mutant = _snp(parent, 3000)
        refs = tmp / "set.fasta"
        refs.write_text(f">parent\n{parent}\n>mutant\n{mutant}\n")
        sub = tmp / "barcode01"
        (sub / "09_polish").mkdir(parents=True)
        (sub / "09_polish" / "barcode01.fasta").write_text(
            f">barcode01\n{revcomp(_rotate(mutant, 1500))}\n")
        config = PipelineConfig(reference_match="closest", report_annotation=False)
        seen = {}

        def fake_variants(final_dir, out_dir, references, **kw):
            seen["variants"] = Path(references)
            return []
        with mock.patch.object(pipeline.variants_step, "run", fake_variants), \
                mock.patch.object(pipeline.support_step, "run", lambda *a, **k: []), \
                mock.patch.object(pipeline.heterogeneity_step, "run", lambda *a, **k: []), \
                mock.patch.object(pipeline.structural_step, "run", lambda *a, **k: []):
            res = pipeline.run_barcode("barcode01", tmp / "raw", sub, config,
                                       references=refs, start="reorient")
        self.assertNotEqual(res.status, "error", res.error)
        chosen = sub / "10a_reference" / "barcode01.reference.fasta"
        self.assertEqual(seen["variants"], chosen)
        self.assertEqual(chosen.read_text().splitlines()[0], ">mutant")
        # rotated and turned to the design's own start and strand
        final = "".join(sub.joinpath("10_reorient", "barcode01.fasta").read_text()
                        .splitlines()[1:])
        self.assertEqual(final, mutant)

    def test_a_sample_that_did_not_assemble_fails_as_it_does_without_references(self):
        # polishing wrote no plasmid (too few reads): the reference step read the missing
        # 09_polish FASTA and the sample ended as a FileNotFoundError, not "no assembly"
        from validation_engine import pipeline
        from validation_engine.config import PipelineConfig

        tmp = temp_dir(self)
        refs = tmp / "set.fasta"
        refs.write_text(f">parent\n{_plain(4000, 18)}\n")
        results = {}
        for mode, references in (("none", None), ("closest", refs), ("name", refs)):
            sub = tmp / mode / "barcode01"
            (sub / "09_polish").mkdir(parents=True)
            config = PipelineConfig(reference_match="name" if mode == "none" else mode,
                                    report_annotation=False)
            with mock.patch.object(pipeline.variants_step, "run", lambda *a, **k: []), \
                    mock.patch.object(pipeline.support_step, "run", lambda *a, **k: []), \
                    mock.patch.object(pipeline.heterogeneity_step, "run", lambda *a, **k: []), \
                    mock.patch.object(pipeline.structural_step, "run", lambda *a, **k: []):
                res = pipeline.run_barcode("barcode01", tmp / "raw", sub, config,
                                           references=references, start="reorient")
            with self.subTest(mode=mode):
                self.assertEqual(res.status, "ok", res.error)
                self.assertFalse(res.produced)
                self.assertFalse((sub / pipeline.ERROR_FILENAME).exists())
                self.assertFalse(any(sub.glob("10a_reference/*")))
            results[mode] = (res.status, res.produced, res.length)
        self.assertEqual(results["closest"], results["none"])
        self.assertEqual(results["name"], results["none"])


if __name__ == "__main__":
    unittest.main()

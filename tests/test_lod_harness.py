"""scripts/benchmark/lod/: the limits-of-detection harness and its scorer (K2).

Every archived set of results (archive/<engine>.jsonl.gz) scores to its committed cells
(expected_<engine>.tsv) exactly: 995edd2's are the paper's Table 3. Also: the grid is the
4,410 runs plus the 720-run extension, run ids and seeds are as they were, the LoD and its
Clopper-Pearson bound, the checks read from the reasons, and one mixture of each kind built
from a small made-up dataset, with the edits where they should be.

Run:  python -m unittest tests.test_lod_harness -v
"""

from __future__ import annotations

import gzip
import importlib
import json
import random
import sys
import unittest
from pathlib import Path

from tests._support import requires, temp_dir

ROOT = Path(__file__).resolve().parents[1]
LOD = ROOT / "scripts" / "benchmark" / "lod"
if str(LOD) not in sys.path:
    sys.path.insert(0, str(LOD))
mix = importlib.import_module("mix")
run_lod = importlib.import_module("run_lod")
score_lod = importlib.import_module("score_lod")

COMP = str.maketrans("ACGT", "TGCA")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


class ArchiveTest(unittest.TestCase):

    def test_every_archive_scores_to_its_expected_cells(self):
        archives = sorted((LOD / "archive").glob("*.jsonl.gz"))
        self.assertIn("995edd2.jsonl.gz", [a.name for a in archives])
        for arc in archives:
            engine = arc.name[: -len(".jsonl.gz")]
            with self.subTest(engine=engine):
                s = score_lod.Scored(score_lod.load([arc]))
                got = [{c: str(r[c]) for c in score_lod.CELL_COLUMNS} for r in s.cells()]
                want = score_lod.read_tsv(LOD / f"expected_{engine}.tsv")
                self.assertEqual(got, want)

    def test_the_995edd2_archive_is_table_3(self):
        s = score_lod.Scored(score_lod.load([LOD / "archive" / "995edd2.jsonl.gz"]))
        self.assertEqual(len(s.all), 4410)
        self.assertEqual(s.errors, [])
        lod = {(r["kind"], r["reads"], r["depth"]): r["lod95_flagged"] for r in s.lod_rows()}
        # the summary row of F3_RESULTS_release.md, sup and hac at 100x, 500x, 2,000x
        self.assertEqual([lod[("plasmid", t, d)] for t in ("sup", "hac") for d in (100, 500, 2000)],
                         ["20%", "15%", "15%", "15%", "15%", "15%"])
        self.assertEqual([lod[("del10", t, d)] for t in ("sup", "hac") for d in (100, 500, 2000)],
                         ["50%", "30%", "30%", "30%", "30%", "30%"])
        self.assertEqual(score_lod.lod_range(s.lod_rows(), score_lod.SECOND_PLASMID_KINDS),
                         (15, 30))
        self.assertEqual(score_lod.lod_range(s.lod_rows(), score_lod.SECOND_VERSION_KINDS),
                         (20, 50))

    def test_the_archive_holds_no_paths(self):
        with gzip.open(LOD / "archive" / "995edd2.jsonl.gz", "rt") as fh:
            text = fh.read()
        for bad in ("/home/", "/Users/", "/tmp/"):
            self.assertNotIn(bad, text)

    def test_stored_flags_are_the_reasons_read_again(self):
        with gzip.open(LOD / "archive" / "995edd2.jsonl.gz", "rt") as fh:
            for line in fh:
                r = json.loads(line)
                f = run_lod.classify(r["reasons"])
                for k in ("second_plasmid", "second_version", "mixed_clone", "structural"):
                    self.assertEqual(f[k], r[k], r["id"])


class GridTest(unittest.TestCase):

    def test_grid_sizes_and_ids(self):
        rel = mix.release_jobs()
        self.assertEqual(len(rel), 4410)
        self.assertEqual(len({mix.run_id(j) for j in rel}), 4410)
        ext = mix.extension_jobs()
        self.assertEqual(len(ext), 720)
        self.assertEqual({j["kind"] for j in ext}, {"snp", "mixed3"})
        self.assertTrue(all(j["frac"] < 0.10 for j in ext))
        self.assertEqual(mix.run_id(dict(clone="barcode09", kind="mixed3", frac=0.15, depth=100,
                                         type="hac", seed=4)),
                         "barcode09-mixed3-0.15-100-hac-4")
        # the shuffle is seeded: the first run of the release grid never moves
        self.assertEqual(mix.run_id(rel[0]), mix.run_id(mix.release_jobs()[0]))
        self.assertEqual(len(mix.release_jobs(range(10))), 8820)

    def test_the_second_version_subset(self):
        jobs = run_lod.jobs_for("second-version", range(5))
        self.assertEqual(len(jobs), 2700)
        self.assertEqual({j["kind"] for j in jobs}, set(mix.EDITED))
        self.assertTrue(all(j["frac"] >= 0.15 for j in jobs))
        rel = {mix.run_id(j) for j in mix.release_jobs()}
        self.assertTrue({mix.run_id(j) for j in jobs} <= rel)

    @requires("mappy")
    def test_a_second_version_is_checked_against_the_other_version(self):
        from validation_engine.steps import second_version as V
        rng = random.Random(4)
        design = "".join(rng.choice("ACGT") for _ in range(3000))
        edit = design[:1000] + design[1010:]
        folder = temp_dir(self) / "16_second"
        folder.mkdir()
        V.write_summary(folder / V.SUMMARY_FILENAME,
                        [V.VersionResult("barcode01", status="built", share=0.3)])
        (folder / f"barcode01{V.FASTA_SUFFIX}").write_text(f">v\n{edit[500:] + edit[:500]}\n")
        # delivered the design: the other version is the edit
        got = run_lod.second_version([folder.parent / "none", folder], design, design, edit)
        self.assertEqual((got["second_version_file"], got["second_version_exact"],
                          got["second_version_status"], got["second_version_share"]),
                         (True, True, "built", 0.3))
        # delivered the edit: the other version is the design, which this isn't
        self.assertFalse(run_lod.second_version([folder], edit, design, edit)
                         ["second_version_exact"])
        # delivered neither: nothing to hold it to
        self.assertIsNone(run_lod.second_version([folder], design[5:], design, edit)
                          ["second_version_exact"])

    def test_seeds_parse(self):
        self.assertEqual(run_lod.parse_seeds("0-4"), [0, 1, 2, 3, 4])
        self.assertEqual(run_lod.parse_seeds("0-2,7"), [0, 1, 2, 7])


class ScorerTest(unittest.TestCase):

    def test_clopper_pearson_lower_bound(self):
        self.assertAlmostEqual(score_lod.lower95(15, 15), 0.782, places=3)
        self.assertEqual(score_lod.lower95(0, 15), 0.0)
        self.assertAlmostEqual(score_lod.lower95(14, 15), 0.681, places=3)

    def test_lod_is_the_lowest_share_caught_there_and_above(self):
        rs = []
        hits = {0.1: 10, 0.2: 15, 0.3: 14, 0.5: 15}      # 14/15 at 30% breaks the run
        for frac, k in hits.items():
            for i in range(15):
                rs.append(dict(kind="snp", type="sup", depth=100, frac=frac, seed=i,
                               id=f"x{frac}{i}", verdict="WARN", exact_A=True,
                               exact_variant=False, length=1,
                               reasons="possible second version (x)" if i < k else ""))
        s = score_lod.Scored(rs)
        self.assertEqual(s.lod("snp", "sup", 100), (0.5, True))
        self.assertEqual(s.lod("snp", "sup", 100, fail=True), (None, False))  # not recorded
        for r in rs:
            r.update(run_lod.classify_fail([]), second_version_fail=bool(r["reasons"]))
        self.assertEqual(s.lod("snp", "sup", 100, fail=True), (0.5, True))

    def test_checks_read_from_the_reasons(self):
        f = run_lod.classify("possible minority clone: about 5% of the molecules carry 3 "
                             "differences together")
        self.assertTrue(f["minority_clone"])
        self.assertFalse(f["second_version"])
        self.assertIn("minority_clone", score_lod.RELEVANT["mixed3"])
        ff = run_lod.classify_fail(["mixed clone: two versions ...",
                                    "not a single plasmid: about 30% ..."])
        self.assertTrue(ff["mixed_clone_fail"] and ff["second_plasmid_fail"])
        self.assertFalse(ff["second_version_fail"])


def _design(rng: random.Random, n: int) -> str:
    out: list[str] = []
    while len(out) < n:
        b = rng.choice("ACGT")
        if len(out) >= 2 and out[-1] == out[-2] == b:
            continue
        out.append(b)
        if "".join(out[-4:]) in ("GATC",) or "".join(out[-5:]) in ("CCAGG", "CCTGG"):
            out.pop()
    return "".join(out)


def _dataset(test) -> Path:
    """FBC24981 reads of three made-up clones (barcode55, its partner barcode01, and
    barcode60), exact substrings of each circular design on both strands."""
    root = temp_dir(test)
    refs = root / "analysis" / "inputs" / "references" / "full_reference"
    refs.mkdir(parents=True)
    rng = random.Random(3)
    sheet = ["alias,barcode,approx_size,insert_reference,full_reference"]
    for bc in ("barcode55", "barcode01", "barcode60"):
        alias = f"sample_{bc[-2:]}"
        d = _design(rng, 3200)
        sheet.append(f"{alias},{bc},{len(d)},,")
        (refs / f"{alias}.full_reference.fasta").write_text(f">{alias}\n{d}\n")
        for kind in ("sup", "hac"):
            folder = root / "basecalls" / kind / "FBC24981" / bc
            folder.mkdir(parents=True)
            lines = []
            for i in range(150):
                start, length = rng.randrange(len(d)), rng.randint(1500, 2600)
                s = (d + d)[start:start + length]
                if i % 2:
                    s = rc(s)
                lines.append(f"@{bc}-{kind}-{i} runid=x\n{s}\n+\n{'5' * len(s)}\n")
            with gzip.open(folder / "reads.fastq.gz", "wt") as fh:
                fh.write("".join(lines))
    (root / "analysis" / "inputs" / "sample_sheet.csv").write_text("\n".join(sheet) + "\n")
    return root


@requires("mappy")
class MixtureTest(unittest.TestCase):

    def setUp(self):
        mix.configure(_dataset(self))

    def tearDown(self):
        mix.configure(Path("/nonexistent"))

    def _run(self, kind, frac=0.5):
        return dict(clone="barcode55", kind=kind, frac=frac, depth=20, type="sup", seed=0)

    def test_each_kind_puts_its_edit_in_the_reads(self):
        pool = {r[0]: r for r in mix.pool("barcode55", "sup")}
        d = mix.design("barcode55")
        for kind in mix.EDITED:
            with self.subTest(kind=kind):
                reads, adm = mix.build(self._run(kind))
                self.assertGreater(adm["of"], 0)
                self.assertEqual(adm["admixed"], round(0.5 * adm["of"]))
                changed = [r for r in reads if r != pool[r[0]]]
                self.assertEqual(len(changed), adm["admixed"])
                p = mix.sites("barcode55")[kind][0]
                if kind == "ins1k":            # the inserted bases carry read errors
                    for r in changed:
                        self.assertGreater(len(r[1]), len(pool[r[0]][1]) + 1000)
                    continue
                # the edited molecule around the (first) site, as the variant has it
                probe = mix.variant("barcode55", kind)[p - 20:p + 20]
                self.assertNotIn(probe, d + d)
                carried = sum(probe in r[1] or rc(probe) in r[1] for r in changed)
                if kind == "mixed3":           # a read may cover only the other sites
                    self.assertGreater(carried, 0)
                else:
                    self.assertEqual(carried, adm["admixed"])
                    self.assertEqual(sum(rc(probe) in r[1] for r in changed),
                                     adm["admixed_reverse"])

    def test_a_second_plasmid_and_the_controls(self):
        reads, adm = mix.build(self._run("plasmid", 0.3))
        partner = {r[0] for r in mix.pool("barcode01", "sup")}
        self.assertEqual(adm["admixed"], sum(r[0] in partner for r in reads))
        self.assertGreater(adm["admixed"], 0)
        reads, adm = mix.build(self._run("control", 0.0))
        self.assertEqual(adm["admixed"], 0)
        self.assertGreaterEqual(sum(len(r[1]) for r in reads), 20 * 3200)

    def test_the_same_run_gives_the_same_reads(self):
        a, _ = mix.build(self._run("del10"))
        b, _ = mix.build(self._run("del10"))
        self.assertEqual(a, b)
        c, _ = mix.build(dict(self._run("del10"), seed=1))
        self.assertNotEqual(a, c)


if __name__ == "__main__":
    unittest.main()

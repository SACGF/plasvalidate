"""Where a second plasmid comes from: the other plasmids of the same run.

Each barcode was judged alone, so a sample that is "not a single plasmid" could only say "a
different molecule". On plasmid_2025.04 the reads barcode17's plasmid doesn't explain are
barcode24's plasmid (32-33%, both flow cells), barcode11's are barcode21's and barcode09's,
barcode26's 5-6% match nothing in the run, and a clean sample carries ~0.04% of other barcodes'
reads (real barcode bleed). After every barcode has finished, each sample's unexplained
plasmid-length reads are mapped against every delivered plasmid of the run and named:

- a mix: 2% or more of the plasmid-length reads, from 3 or more reads, and above the run's
  bleed level (3x the run's median): "x% of the plasmid-length reads match barcodeNN's plasmid";
- smaller: kept in the table as "low", not flagged;
- plasmids too alike for a read to tell apart are named as one group.

Labels only: no verdict changes, and no advice about the lab.

Run:  python -m unittest tests.test_crosscheck -v
"""

from __future__ import annotations

import gzip
import random
import unittest
from pathlib import Path

from tests._support import requires_mappy, temp_dir
from validation_engine import crosscheck as X
from validation_engine import qc


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _reads_of(plasmid: str, n: int, seed: int) -> list[str]:
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        k = rng.randrange(len(plasmid))
        out.append(plasmid[k:] + plasmid[:k])
    return out


A, B, C = _plain(5000, 1), _plain(5200, 2), _plain(4800, 3)


@requires_mappy
class TestMatch(unittest.TestCase):
    def test_a_second_plasmid_from_the_run_is_named(self):
        samples = [
            X.Sample("barcode01", A, _reads_of(B, 60, 4) + _reads_of(C, 2, 5)
                     + [_plain(4000, 900 + i) for i in range(5)], unexplained=67,
                     informative=1000),
            X.Sample("barcode02", B, [], unexplained=0, informative=900),
            X.Sample("barcode03", C, [], unexplained=0, informative=800),
        ]
        res = X.match(samples)["barcode01"]
        got = {s.barcodes: (s.reads, s.level) for s in res.sources}
        self.assertEqual(got, {("barcode02",): (60, "mix"), ("barcode03",): (2, "low")})
        b = next(s for s in res.sources if s.barcodes == ("barcode02",))
        self.assertAlmostEqual(b.share, 0.060, places=3)       # 60/67 of 67/1000
        self.assertEqual(res.reads_checked, 67)

    def test_its_own_reads_and_other_dna_are_not_a_source(self):
        samples = [X.Sample("barcode01", A, _reads_of(A, 20, 6) + [_plain(4000, 7)],
                            unexplained=21, informative=500),
                   X.Sample("barcode02", B, [], unexplained=0, informative=500)]
        self.assertEqual(X.match(samples)["barcode01"].sources, [])

    def test_two_plasmids_that_match_equally_are_both_named(self):
        B2 = B[:1000] + ("A" if B[1000] != "A" else "C") + B[1001:]      # one base apart
        samples = [X.Sample("barcode01", A, _reads_of(B, 30, 8), unexplained=30,
                            informative=300),
                   X.Sample("barcode02", B, [], unexplained=0, informative=300),
                   X.Sample("barcode03", B2, [], unexplained=0, informative=300)]
        src = X.match(samples)["barcode01"].sources
        self.assertEqual([s.barcodes for s in src], [("barcode02", "barcode03")])

    def test_a_sibling_on_the_same_backbone_is_told_apart_by_its_insert(self):
        backbone = _plain(3500, 9)
        s1, s2 = backbone + _plain(1500, 10), backbone + _plain(1500, 11)
        samples = [X.Sample("barcode05", s1, _reads_of(s2, 25, 12), unexplained=25,
                            informative=250),
                   X.Sample("barcode06", s2, [], unexplained=0, informative=250),
                   X.Sample("barcode07", A, [], unexplained=0, informative=250)]
        src = X.match(samples)["barcode05"].sources
        self.assertEqual([(s.barcodes, s.reads) for s in src], [(("barcode06",), 25)])

    def test_a_longer_plasmid_carrying_a_smaller_one_is_not_that_plasmid(self):
        # barcode26's second plasmid (~8.5 kb, not in the run) carries sequence of two smaller
        # plasmids in the run: its reads align over all of them, but only over part of the read
        big = B + _plain(3500, 17)
        samples = [X.Sample("barcode01", A, _reads_of(big, 20, 18), unexplained=20,
                            informative=400),
                   X.Sample("barcode02", B, [], unexplained=0, informative=400)]
        self.assertEqual(X.match(samples)["barcode01"].sources, [])

    def test_a_single_read_is_not_a_source(self):
        samples = [X.Sample("barcode01", A, _reads_of(B, 1, 13), unexplained=1,
                            informative=500),
                   X.Sample("barcode02", B, [], unexplained=0, informative=500)]
        self.assertEqual(X.match(samples)["barcode01"].sources, [])

    def test_a_sample_without_a_plasmid_is_skipped_as_a_target(self):
        samples = [X.Sample("barcode01", A, _reads_of(B, 5, 14), unexplained=5,
                            informative=500),
                   X.Sample("barcode02", "", _reads_of(A, 5, 15), unexplained=5,
                            informative=0)]
        res = X.match(samples)
        self.assertEqual(res["barcode01"].sources, [])
        self.assertEqual(res["barcode02"].sources, [])


class TestMixLevel(unittest.TestCase):
    def test_the_bleed_level_is_three_times_the_runs_median(self):
        self.assertAlmostEqual(X.bleed_cut([0.004] * 6 + [0.3, 0.5]), 0.012)
        self.assertAlmostEqual(X.bleed_cut([0.02, 0.02]), 0.0)          # too few samples

    def test_a_mix_needs_two_percent_three_reads_and_to_clear_the_bleed_level(self):
        self.assertEqual(X.level(0.02, 3, 0.0), "mix")
        self.assertEqual(X.level(0.0199, 50, 0.0), "low")
        self.assertEqual(X.level(0.30, 2, 0.0), "low")
        self.assertEqual(X.level(0.03, 9, 0.04), "low")

    def test_overlapping_ties_are_one_group(self):
        # barcode66 (local run): reads matched 39/64/67/68, 64/67 or 64/67/68 equally
        got = X._groups({("b39", "b64", "b67", "b68"): 36, ("b64", "b67"): 31,
                         ("b64", "b67", "b68"): 8, ("b76", "b77"): 2})
        self.assertEqual(got, {("b64", "b67"): 75, ("b76", "b77"): 2})    # 39, 68 ruled out

    def test_too_few_reads_rule_nothing_out(self):
        got = X._groups({("b01", "b02", "b03"): 2, ("b01", "b02"): 2})
        self.assertEqual(got, {("b01", "b02", "b03"): 4})


class TestWords(unittest.TestCase):
    def test_the_label_names_the_source_without_advice(self):
        above = X.Source(("barcode24",), 30, 0.331, "mix")
        bleed = X.Source(("barcode14",), 2, 0.003, "low")
        tie = X.Source(("barcode09", "barcode21"), 12, 0.2, "mix")
        many = X.Source(tuple(f"barcode{i:02d}" for i in range(1, 17)), 4, 0.024, "mix")
        self.assertEqual(X.describe(above, {"barcode24": "pUC-GFP"}),
                         "33.1% of the plasmid-length reads match barcode24's plasmid "
                         "(pUC-GFP) in this run")
        self.assertIn("below the 2% a mix needs", X.describe(bleed, {}))
        self.assertIn("the plasmid of barcode09 or barcode21, too alike for the reads to tell "
                      "apart", X.describe(tie, {}))
        self.assertIn("one of 16 plasmids too alike for the reads to tell apart (barcode01, barcode02, barcode03 "
                      "and 13 more)", X.describe(many, {}))


@requires_mappy
class TestSampleFiles(unittest.TestCase):
    def test_a_sample_is_written_and_read_back(self):
        d = temp_dir(self)
        X.write_sample(d, "barcode01", ["ACGT" * 300, "TTGA" * 300], unexplained=40,
                       informative=900)
        s = X.load_sample(d, "barcode01", "GGCC" * 500)
        self.assertEqual((s.reads, s.unexplained, s.informative),
                         (["ACGT" * 300, "TTGA" * 300], 40, 900))
        with gzip.open(d / "barcode01.unexplained.fasta.gz", "rt") as fh:
            self.assertTrue(fh.read().startswith(">"))

    def test_a_sample_that_wrote_nothing_loads_as_none(self):
        self.assertIsNone(X.load_sample(temp_dir(self), "barcode01", A))


@requires_mappy
class TestTheMixedClonePassKeepsTheReads(unittest.TestCase):
    def test_unexplained_reads_are_kept_including_a_siblings(self):
        from validation_engine.steps import heterogeneity as H
        backbone = _plain(3500, 20)
        own, sib = backbone + _plain(1500, 21), backbone + _plain(1500, 22)
        d = temp_dir(self)
        (d / "bc.fasta").write_text(f">bc\n{own}\n")
        reads = _reads_of(own, 150, 23) + _reads_of(sib, 30, 24)   # sib: 70% aligns to own
        with open(d / "bc.fastq", "w") as fh:
            for i, r in enumerate(reads):
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        H.analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out")
        s = X.load_sample(d / "out", "bc", own)
        self.assertEqual((s.informative, s.unexplained, len(s.reads)), (180, 30, 30))
        self.assertTrue(all(r in sib + sib for r in s.reads))

    def test_the_kept_sample_is_bounded(self):
        from validation_engine.steps import heterogeneity as H
        d = temp_dir(self)
        (d / "bc.fasta").write_text(f">bc\n{A}\n")
        with open(d / "bc.fastq", "w") as fh:
            for i, r in enumerate(_reads_of(B, 40, 25)):
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        H.analyze_barcode("bc", d / "bc.fasta", d / "bc.fastq", d / "out",
                          H.HetParams(unexplained_sample=10))
        s = X.load_sample(d / "out", "bc", A)
        self.assertEqual((s.unexplained, len(s.reads)), (40, 10))


def _rc(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _edit(s: str, positions) -> str:
    out = list(s)
    for p in positions:
        out[p] = "A" if out[p] != "A" else "C"
    return "".join(out)


@requires_mappy
class TestSamePlasmid(unittest.TestCase):
    """The sequence delivered for one sample is another sample's plasmid: barcode11 on FBC27848
    came out as barcode21's plasmid, 4 bases apart, so its reads counted as its own."""

    def _samples(self, **plasmids):
        return [X.Sample(bc, seq, [], 0, 100) for bc, seq in plasmids.items()]

    def test_the_same_plasmid_a_few_bases_apart_is_found_whatever_its_rotation_or_strand(self):
        a2 = _edit(A, (100, 2000, 3000, 4000))
        a2 = _rc(a2[1234:] + a2[:1234])
        got = X.same_plasmids(self._samples(barcode11=A, barcode21=a2, barcode05=B))
        self.assertEqual(got, {"barcode11": [("barcode21", 4)], "barcode21": [("barcode11", 4)]})

    def test_different_plasmids_or_a_part_of_one_are_not_the_same(self):
        part = A[:4500]                                  # 500 bp missing
        many = _edit(A, range(0, 5000, 50))              # 100 differences, 2%
        self.assertEqual(X.same_plasmids(self._samples(barcode01=A, barcode02=part)), {})
        self.assertEqual(X.same_plasmids(self._samples(barcode01=A, barcode03=many)), {})

    def test_a_stretch_the_alignment_clips_off_still_counts_as_different(self):
        clipped = _plain(80, 41) + A[80:]                 # same length, first 80 bases unrelated
        self.assertEqual(X.same_plasmids(self._samples(barcode01=A, barcode02=clipped)), {})

    def test_identical_plasmids_are_zero_apart(self):
        got = X.same_plasmids(self._samples(barcode01=A, barcode02=A))
        self.assertEqual(got["barcode01"], [("barcode02", 0)])

    def test_the_words(self):
        # how close, not "the same plasmid": two clones 6 bases apart are different plasmids
        # (#29); 1.3.5 (Ashi): the identity with the bases alike, "100%" only when none differs
        self.assertEqual(X.describe_same([("barcode03", 6)], {}, 6361),
                         "99.91% identity (6,355/6,361 bp) with the plasmid of barcode03: "
                         "possibly the same plasmid, or a mix-up between wells")
        self.assertEqual(X.describe_same([("barcode02", 0)], {"barcode02": "pUC"}, 5000),
                         "100% identity (5,000/5,000 bp) with the plasmid of barcode02 (pUC)")
        self.assertEqual(X.describe_same([("barcode02", 1), ("barcode03", 2)], {}, 5000),
                         "99.98% identity (4,999/5,000 bp) with the plasmid of barcode02, and "
                         "99.96% identity (4,998/5,000 bp) with the plasmid of barcode03: "
                         "possibly the same plasmid, or a mix-up between wells")
        self.assertEqual(X.describe_same([("barcode02", 0), ("barcode04", 0),
                                          ("barcode03", 2)], {}, 5000),
                         "100% identity (5,000/5,000 bp) with the plasmids of barcode02 and "
                         "barcode04, and 99.96% identity (4,998/5,000 bp) with the plasmid of "
                         "barcode03: possibly the same plasmid, or a mix-up between wells")
        # without a length (a label stored before the identity was), the bases alone
        self.assertEqual(X.describe_same([("barcode21", 4)], {}),
                         "differs from the plasmid of barcode21 by only 4 bases: possibly the "
                         "same plasmid, or a mix-up between wells")

    def test_the_identity_is_never_rounded_up_to_identical(self):
        self.assertEqual(X.identity(6, 6361), "99.91%")
        self.assertEqual(X.identity(0, 6361), "100.00%")
        self.assertEqual(X.identity(1, 30000), "99.99%")      # 99.997% would round to 100.00%
        self.assertEqual(X.identity(2, 1500), "99.87%")       # the 2-base floor on a small one
        self.assertIsNone(X.identity(3, None))

    def test_groups_join_samples_that_share_a_plasmid(self):
        same = {"b1": [("b2", 1), ("b3", 2)], "b2": [("b1", 1)], "b3": [("b1", 2)],
                "b7": [("b8", 0)], "b8": [("b7", 0)]}
        self.assertEqual(X.same_groups(same), [(("b1", "b2", "b3"), 2), (("b7", "b8"), 0)])


def _cli_run(test) -> Path:
    """A published auto run with three barcodes; barcode01 carries barcode02's reads."""
    d = temp_dir(test)
    plasmids = {"barcode01": A, "barcode02": B, "barcode03": C}
    rows = ["barcode\tverdict\tsecond_species_share\treads_informative\treads_explained"]
    for bc, seq in plasmids.items():
        sub = d / "barcodes" / bc
        (sub / "09_polish").mkdir(parents=True)
        (sub / "09_polish" / f"{bc}.fasta").write_text(f">{bc}\n{seq}\n")
        # barcode01: 40 reads of barcode02's plasmid (a mix) and 2 of barcode03's (low)
        reads = _reads_of(B, 40, 16) + _reads_of(C, 2, 19) if bc == "barcode01" else []
        X.write_sample(sub / "14_heterogeneity", bc, reads, unexplained=len(reads),
                       informative=200)
        rows.append(f"{bc}\thomogeneous\t{0.2 if bc == 'barcode01' else 0.0}\t200\t"
                    f"{200 - len(reads)}")
    (d / "14_heterogeneity").mkdir()
    for sub, text in (("05_subsample/subsample_summary.tsv",
                       "barcode\tachieved_coverage\tunique_coverage\tstatus\n"),
                      ("09_polish/polish_summary.tsv",
                       "barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\n")):
        (d / sub).parent.mkdir(parents=True, exist_ok=True)
        extra = "".join(f"{bc}\t60\t150\tok\n" if "subsample" in sub
                        else f"{bc}\t{len(seq)}\t0\tok\t\n" for bc, seq in plasmids.items())
        (d / sub).write_text(text + extra)
    (d / "14_heterogeneity" / "heterogeneity_summary.tsv").write_text("\n".join(rows) + "\n")
    return d


@requires_mappy
class TestRunLevel(unittest.TestCase):
    def test_the_run_pass_writes_a_table(self):
        d = _cli_run(self)
        X.run(d)
        lines = (d / X.TABLE).read_text().splitlines()
        head = lines[0].split("\t")
        rows = [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]
        by = {r["barcode"]: r for r in rows}
        b01 = {r["source"]: r for r in rows if r["barcode"] == "barcode01"}
        self.assertEqual(b01["barcode02"]["level"], "mix")
        self.assertEqual(b01["barcode03"]["level"], "low")
        self.assertAlmostEqual(float(b01["barcode02"]["share"]), 0.2, places=3)
        self.assertEqual(by["barcode02"]["source"], "")               # checked, nothing found

    def test_qc_names_the_source_and_keeps_the_verdict(self):
        d = _cli_run(self)
        before = {r.barcode: (r.verdict, r.reasons) for r in qc.run(d)}
        X.run(d)
        after = {r.barcode: r for r in qc.run(d)}
        rec = after["barcode01"]
        self.assertEqual(rec.verdict, before["barcode01"][0])
        self.assertEqual(rec.second_plasmid_source,
                         "20.0% of the plasmid-length reads match barcode02's plasmid in "
                         "this run; 1.0% of the plasmid-length reads match barcode03's "
                         "plasmid in this run, below the 2% a mix needs")
        self.assertTrue(any("match barcode02's plasmid" in r for r in rec.reasons),
                        rec.reasons)
        self.assertFalse(any("barcode03" in r for r in rec.reasons), rec.reasons)
        out = temp_dir(self) / "qc.tsv"
        qc.write_tsv(out, list(after.values()))
        head, *rows = out.read_text().splitlines()
        col = head.split("\t").index("second_plasmid_source")
        self.assertIn("barcode02", rows[0].split("\t")[col])

    def test_a_rerun_without_kept_reads_leaves_no_old_table(self):
        d = _cli_run(self)
        X.run(d)
        for f in d.glob("barcodes/*/14_heterogeneity/*.unexplained.*"):
            f.unlink()
        X.run(d)
        self.assertFalse((d / X.TABLE).exists())

    def test_the_command_line_runs_it_unless_told_not_to(self):
        from validation_engine import cli
        args = cli.build_parser().parse_args(["auto", "reads", "-o", "out", "--no-crosscheck"])
        self.assertTrue(args.no_crosscheck)
        d = _cli_run(self)
        cli._crosscheck(d, enabled=True)
        self.assertTrue((d / X.TABLE).exists())
        cli._crosscheck(d, enabled=False)                 # and an old table goes
        self.assertFalse((d / X.TABLE).exists())

    def test_the_run_pass_names_a_sample_whose_plasmid_is_anothers(self):
        d = _cli_run(self)
        a2 = _edit(A, (10, 20, 30))
        (d / "barcodes" / "barcode03" / "09_polish" / "barcode03.fasta").write_text(
            f">barcode03\n{a2}\n")
        X.run(d)
        rec = {r.barcode: r for r in qc.run(d)}
        # each sample's line is over its own plasmid's length (1.3.5)
        said = ("99.94% identity ({}) with the plasmid of {}: possibly the same plasmid, or a "
                "mix-up between wells")
        self.assertEqual(rec["barcode01"].same_plasmid_as,
                         said.format("4,997/5,000 bp", "barcode03"))
        self.assertEqual(rec["barcode03"].same_plasmid_as,
                         said.format("4,797/4,800 bp", "barcode01"))
        self.assertIsNone(rec["barcode02"].same_plasmid_as)
        out = temp_dir(self) / "qc.tsv"
        qc.write_tsv(out, list(rec.values()))
        head, *rows = out.read_text().splitlines()
        col = head.split("\t").index("same_plasmid_as")
        self.assertEqual(rows[0].split("\t")[col], said.format("4,997/5,000 bp", "barcode03"))

    def test_no_table_means_no_label(self):
        rec = {r.barcode: r for r in qc.run(_cli_run(self))}["barcode01"]
        self.assertIsNone(rec.second_plasmid_source)


def _threaded_run(test, order: list[str]) -> Path:
    """A finished run of eight barcodes, their subtrees written in *order*: mixes from other
    wells, two near-identical plasmids, one well's plasmid another's, and a second plasmid."""
    d = temp_dir(test)
    b2 = _edit(B, (700, 2100))
    plasmids = {"barcode01": A, "barcode02": B, "barcode03": C, "barcode04": b2,
                "barcode05": _edit(A, (10, 20, 30)), "barcode06": _plain(6100, 61),
                "barcode07": _plain(3900, 71), "barcode08": ""}
    reads = {"barcode01": _reads_of(B, 30, 81) + _reads_of(C, 4, 82),
             "barcode03": _reads_of(plasmids["barcode06"], 12, 83) + [_plain(3000, 84)],
             "barcode06": _reads_of(b2, 9, 85) + _reads_of(A, 2, 86),
             "barcode08": _reads_of(plasmids["barcode07"], 40, 87)}
    for bc in order:
        sub = d / "barcodes" / bc
        (sub / "09_polish").mkdir(parents=True)
        if plasmids[bc]:
            (sub / "09_polish" / f"{bc}.fasta").write_text(f">{bc}\n{plasmids[bc]}\n")
        got = reads.get(bc, [])
        X.write_sample(sub / "14_heterogeneity", bc, got, unexplained=len(got),
                       informative=300, control=not plasmids[bc])
    (d / "barcodes" / "barcode06" / "16_second").mkdir()
    (d / "barcodes" / "barcode06" / "16_second" / "barcode06_2.fasta").write_text(
        f">barcode06_2\n{_edit(C, (5, 900))}\n")
    return d


@requires_mappy
class TestRunLevelThreads(unittest.TestCase):
    """The run pass maps on the run's cores once every barcode is done (1.3.4): its tables are
    the same bytes on any number of threads, whatever order the barcodes finished in."""

    def _tables(self, d: Path) -> dict[str, bytes]:
        return {name: (d / name).read_bytes()
                for name in (X.TABLE, X.SAME_TABLE, X.SECOND_TABLE) if (d / name).is_file()}

    def test_the_tables_are_the_same_on_any_number_of_threads_in_any_finishing_order(self):
        names = [f"barcode{i:02d}" for i in range(1, 9)]
        serial = _threaded_run(self, names)
        X.run(serial)
        want = self._tables(serial)
        self.assertEqual(sorted(want), sorted([X.TABLE, X.SAME_TABLE, X.SECOND_TABLE]))
        self.assertIn(b"barcode01\tbarcode02,barcode04\t34\t30\t", want[X.TABLE])   # a mix
        self.assertIn(b"barcode05\tbarcode01\t3\n", want[X.SAME_TABLE])
        self.assertIn(b"barcode06\tbarcode03\t2\n", want[X.SECOND_TABLE])
        rng = random.Random(53)
        for threads in (2, 3, 8, 32):
            order = names[:]
            rng.shuffle(order)
            d = _threaded_run(self, order)
            X.run(d, threads=threads)
            self.assertEqual(self._tables(d), want, (threads, order))

    def test_each_item_keeps_its_place(self):
        got = X._each(lambda x, buf: (x, buf is not None), list(range(50)), threads=7)
        self.assertEqual(got, [(i, True) for i in range(50)])
        self.assertEqual(X._each(lambda x, buf: x, [], threads=4), [])

    def test_the_command_line_gives_it_the_runs_cores(self):
        from unittest import mock
        from validation_engine import cli
        d = _cli_run(self)
        with mock.patch.object(cli.crosscheck_mod, "run", wraps=X.run) as run:
            cli._crosscheck(d, enabled=True, threads=12)
        run.assert_called_once_with(d, threads=12)


if __name__ == "__main__":
    unittest.main()

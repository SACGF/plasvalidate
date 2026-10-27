"""Unit tests for assembling a sample's second plasmid (1.2 #42, steps/second_plasmid.py).

What must hold: it is assembled only above the line QC calls a second plasmid at (over 10% of
the plasmid-length reads, from 25), from the reads the delivered sequence does not explain and
none that it does; the assembly runs as its own sample with the checks that could recurse off;
it is named against the run's delivered plasmids and the designs; and the sample's verdict does
not change, only its reason gains a clause.

Run:  python -m unittest tests.test_second_plasmid_assembly -v
"""

from __future__ import annotations

import gzip
import random
import unittest
from pathlib import Path
from unittest import mock

from validation_engine import crosscheck, qc
from validation_engine.config import PipelineConfig
from validation_engine.steps import second_plasmid as S

from tests._support import requires, temp_dir


def _rand(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _rotate(seq: str, k: int) -> str:
    return seq[k:] + seq[:k]


def _write_fastq(path: Path, reads: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt") as fh:
        for name, seq in reads:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def _names(path: Path) -> set[str]:
    with gzip.open(path, "rt") as fh:
        return {ln[1:].split()[0] for i, ln in enumerate(fh) if i % 4 == 0}


BACKBONE = _rand(3000, 1)
PLASMID_A = BACKBONE + _rand(1500, 2)        # the delivered plasmid
PLASMID_B = BACKBONE + _rand(1200, 3)        # same backbone, another insert


class TestNeeded(unittest.TestCase):
    def test_over_the_line_from_25_reads(self):
        self.assertTrue(S.needed(0.35, 400))
        self.assertTrue(S.needed(0.11, 230))          # 25 reads

    def test_not_at_or_under_the_line(self):
        self.assertFalse(S.needed(0.10, 1000))
        self.assertFalse(S.needed(0.085, 1000))       # barcode26's own second plasmid

    def test_not_from_too_few_reads(self):
        self.assertFalse(S.needed(0.5, 40))           # 20 reads
        self.assertFalse(S.needed(None, 500))
        self.assertFalse(S.needed(0.4, None))


@requires("mappy")
class TestCollectReads(unittest.TestCase):
    def test_keeps_the_other_plasmid_and_drops_the_delivered_one(self):
        tmp = temp_dir(self)
        reads = [(f"a{i}", _rotate(PLASMID_A, i * 97)) for i in range(40)]
        reads += [(f"b{i}", _rotate(PLASMID_B, i * 131)) for i in range(15)]
        reads += [(f"frag{i}", PLASMID_A[i * 100:i * 100 + 1500]) for i in range(10)]
        reads += [("short", PLASMID_B[:800])]          # under 1 kb: no use to an assembly
        src = tmp / "bc.fastq.gz"
        _write_fastq(src, reads)
        out = tmp / "out" / "bc_2.fastq.gz"
        n, bases, eco = S.collect_reads(PLASMID_A, src, out)
        self.assertEqual(_names(out), {f"b{i}" for i in range(15)})
        self.assertEqual((n, bases, eco), (15, 15 * len(PLASMID_B), 0))

    def test_capped_by_hash_order_not_file_order(self):
        tmp = temp_dir(self)
        reads = [(f"b{i}", _rotate(PLASMID_B, i * 131)) for i in range(30)]
        a, b = tmp / "a.fastq.gz", tmp / "b.fastq.gz"
        _write_fastq(a, reads)
        _write_fastq(b, reads[::-1])
        cap = 10 * len(PLASMID_B) / len(PLASMID_A)     # room for 10 reads
        S.collect_reads(PLASMID_A, a, tmp / "oa.fastq.gz", max_depth=cap)
        S.collect_reads(PLASMID_A, b, tmp / "ob.fastq.gz", max_depth=cap)
        self.assertEqual(len(_names(tmp / "oa.fastq.gz")), 10)
        self.assertEqual(_names(tmp / "oa.fastq.gz"), _names(tmp / "ob.fastq.gz"))


class TestRun(unittest.TestCase):
    def test_not_needed_writes_a_summary_and_assembles_nothing(self):
        tmp = temp_dir(self)
        with mock.patch.object(S, "collect_reads") as collect:
            res = S.run("bc", tmp / "bc.fasta", tmp / "bc.fastq.gz", tmp / "16", PipelineConfig(),
                        share=0.05, informative=500)
        collect.assert_not_called()
        self.assertEqual(res.status, "not_needed")
        row = S.read_summary(tmp / "16" / S.SUMMARY_FILENAME)["bc"]
        self.assertEqual(row["status"], "not_needed")

    def test_the_nested_run_has_the_recursing_checks_off(self):
        tmp = temp_dir(self)
        (tmp / "bc.fasta").write_text(">bc\n" + PLASMID_A + "\n")
        seen = {}

        def fake_collect(consensus, reads, out, **kw):
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_bytes(b"")
            return 20, 20 * len(PLASMID_B), 0

        def fake_run_barcode(name, raw, subtree, cfg, **kw):
            seen.update(name=name, cfg=cfg)
            (subtree / "09_polish").mkdir(parents=True)
            (subtree / "09_polish" / f"{name}.fasta").write_text(f">{name}\n{PLASMID_B}\n")
            from validation_engine.pipeline import BarcodeResult
            return BarcodeResult(name, subtree, produced=True, length=len(PLASMID_B),
                                 circular=True)

        refs = tmp / "refs.fasta"
        refs.write_text(f">pA\n{PLASMID_A}\n>pB\n{PLASMID_B}\n")
        with mock.patch.object(S, "collect_reads", fake_collect), \
                mock.patch("validation_engine.pipeline.run_barcode", fake_run_barcode), \
                mock.patch("validation_engine.qc.run", return_value=[]):
            res = S.run("bc", tmp / "bc.fasta", tmp / "bc.fastq.gz", tmp / "16",
                        PipelineConfig(), share=0.4, informative=300, references=refs)
        self.assertEqual(seen["name"], "bc_2")
        cfg = seen["cfg"]
        self.assertFalse(cfg.het_enabled or cfg.structural_enabled or cfg.second_plasmid)
        self.assertEqual((res.status, res.length, res.circular), ("assembled", len(PLASMID_B), True))
        self.assertTrue((tmp / "16" / "bc_2.fasta").is_file())
        if res.design:                                # mappy present: the designs are ranked
            self.assertEqual((res.design, res.design_differences), ("pB", 0))

    def test_a_failure_is_recorded_not_raised(self):
        tmp = temp_dir(self)
        (tmp / "bc.fasta").write_text(">bc\n" + PLASMID_A + "\n")
        with mock.patch.object(S, "collect_reads", side_effect=OSError("disk full")):
            res = S.run("bc", tmp / "bc.fasta", tmp / "bc.fastq.gz", tmp / "16",
                        PipelineConfig(), share=0.4, informative=300)
        self.assertEqual(res.status, "error")
        self.assertIn("disk full", res.error)


class TestOwnVerdict(unittest.TestCase):
    OFF = ("the mixed-clone and second-plasmid checks were switched off in this run's settings",
           "the structural-variant and read-based circularity checks were switched off in "
           "this run's settings")

    def test_the_checks_this_step_turns_off_are_not_findings(self):
        self.assertEqual(S._own_verdict("WARN", list(self.OFF)), ("PASS", ""))

    def test_a_real_finding_stays(self):
        hp = "homopolymer length uncertain at base 4,681"
        self.assertEqual(S._own_verdict("WARN", [hp, *self.OFF]), ("WARN", hp))
        self.assertEqual(S._own_verdict("FAIL", ["circular: no", *self.OFF]),
                         ("FAIL", "circular: no"))


class TestDescribe(unittest.TestCase):
    def test_assembled_and_matched(self):
        row = {"status": "assembled", "length": "4912", "design": "sample_24",
               "design_differences": "0"}
        self.assertEqual(
            S.describe(row, ("barcode24", 0)),
            "the reads this sequence leaves assemble into a 4,912 bp plasmid, barcode24's "
            "plasmid exactly; closest design sample_24, identical")

    def test_differences_and_alias(self):
        row = {"status": "assembled", "length": "5000", "design": "", "design_differences": ""}
        self.assertEqual(
            S.describe(row, ("barcode24", 3), {"barcode24": "pB-1"}),
            "the reads this sequence leaves assemble into a 5,000 bp plasmid, barcode24 (pB-1)'s "
            "plasmid with 3 bases different")

    def test_nothing_to_say(self):
        self.assertEqual(S.describe(None), "")
        self.assertEqual(S.describe({"status": "not_needed"}), "")
        self.assertEqual(S.describe({"status": "error"}), "")
        self.assertIn("did not assemble", S.describe({"status": "no_assembly"}))


@requires("mappy")
class TestRunLevelMatch(unittest.TestCase):
    def test_names_the_delivered_plasmid_with_its_differences(self):
        b2 = list(PLASMID_B)
        for i in (500, 2500):
            b2[i] = "A" if b2[i] != "A" else "C"
        samples = [crosscheck.Sample("bc17", PLASMID_A, []),
                   crosscheck.Sample("bc24", PLASMID_B, []),
                   crosscheck.Sample("bc30", _rand(4000, 9), [])]
        got = crosscheck.second_matches(samples, {"bc17": _rotate("".join(b2), 777)})
        self.assertEqual(got, {"bc17": ("bc24", 2)})

    def test_a_missing_base_is_counted_once(self):
        b2 = list(PLASMID_B)
        b2[2500] = "A" if b2[2500] != "A" else "C"
        del b2[3800]
        del b2[1000]
        samples = [crosscheck.Sample("bc17", PLASMID_A, []),
                   crosscheck.Sample("bc24", PLASMID_B, [])]
        got = crosscheck.second_matches(samples, {"bc17": _rotate("".join(b2), 1500)})
        self.assertEqual(got, {"bc17": ("bc24", 3)})

    def test_nothing_named_when_nothing_aligns_whole(self):
        samples = [crosscheck.Sample("bc17", PLASMID_A, []),
                   crosscheck.Sample("bc30", _rand(4000, 9), [])]
        self.assertEqual(crosscheck.second_matches(samples, {"bc17": PLASMID_B}), {})

    def test_table_round_trip(self):
        tmp = temp_dir(self)
        crosscheck.write_second_table(tmp / "t.tsv", {"bc17": ("bc24", 0)})
        self.assertEqual(crosscheck.read_second_table(tmp / "t.tsv"), {"bc17": ("bc24", 0)})


class TestVerdictUnchanged(unittest.TestCase):
    def _rec(self, **kw):
        return qc.QCRecord(barcode="bc17", assembled=True, length=4500, circular=True,
                           coverage=200,
                           second_species_share=0.33, reads_informative=460, **kw)

    def test_reason_gains_the_clause_and_the_verdict_stays(self):
        clause = "the reads this sequence leaves assemble into a 4,212 bp plasmid"
        plain = qc.evaluate(self._rec())
        named = qc.evaluate(self._rec(second_assembly=clause))
        self.assertEqual(plain.verdict, named.verdict)
        self.assertEqual(named.verdict, "FAIL")
        reason = next(r for r in named.reasons if r.startswith("not a single plasmid"))
        self.assertTrue(reason.endswith("; " + clause))
        self.assertNotIn(clause, "; ".join(plain.reasons))


if __name__ == "__main__":  # pragma: no cover
    unittest.main()

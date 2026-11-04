"""Line-ups across samples (validation_engine.lineup): families first, then abPOA, then only
where a member differs from the frame.

Run:  python -m unittest tests.test_lineup -v
"""

from __future__ import annotations

import random
import unittest

from tests._support import requires, temp_dir

from validation_engine.confirm import revcomp


def _rnd(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _sub(s: str, i: int) -> str:
    return s[:i] + ("G" if s[i] != "G" else "C") + s[i + 1:]


class TestEvents(unittest.TestCase):
    """The column walk, on hand-made gapped rows (no abPOA needed)."""

    def test_snp_deletion_insertion_and_left_shift(self):
        from validation_engine.lineup import events
        frame = "ACGTAAAAC-GTACG"
        rows = ["ACGTAAAAC-GTACG",            # as the frame
                "ACTTAAAAC-GTACG",            # base 3 G>T
                "ACGTAA-AC-GTACG",            # one A of the run gone: shifted to its first A
                "ACGTAAAACTGTACG"]            # T after base 9
        evs = events(rows, ["s1", "s2", "s3", "s4"], frame)
        got = [(e["kind"], e["pos"], e["frame"], [(a["alt"], a["carriers"]) for a in e["alts"]])
               for e in evs]
        self.assertEqual(got, [("SNP", 3, "G", [("T", ["s2"])]),
                               ("DEL", 5, "A", [("", ["s3"])]),
                               ("INS", 9, "", [("T", ["s4"])])])

    def test_adjacent_substitutions_by_the_same_samples_are_one_event(self):
        from validation_engine.lineup import describe, events
        frame = "ACGTACGTAC"
        rows = [frame, "ACCCACGTAC", "ACCCACGTAC", frame]
        evs = events(rows, ["a", "b", "c", "d"], frame)
        self.assertEqual(len(evs), 1)
        self.assertEqual(describe(evs[0], 4), "3 to 4 · GT in 2 of 4; CC in b and c")

    def test_two_bases_at_one_position(self):
        from validation_engine.lineup import describe, events
        frame = "ACGTACGTAC"
        rows = ["ACGTACGTAC", "ACCTACGTAC", "ACATACGTAC", "ACCTACGTAC", "ACGTACGTAC"]
        evs = events(rows, ["s1", "s2", "s3", "s4", "s5"], frame)
        self.assertEqual(describe(evs[0], 5), "3 · G in 2 of 5; C in s2 and s4; A in s3")

    def test_words_with_a_member_as_the_frame(self):
        from validation_engine.lineup import describe, events
        frame, row = "ACGTACGTAC", "ACGTAC---C"
        e = events([row], ["s2"], frame)[0]
        self.assertEqual(describe(e, 2, "s1"), "7 to 9 · 3 bases (GTA) missing in s2")
        e = events(["ACTTACGTAC"], ["s2"], frame)[0]
        self.assertEqual(describe(e, 2, "s1"), "3 · T in s2; G in s1")


@requires("mappy", "pyabpoa")
class TestLineUp(unittest.TestCase):
    def _members(self, seqs, verdicts=None):
        from validation_engine.lineup import Member
        return [Member(f"barcode{i:02d}", f"s{i}", s, (verdicts or {}).get(i, "PASS"))
                for i, s in enumerate(seqs, 1)]

    def test_injected_edits_come_back_as_the_events(self):
        from validation_engine.lineup import line_up_all
        base = _rnd(3000, 1)
        seqs = [base, _sub(base, 1000), base[:2000] + base[2003:], base[:2500] + "TCA" + base[2500:],
                base]
        res = line_up_all(self._members(seqs + [_rnd(3000, 2)]), circular=False)
        self.assertEqual(len(res["groups"]), 1)
        g = res["groups"][0]
        self.assertEqual(g["names"], ["s1", "s2", "s3", "s4", "s5"])
        self.assertIsNone(g["frame"])                     # 3 or more: the consensus
        kinds = [(e["kind"], e["carriers"]) for e in g["events"]]
        self.assertEqual(kinds, [("SNP", ["s2"]), ("DEL", ["s3"]), ("INS", ["s4"])])
        self.assertEqual(g["events"][0]["pos"], 1001)
        self.assertEqual(len({len(r) for r in g["rows"]} | {len(g["consensus"])}), 1)

    def test_two_members_the_better_verdict_is_the_frame(self):
        from validation_engine.lineup import line_up_all
        base = _rnd(2000, 3)
        res = line_up_all(self._members([_sub(base, 500), base], {1: "FAIL", 2: "PASS"}),
                          circular=False)
        g = res["groups"][0]
        self.assertEqual(g["frame"], "s2")
        self.assertEqual(g["events"][0]["carriers"], ["s1"])

    def test_unrelated_families_stay_apart(self):
        from validation_engine.lineup import families
        a, b = _rnd(2500, 4), _rnd(2500, 5)
        fams = families(self._members([a, b, _sub(a, 10), _sub(b, 20), _rnd(2500, 6)]),
                        circular=False)
        self.assertEqual([[m.name for m in f] for f in fams], [["s1", "s3"], ["s2", "s4"]])

    def test_more_than_two_percent_apart_is_not_a_family(self):
        from validation_engine.lineup import families
        a = _rnd(2000, 7)
        b = a
        for i in range(0, 2000, 40):                      # 50 changes: 2.5%
            b = _sub(b, i)
        self.assertEqual(families(self._members([a, b]), circular=False), [])

    def test_circular_members_are_rotated_and_turned_onto_the_seed(self):
        from validation_engine.lineup import line_up_all
        base = _rnd(4000, 8)
        other = _sub(base, 3000)
        seqs = [base, revcomp(other[1500:] + other[:1500]), base[700:] + base[:700]]
        g = line_up_all(self._members(seqs), circular=True)["groups"][0]
        self.assertEqual(g["left_out"], [])
        self.assertEqual([(e["kind"], e["pos"], e["carriers"]) for e in g["events"]],
                         [("SNP", 3001, ["s2"])])

    def test_deterministic_fasta(self):
        from validation_engine.lineup import fasta, line_up_all
        base = _rnd(1500, 9)
        ms = self._members([base, _sub(base, 100), _sub(base, 200)])
        a = fasta(line_up_all(ms, circular=False)["groups"][0])
        b = fasta(line_up_all(ms, circular=False)["groups"][0])
        self.assertEqual(a, b)
        self.assertEqual([x for x in a.splitlines() if x.startswith(">")],
                         [">s1", ">s2", ">s3", ">consensus"])

    def test_too_many_members(self):
        from validation_engine import lineup
        res = lineup.line_up_all(self._members(["ACGT"] * (lineup.MAX_MEMBERS + 1)),
                                 circular=False)
        self.assertTrue(res["too_many"])

    def test_run_folder_writes_the_fasta_and_table(self):
        from validation_engine import lineup
        out = temp_dir(self)
        F, R = "CAGGAAACAGCTATGAC", "TGTAAAACGACGGCCAGT"
        ins = F + _rnd(900, 10) + revcomp(R)
        (out / "12b_inserts").mkdir()
        rows = ["barcode\talias\tprimers\tstatus\tcandidate\tinsert_reference"]
        for i, s in enumerate([ins, _sub(ins, 300), ins], 1):
            (out / "12b_inserts" / f"barcode0{i}.insert.fasta").write_text(
                f">barcode0{i} primers=m13 1-{len(s)} strand=+ length={len(s)}\n{s}\n")
            rows.append(f"barcode0{i}\ts{i}\tm13\tfound\t1\t")
        (out / "12b_inserts" / "insert_summary.tsv").write_text("\n".join(rows) + "\n")
        written = lineup.run(out, inserts=True, plasmids=False)
        self.assertEqual([p.name for p in written], ["insert_m13_1.msa.fasta", "run_lineup.tsv"])
        table = (out / "run_lineup.tsv").read_text().splitlines()
        self.assertEqual(table[0].split("\t"), list(lineup.TABLE_COLUMNS))
        self.assertEqual(table[1].split("\t")[4:], ["301", ins[300], _sub(ins, 300)[300], "s2",
                                                     "3"])


if __name__ == "__main__":
    unittest.main()

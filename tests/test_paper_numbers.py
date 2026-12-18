"""The scripts behind the paper's benchmark numbers (scripts/benchmark/paper/).

paper_numbers.py works every number out from the runs' files and checks it against what the
documents quote; provenance.py hashes those files and checks them again later (#17). These
tests pin the arithmetic (sign test, P-value wording, timing files, the Autocycler replay),
the scoring of a small made-up run, and that verify catches a changed, missing or unlisted
file.

Run:  python -m unittest tests.test_paper_numbers -v
"""

from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import sys
import unittest
from pathlib import Path

from tests._support import requires_mappy, temp_dir

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "scripts" / "benchmark" / "paper"


def _load(name: str):
    if str(PAPER) not in sys.path:
        sys.path.insert(0, str(PAPER))
    spec = importlib.util.spec_from_file_location(name, PAPER / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


nm = _load("paper_numbers")
prov = _load("provenance")

DESIGN = ("ATGCGTACGTTAGCCGATCGATCGGCTAGCTAGGCTTACGATCGATGCATGCTAGCTAGCATCGATCGTAGCTAGCTGACTGAC"
          "GTCAGTCGATCGTAGCTAGCTAGCATCGACTGATCGATGCTAGCTAGCTGATCGTAGCTGATCGATCGATGCTAGCTAGCTAGC") * 6


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


class Arithmetic(unittest.TestCase):
    def test_sign_test(self):
        self.assertAlmostEqual(nm.sign_test(0, 10), 2 / 1024)          # 10 clones one way
        self.assertAlmostEqual(nm.sign_test(4, 20), 2 * 6196 / 2 ** 20)
        self.assertEqual(nm.sign_test(4, 8), 1.0)
        self.assertEqual(nm.sign_test(0, 0), 1.0)
        self.assertEqual(nm.sign_test(3, 10), nm.sign_test(7, 10))      # two-sided

    def test_p_values_as_the_paper_words_them(self):
        self.assertEqual(nm.fmt_p(nm.sign_test(0, 10)), "0.002")
        self.assertEqual(nm.fmt_p(nm.sign_test(4, 20)), "0.012")
        self.assertEqual(nm.fmt_p(1.0), "1")
        self.assertEqual(nm.fmt_p(2.65e-23), "2.65e-23")

    def test_formats(self):
        self.assertEqual(nm.pct(372, 376), "98.9%")
        self.assertEqual(nm.fmt_int(20049), "20,049")
        self.assertEqual(nm.fmt_range([31.5, 53.2, 40], unit="%"), "32–53%")
        self.assertEqual(nm.fmt_range([93.0, 93.2]), "93")
        self.assertEqual(nm.round_half_up(83.5), 84)
        self.assertEqual(nm.fmt_counter(["WARN", "PASS", "WARN", ""]), "PASS 1, WARN 2, none 1")

    def test_time_v(self):
        t = nm.parse_time_v("\tUser time (seconds): 327.15\n\tSystem time (seconds): 33.24\n"
                            "\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:01:59.59\n"
                            "\tMaximum resident set size (kbytes): 1336884\n")
        self.assertAlmostEqual(t["wall_s"], 3719.59)
        self.assertAlmostEqual(t["cpu_s"], 360.39)
        self.assertEqual(t["maxrss_kb"], 1336884)

    def test_trace_cpu(self):
        rows = [{"realtime": "1m 30s", "%cpu": "200.0%"}, {"realtime": "500ms", "%cpu": "100%"},
                {"realtime": "-", "%cpu": "-"}]
        self.assertAlmostEqual(nm.trace_cpu_s(rows), 180.5)

    def test_replay_is_xargs_order(self):
        self.assertEqual(nm.replay_wall([3, 1, 1, 1], 2), 3)
        self.assertEqual(nm.replay_wall([1, 1, 1, 3], 2), 4)
        self.assertEqual(nm.replay_wall([], 2), 0)

    def test_console_log(self):
        c = nm.parse_console(
            "[t] FBC24981/default done rc=0 in 353 s wall, 3678 s CPU\n"
            "[t] FBC24981/default SCORED -> PlasValidate CORRECT vs design: 93/96 | EPI2ME CORRECT vs design:"
            "       86/96\n[t] TOTAL default: PlasValidate 372/384, EPI2ME 345/384\n")
        self.assertEqual(c["flow_cells"]["FBC24981"], {"rc": 0, "wall_s": 353, "cpu_s": 3678, "pv": 93, "n": 96,
                                                        "epi": 86})
        self.assertEqual(c["total"], {"pv": 372, "n": 384, "epi": 345})

    def test_paired_counts_samples_and_clones(self):
        keys = [(fc, bc) for fc in ("A", "B") for bc in ("b1", "b2", "b3")]
        a = {k: True for k in keys}
        b = {k: k[1] != "b1" and k != ("A", "b2") for k in keys}
        r = nm.paired(a, b, keys)
        self.assertEqual((r["both"], r["a_only"], r["b_only"], r["neither"]), (3, 3, 0, 0))
        self.assertEqual((r["a_only_clones"], r["a_more"], r["b_more"]), (2, 2, 0))
        self.assertAlmostEqual(r["p"], 0.5)

    def test_holdout_half(self):
        self.assertEqual(sum(nm.holdout_half(f"barcode{i:02d}") for i in range(1, 97)), 51)

    def test_flag_groups(self):
        self.assertEqual(nm.classify_flag("not a single plasmid: about 51% ..."), "mixture or minority variant")
        self.assertEqual(nm.classify_flag("possible second version of the plasmid"), "mixture or minority variant")
        self.assertEqual(nm.classify_flag("homopolymer length uncertain at base 3,864"), "homopolymer length")
        self.assertEqual(nm.classify_flag("depth too low"), "other")

    def test_check_against_quotes(self):
        lines, ok, bad, absent = nm.check({"a": "372", "b": "5.6 h"},
                                          [{"id": "a", "expected": "372", "document": "d"},
                                           {"id": "b", "expected": "5.5 h", "document": "d", "note": "rounding"},
                                           {"id": "c", "expected": "292", "document": "d"}])
        self.assertEqual((ok, bad, absent), (1, 1, 1))
        self.assertTrue(lines[1].startswith("DIFFERS"))
        self.assertIn("rounding", lines[1])
        self.assertTrue(lines[2].startswith("NOT WORKED OUT"))

    def test_expected_file_reads(self):
        rows = nm.load_expected(PAPER / "expected.tsv")
        self.assertGreater(len(rows), 60)      # the manuscript's quotes (69 on 17 Dec 2026)
        for r in rows:
            self.assertTrue(r["id"] and r["expected"] and r["document"], r)

    def test_roots(self):
        self.assertEqual(nm.parse_roots(["ms=/x"]), {"ms": Path("/x")})
        with self.assertRaises(SystemExit):
            nm.parse_roots(["nope=/x"])
        with self.assertRaises(SystemExit):
            nm.parse_roots(["ms"])


class InputsRecord(unittest.TestCase):
    def test_files_read_are_recorded_by_root(self):
        d = temp_dir(self)
        write(d / "a" / "x.txt", "hello")
        write(d / "a" / "b" / "y.txt", "inner")
        inp = nm.Inputs({"outer": d / "a", "inner": d / "a" / "b"})
        inp.text(d / "a" / "x.txt")
        inp.text(d / "a" / "b" / "y.txt")
        self.assertEqual(inp.used, {("outer", "x.txt"), ("inner", "y.txt")})   # the longest root wins
        self.assertEqual(inp.seq(d / "missing.fasta"), "")


@requires_mappy
class ScoringARun(unittest.TestCase):
    """A made-up flow cell of three samples: the design rotated, the design's other strand, and
    one with a changed base. Barcode 02 is left out of the scored basis."""

    def setUp(self):
        self.d = temp_dir(self)
        data, run = self.d / "data", self.d / "ms"
        inputs = data / "analysis" / "inputs"
        write(inputs / "sample_sheet.csv", "alias,barcode,approx_size\n" + "".join(
            f"s{i},barcode0{i},{len(DESIGN)}\n" for i in (1, 2, 3)))
        for i in (1, 2, 3):
            write(inputs / "references" / "full_reference" / f"s{i}.full_reference.fasta", f">s{i}\n{DESIGN}\n")
        rd = run / "cold_r1" / "out_FC1_default"
        mutated = DESIGN[:100] + ("A" if DESIGN[100] != "A" else "C") + DESIGN[101:]
        seqs = {"barcode01": DESIGN[50:] + DESIGN[:50], "barcode02": revcomp(DESIGN), "barcode03": mutated}
        for bc, seq in seqs.items():
            write(rd / "10_reorient" / f"{bc}.fasta", f">{bc}\n{seq}\n")
        write(rd / "qc_summary.tsv", "barcode\tverdict\treasons\nbarcode01\tPASS\t\nbarcode02\tPASS\t\n"
                                     "barcode03\tWARN\thomopolymer length uncertain\n")
        self.ctx = nm.Ctx(nm.Inputs({"data": data, "ms": run}))

    def test_exact_rule_and_basis(self):
        run = self.ctx.pv_run("ms", "cold_r1", "test", fcs=("FC1",))
        self.assertEqual([run[("FC1", f"barcode0{i}")]["exact"] for i in (1, 2, 3)], [True, True, False])
        nm.add_accuracy(self.ctx, "t", run, "src", fcs=("FC1",))
        got = {n[0]: n[1] for n in self.ctx.numbers}
        self.assertEqual(got["t.exact"], "1")                  # barcode02 is outside the basis
        self.assertEqual(got["t.exact.pct"], "50.0%")
        self.assertIn(("ms", "cold_r1/out_FC1_default/10_reorient/barcode03.fasta"), self.ctx.inp.used)
        self.assertIn(("data", "analysis/inputs/sample_sheet.csv"), self.ctx.inp.used)
        self.assertEqual(len(self.ctx.samples), 3)


class Provenance(unittest.TestCase):
    def test_sha256(self):
        d = temp_dir(self)
        self.assertEqual(prov.sha256_file(write(d / "f", "abc")),
                         "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")

    def _manifest_rows(self, d: Path):
        write(d / "ms" / "a.fasta", ">a\nACGT\n")
        write(d / "ms" / "b.fasta", ">b\nACGG\n")
        rows = prov.hash_all([("output feeding a number", "ms", "a.fasta"),
                              ("output feeding a number", "ms", "b.fasta")], {"ms": d / "ms"}, 2)
        old = [dict(role=r[0], root=r[1], path=r[2], bytes=str(r[3]), sha256=r[4]) for r in rows]
        old.append(dict(role="output feeding a number", root="final2", path="c.fasta", bytes="1", sha256="x"))
        old.append(dict(role="reads", root="ms", path="r.fastq.gz", bytes="1", sha256="x"))
        old.append(dict(role="numbers.py result", root="tables", path="numbers.tsv", bytes="1", sha256="x"))
        return old

    def test_verify_finds_changed_missing_and_new_files(self):
        d = temp_dir(self)
        old = self._manifest_rows(d)
        roots = {"ms": d / "ms", "tables": d / "t"}
        checked, skipped = prov.to_check(old, roots, with_reads=False)
        self.assertEqual({e["path"] for e in checked}, {"a.fasta", "b.fasta"})
        self.assertEqual({e["path"] for e in skipped}, {"c.fasta", "r.fastq.gz", "numbers.tsv"})
        now = {(r[1], r[2]): r for r in prov.hash_all([(e["role"], e["root"], e["path"]) for e in checked],
                                                       roots, 2)}
        tally, problems = prov.compare(checked, now, {("ms", "a.fasta"), ("ms", "b.fasta")})
        self.assertEqual(tally, {"ok": 2, "changed": 0, "missing": 0})
        write(d / "ms" / "a.fasta", ">a\nACGA\n")                     # same size, other bases
        (d / "ms" / "b.fasta").unlink()
        present = [(e["role"], e["root"], e["path"]) for e in checked if (roots[e["root"]] / e["path"]).is_file()]
        now = {(r[1], r[2]): r for r in prov.hash_all(present, roots, 2)}
        tally, problems = prov.compare(checked, now, {("ms", "a.fasta"), ("ms", "z.fasta")})
        self.assertEqual(tally, {"ok": 0, "changed": 2, "missing": 1})
        self.assertEqual(sorted(p.split()[0] for p in problems), ["changed", "missing", "new"])

    def test_tables_checked_only_with_every_root(self):
        d = temp_dir(self)
        old = self._manifest_rows(d)
        roots = {"ms": d / "ms", "final2": d / "ms", "tables": d / "t"}
        checked, _ = prov.to_check(old, roots, with_reads=True)
        self.assertIn("numbers.tsv", {e["path"] for e in checked})
        self.assertIn("r.fastq.gz", {e["path"] for e in checked})

    def test_derived_parts_compared_over_the_roots_given(self):
        rec = {"ms/cold_r1": {"engine_commit": "e2b233d"}, "final2/hac": {"engine_commit": "995edd2"}}
        self.assertTrue(prov.same_for_roots(rec, {"ms/cold_r1": {"engine_commit": "e2b233d"}}, {"ms": 1}, "x"))
        self.assertFalse(prov.same_for_roots(rec, {"ms/cold_r1": {"engine_commit": "zzz"}}, {"ms": 1}, "x"))
        self.assertFalse(prov.same_for_roots({"a": 1}, {"a": 2}, {}, "dataset"))

    def test_dataset_identity_from_file_names_and_headers(self):
        data = temp_dir(self)
        run = "ce156b78d924b8568aa7640fdd6e276c55da8547"
        for model in ("sup", "hac"):
            f = data / "basecalls" / model / "FBC1" / "barcode01" / f"{run}_SQK-RBK114-96_barcode01.fastq.gz"
            f.parent.mkdir(parents=True)
            with gzip.open(f, "wt") as fh:
                fh.write(f"@r1\tst:Z:x\tRG:Z:{run}_dna_r10.4.1_e8.2_400bps_{model}@v5.0.0\tDS:Z:gpu\nACGT\n+\n!!!!\n")
        write(data / "analysis" / "inputs" / "sample_sheet.csv", "alias,barcode\ns1,barcode01\n")
        ident = prov.dataset_identity(data)
        fc = ident["flow_cells"]["FBC1"]
        self.assertEqual(fc["run_ids"], [run])
        self.assertEqual(fc["kit"], ["SQK-RBK114-96"])
        self.assertEqual(fc["basecalls"]["hac"]["basecaller_model"], "dna_r10.4.1_e8.2_400bps_hac@v5.0.0")
        self.assertEqual(ident["designs"], 1)
        self.assertEqual(len(prov.read_files(data)), 2)

    def test_manifest_round_trip_names_no_machine(self):
        d = temp_dir(self)
        rows = [("input", "data", "analysis/inputs/sample_sheet.csv", 10, "ab" * 32)]
        prov.write_manifest(d, rows, {"dataset": {}}, ["a note"])
        files = prov.load_files(d)
        self.assertEqual(files[0]["path"], "analysis/inputs/sample_sheet.csv")
        m = json.loads((d / "manifest.json").read_text())
        self.assertEqual(m["files"]["sha256"], prov.sha256_file(d / "files.tsv"))
        self.assertNotIn(str(Path.home()), (d / "manifest.json").read_text())

    def test_committed_manifest_is_consistent(self):
        m = json.loads((PAPER / "provenance" / "manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(m["files"]["sha256"], prov.sha256_file(PAPER / "provenance" / "files.tsv"))
        with open(PAPER / "provenance" / "files.tsv", newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(sum(r["role"] == "reads" for r in rows), 776)
        tables = {r["path"]: r["sha256"] for r in rows if r["root"] == "tables"}
        for name, sha in tables.items():            # the committed tables are the ones it hashed
            self.assertEqual(prov.sha256_file(PAPER / "tables" / name), sha, name)


if __name__ == "__main__":
    unittest.main()

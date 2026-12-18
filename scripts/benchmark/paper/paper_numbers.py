#!/usr/bin/env python
"""Work out the paper's benchmark numbers from the tools' own outputs.

The counts, sign tests, wall times and CPU-hours in the Results of the PlasValidate paper are
worked out here from the files the runs left behind (README.md lists the few that can't be):
each tool's final FASTA,
PlasValidate's qc_summary.tsv and run_crosscheck.tsv, the benchmark drivers' console and
queue logs, EPI2ME's Nextflow trace, /usr/bin/time -v reports and PlasCAT's summary.tsv.
Nothing is typed in by hand. Sequences are scored with the published rule
(validation_engine.benchmark.exact_match: the assembly is the design, circularly, on either
strand, base for base and at the same length), using the validation_engine in this checkout.

usage:
  python scripts/benchmark/paper/paper_numbers.py --data <plasmid_2025.04 root> --out <dir> \\
      --root ms=<dir> [--root final2=<dir>] [--root rel=<dir>] \\
      [--root epi2me_p12=<dir>] [--root elp_designs=<dir>] \\
      [--check scripts/benchmark/paper/expected.tsv]

Each root is one folder of runs (README.md in this folder says what goes in each). A section
whose root isn't given is skipped and says so. Writes to <dir>:

  numbers.tsv      one line per number: id, value as the paper words it, exact value, what
                   it is and which run it comes from
  per_sample.tsv   every scored sample: run, flow cell, barcode, length, exact, verdict
  inputs_used.tsv  every file read, as root and path within it (provenance.py hashes these)
  check.txt        with --check: each quoted number beside the worked-out one

Exits 1 when --check finds a number that differs from what a document quotes, 0 otherwise.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import heapq
import json
import re
import statistics
import sys
import time
from collections import Counter
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
if (REPO / "validation_engine" / "__init__.py").is_file():
    sys.path.insert(0, str(REPO))

FLOW_CELLS = ("FBC24981", "FBC27737", "FBC27807", "FBC27848")
EXCLUDED = frozenset({"barcode02", "barcode19"})   # read-supported sequence differs from the design
# The root names are those of the October 2026 benchmark, kept so that every number keeps its id. For
# the paper's numbers (PlasValidate 1.3.5, engine 7ef043b, 9 to 15 December 2026) each root holds the
# 1.3.5 round's runs in the same layout (README.md, "What it reads").
ROOTS = {
    "data": "Oxford Nanopore's plasmid_2025.04 dataset (reads, sample sheet, designs, EPI2ME's published outputs)",
    "ms": "the benchmark runs: PlasValidate's three timed sup runs from an empty annotation cache, the EPI2ME "
          "reruns, Autocycler, the PlasCAT pipeline, and the driver's logs",
    "final2": "PlasValidate's other runs: sup x3, hac, sizes given, low depth, p12",
    "rel": "Flye as the first assembler, and its reads-only pair",
    "epi2me_p12": "EPI2ME's run on the ELP plasmid p12 (out/, done_first_run.txt, done.txt)",
    "elp_designs": "the ELP designs (p12.fasta)",
}
# Where each run sits within its root: the folder names the benchmark drivers give them.
COLD_RUNS = ("cold_r1", "cold_r2", "cold_r3")                    # ms, PlasValidate 1.0.2, timed
MS79_CONSOLE = {                                                   # ms, 79cec33, outputs not kept
    "sup_default_r1": "sup", "sup_default_r2": "sup", "sup_default_r3": "sup", "sup_default_r4": "sup",
    "sup_sizes": "sup", "sup_flye_first": "sup", "hac_default": "hac",
    "tier_x100": "sup", "tier_x50": "sup", "tier_x30": "sup",
}
FINAL2_SUP = ("sup_r1", "sup_r2", "sup_r3")
FINAL2_TIERS = (("tier_x100", "100x"), ("tier_x50", "50x"), ("tier_x30", "30x"))


# --------------------------------------------------------------------------------------- #
# Small pure helpers (unit-tested)                                                         #
# --------------------------------------------------------------------------------------- #
def sign_test(k: int, n: int) -> float:
    """Two-sided exact binomial (sign) test: k of n discordant units went one way, p = 1/2."""
    if n == 0:
        return 1.0
    lo = min(k, n - k)
    return min(1.0, 2 * sum(comb(n, i) for i in range(lo + 1)) / 2 ** n)


def fmt_p(p: float) -> str:
    """A P value as the paper gives it: three decimals ("0.002", "0.012", "1"), or three
    significant figures below 0.001 ("2.65e-23")."""
    if p < 0.001:
        return f"{p:.3g}"
    s = f"{p:.3f}".rstrip("0").rstrip(".")
    return s or "0"


def fmt_int(n: float) -> str:
    return f"{round(n):,}"


def pct(k: int, n: int, digits: int = 1) -> str:
    return f"{100 * k / n:.{digits}f}%" if n else "NA"


def fmt_range(values, digits: int = 0, unit: str = "") -> str:
    lo, hi = min(values), max(values)
    a, b = f"{lo:.{digits}f}", f"{hi:.{digits}f}"
    return f"{a}{unit}" if a == b else f"{a}–{b}{unit}"


def round_half_up(x: float) -> int:
    return int(x + 0.5) if x >= 0 else -int(-x + 0.5)


def parse_time_v(text: str) -> dict:
    """/usr/bin/time -v output: wall seconds, CPU seconds (user + system), max RSS (kB)."""
    out = {}
    m = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d.:]+)", text)
    if m:
        parts = [float(x) for x in m.group(1).split(":")]
        out["wall_s"] = sum(p * 60 ** i for i, p in enumerate(reversed(parts)))
    u = re.search(r"User time \(seconds\): ([\d.]+)", text)
    s = re.search(r"System time \(seconds\): ([\d.]+)", text)
    if u and s:
        out["cpu_s"] = float(u.group(1)) + float(s.group(1))
    r = re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)
    if r:
        out["maxrss_kb"] = int(r.group(1))
    return out


def trace_cpu_s(rows) -> float:
    """CPU seconds from a Nextflow trace: the sum over tasks of real time x %CPU."""
    unit = {"ms": 0.001, "s": 1, "m": 60, "h": 3600, "d": 86400}
    tot = 0.0
    for row in rows:
        try:
            secs = sum(float(n) * unit[u] for n, u in re.findall(r"([\d.]+)\s*(ms|s|m|h|d)", row["realtime"]))
            tot += secs * float(row["%cpu"].strip().rstrip("%")) / 100
        except (ValueError, KeyError, AttributeError):
            continue
    return tot


def replay_wall(durations, slots: int) -> float:
    """Wall time of running jobs in this order on *slots* workers, each taking the next job
    when it frees up (what ``xargs -P slots`` does)."""
    free = [0.0] * slots
    heapq.heapify(free)
    for d in durations:
        heapq.heappush(free, heapq.heappop(free) + d)
    return max(free) if durations else 0.0


CONSOLE_DONE = re.compile(r"(FBC\d+)/\w+ done rc=(\d+) in (\d+) s wall, (\d+) s CPU")
CONSOLE_SCORED = re.compile(r"(FBC\d+)/\w+ SCORED -> PlasValidate CORRECT vs design: (\d+)/(\d+) \| "
                            r"EPI2ME CORRECT vs design:\s+(\d+)/(\d+)")
CONSOLE_TOTAL = re.compile(r"TOTAL \w+: PlasValidate (\d+)/(\d+), EPI2ME (\d+)/(\d+)")


def parse_console(text: str) -> dict:
    """A run_benchmark.py console log: per flow cell wall, CPU and scores, and the total."""
    fcs: dict[str, dict] = {}
    for fc, rc, wall, cpu in CONSOLE_DONE.findall(text):
        fcs.setdefault(fc, {}).update(rc=int(rc), wall_s=int(wall), cpu_s=int(cpu))
    for fc, pv, n, epi, n2 in CONSOLE_SCORED.findall(text):
        fcs.setdefault(fc, {}).update(pv=int(pv), n=int(n), epi=int(epi))
    tot = CONSOLE_TOTAL.findall(text)
    total = None
    if tot:
        pv, n, epi, _ = (int(x) for x in tot[-1])
        total = {"pv": pv, "n": n, "epi": epi}
    return {"flow_cells": fcs, "total": total}


def paired(a: dict, b: dict, keys) -> dict:
    """Two tools' exact calls on the same samples: per sample (both, a only, b only, neither)
    and per clone (a barcode over its flow cells), with the sign test on the clones whose
    counts differ."""
    keys = list(keys)
    both = sum(a[k] and b[k] for k in keys)
    a_only = [k for k in keys if a[k] and not b[k]]
    b_only = [k for k in keys if b[k] and not a[k]]
    neither = sum(not a[k] and not b[k] for k in keys)
    clones: dict[str, list[int]] = {}
    for fc, bc in keys:
        c = clones.setdefault(bc, [0, 0])
        c[0] += bool(a[(fc, bc)])
        c[1] += bool(b[(fc, bc)])
    a_more = sum(x > y for x, y in clones.values())
    b_more = sum(y > x for x, y in clones.values())
    return {"both": both, "a_only": len(a_only), "b_only": len(b_only), "neither": neither,
            "a_only_clones": len({bc for _, bc in a_only}), "b_only_clones": len({bc for _, bc in b_only}),
            "clones": len(clones), "a_more": a_more, "b_more": b_more,
            "p": sign_test(b_more, a_more + b_more)}


def holdout_half(barcode: str) -> bool:
    """The internal hold-out: designs held out from choosing the hac polishing rule."""
    return int(hashlib.md5(barcode.encode()).hexdigest(), 16) % 2 == 1


def seq_digest(seq: str) -> str:
    return hashlib.sha256(seq.upper().encode()).hexdigest()


def per_fc(counts: dict, fcs=FLOW_CELLS) -> str:
    return "/".join(str(counts[fc]) for fc in fcs)


# --------------------------------------------------------------------------------------- #
# Reading the runs                                                                         #
# --------------------------------------------------------------------------------------- #
class Inputs:
    """The named roots, and a record of every file read under them."""

    def __init__(self, roots: dict[str, Path]):
        self.roots = {k: Path(v).absolute() for k, v in roots.items()}
        self.used: set[tuple[str, str]] = set()

    def has(self, *names: str) -> bool:
        return all(n in self.roots for n in names)

    def path(self, root: str, *parts: str) -> Path:
        return self.roots[root].joinpath(*parts)

    def note(self, p: Path) -> None:
        p = Path(p).absolute()
        for name, r in sorted(self.roots.items(), key=lambda kv: -len(str(kv[1]))):
            try:
                rel = p.relative_to(r)
            except ValueError:
                continue
            self.used.add((name, rel.as_posix()))
            return

    def text(self, p: Path) -> str:
        self.note(p)
        return Path(p).read_text(encoding="utf-8", errors="replace")

    def rows(self, p: Path, delimiter: str = "\t", quoting=csv.QUOTE_MINIMAL) -> list[dict]:
        self.note(p)
        with open(p, newline="", encoding="utf-8") as fh:
            return list(csv.DictReader(fh, delimiter=delimiter, quoting=quoting))

    def seq(self, p: Path | None) -> str:
        from validation_engine.benchmark import _longest_seq
        if p is None or not Path(p).is_file():
            return ""
        self.note(p)
        if Path(p).stat().st_size == 0:
            return ""
        return _longest_seq(Path(p)) or ""


class Scorer:
    """The designs, and the exact-match rule, remembered per (sequence, design)."""

    def __init__(self, inp: Inputs):
        from validation_engine import benchmark as B
        self.B = B
        self.inp = inp
        inputs = inp.path("data", "analysis", "inputs")
        sheet = inputs / "sample_sheet.csv"
        inp.note(sheet)
        self.sheet = B.load_sample_sheet(sheet)                  # (barcode, alias, size)
        self.alias = {bc: alias for bc, alias, _ in self.sheet}
        self.refs = inputs / "references" / "full_reference"
        self._design: dict[str, str] = {}
        self._memo: dict[tuple[str, str], bool] = {}

    @property
    def barcodes(self) -> list[str]:
        return [bc for bc, _, _ in self.sheet]

    def design(self, barcode: str) -> str:
        if barcode not in self._design:
            self._design[barcode] = self.inp.seq(self.refs / f"{self.alias[barcode]}.full_reference.fasta")
        return self._design[barcode]

    def exact(self, seq: str, barcode: str) -> bool:
        if not seq:
            return False
        key = (seq_digest(seq), barcode)
        if key not in self._memo:
            self._memo[key] = bool(self.B.exact_match(seq, self.design(barcode)))
        return self._memo[key]


class Sample(dict):
    """One scored sample: seq, length, exact, verdict, reasons and the QC row."""


class Ctx:
    def __init__(self, inp: Inputs):
        self.inp = inp
        self.sc = Scorer(inp)
        self.numbers: list[tuple[str, str, str, str, str]] = []
        self.samples: list[tuple] = []
        self.notes: list[str] = []
        self.cache: dict = {}

    def add(self, nid: str, value, what: str, source: str, raw=None) -> None:
        self.numbers.append((nid, str(value), "" if raw is None else str(raw), what, source))

    def keys(self, fcs=FLOW_CELLS, basis: bool = True) -> list[tuple[str, str]]:
        return [(fc, bc) for fc in fcs for bc in self.sc.barcodes if not (basis and bc in EXCLUDED)]

    # ---- one run of each tool, scored ---- #
    def pv_run(self, root: str, run: str, label: str, fcs=FLOW_CELLS) -> dict:
        key = ("pv", root, run)
        if key in self.cache:
            return self.cache[key]
        B, out = self.sc.B, {}
        for fc in fcs:
            rd = self.inp.path(root, run, f"out_{fc}_default")
            qc = {}
            q = rd / "qc_summary.tsv"
            if q.is_file():
                qc = {r["barcode"]: r for r in self.inp.rows(q, quoting=csv.QUOTE_NONE)}
            for bc in self.sc.barcodes:
                f = B._find_our_final(rd, bc)
                seq = self.inp.seq(f) if f is not None and f.exists() else ""
                out[(fc, bc)] = self._sample(label, fc, bc, seq, qc.get(bc, {}))
        self.cache[key] = out
        return out

    def epi_run(self, label: str, dirs: dict) -> dict:
        B, out = self.sc.B, {}
        for fc, d in dirs.items():
            for bc in self.sc.barcodes:
                f = B._find_epi_final(d, self.sc.alias[bc])
                out[(fc, bc)] = self._sample(label, fc, bc, self.inp.seq(f), {})
        return out

    def _sample(self, label, fc, bc, seq, qc) -> Sample:
        s = Sample(seq=seq, length=len(seq), exact=self.sc.exact(seq, bc),
                   verdict=qc.get("verdict", ""), reasons=qc.get("reasons", ""), qc=qc)
        self.samples.append((label, fc, bc, "no" if bc in EXCLUDED else "yes", s["length"],
                             seq_digest(seq)[:16] if seq else "", "yes" if s["exact"] else "no", s["verdict"]))
        return s


def exact_map(run: dict) -> dict:
    return {k: v["exact"] for k, v in run.items()}


def count(run: dict, keys) -> int:
    return sum(run[k]["exact"] for k in keys)


def count_per_fc(run: dict, keys) -> dict:
    c = Counter(fc for fc, bc in keys if run[(fc, bc)]["exact"])
    return {fc: c.get(fc, 0) for fc in {fc for fc, _ in keys}}


# --------------------------------------------------------------------------------------- #
# Sections                                                                                 #
# --------------------------------------------------------------------------------------- #
def add_accuracy(ctx: Ctx, prefix: str, run: dict, src: str, fcs=FLOW_CELLS) -> None:
    keys = ctx.keys(fcs)
    n = count(run, keys)
    ctx.add(f"{prefix}.exact", n, f"exact matches to the design, {len(keys)} scored samples", src)
    ctx.add(f"{prefix}.exact.pct", pct(n, len(keys)), "as a share of the scored samples", src)
    allk = ctx.keys(fcs, basis=False)
    # the paper's basis from 16 Dec 2026: every sample counts, barcodes 02 and 19 as non-matches
    ctx.add(f"{prefix}.exact.pct_all", pct(count(run, allk), len(allk)),
            f"as a share of all {len(allk)} samples, barcodes 02 and 19 counted as non-matches", src)
    ctx.add(f"{prefix}.exact.per_fc", per_fc(count_per_fc(run, keys), fcs),
            f"exact per flow cell ({'/'.join(fcs)}), {len(keys) // len(fcs)} scored each", src)


def add_paired(ctx: Ctx, prefix: str, a: dict, b: dict, src: str, fcs=FLOW_CELLS) -> dict:
    keys = ctx.keys(fcs)
    r = paired(exact_map(a), exact_map(b), keys)
    ctx.add(f"{prefix}.both", r["both"], "samples both match", src)
    ctx.add(f"{prefix}.a_only", r["a_only"], "samples only the first matches", src)
    ctx.add(f"{prefix}.b_only", r["b_only"], "samples only the second matches", src)
    ctx.add(f"{prefix}.neither", r["neither"], "scored samples neither matches", src)
    r384 = paired(exact_map(a), exact_map(b), ctx.keys(fcs, basis=False))
    ctx.add(f"{prefix}.neither.all", r384["neither"], "samples neither matches, barcodes 02 and 19 included", src)
    ctx.add(f"{prefix}.a_only.clones", r["a_only_clones"], "clones among the first's extra matches", src)
    ctx.add(f"{prefix}.clones_a_better", r["a_more"], f"clones (of {r['clones']}) the first matches on more flow cells", src)
    ctx.add(f"{prefix}.clones_b_better", r["b_more"], "clones the second matches on more flow cells", src)
    ctx.add(f"{prefix}.sign_p", fmt_p(r["p"]), "two-sided sign test over those clones", src, raw=r["p"])
    return r


def sec_sup_pv(ctx: Ctx) -> None:
    """PlasValidate 1.0.2 on sup, three cold-cache timed runs (ms/cold_r1..3)."""
    runs = [ctx.pv_run("ms", r, f"ms/{r}") for r in COLD_RUNS]
    src = "ms/cold_r1"
    add_accuracy(ctx, "sup.pv", runs[0], src)
    all_keys = ctx.keys(basis=False)
    ctx.add("sup.pv.exact.all384", f"{count(runs[0], all_keys)}/{len(all_keys)}", "exact over all 384 samples", src)
    for i, r in enumerate(runs[1:], 2):
        ctx.add(f"sup.pv.exact.cold_r{i}", count(r, ctx.keys()), "exact, 376 scored", f"ms/cold_r{i}")
    miss = [k for k in ctx.keys() if not runs[0][k]["exact"]]
    ctx.add("sup.pv.misses", f"{', '.join(sorted({bc for _, bc in miss}))} ({len(miss)} samples)",
            "the scored samples PlasValidate did not match", src)
    miss_all = [k for k in all_keys if not runs[0][k]["exact"]]
    ctx.add("sup.pv.misses.all384", f"{', '.join(sorted({bc for _, bc in miss_all}))} ({len(miss_all)} samples)",
            "all the samples PlasValidate did not match, barcodes 02 and 19 included", src)
    ctx.add("sup.pv.misses.verdicts", fmt_counter(runs[0][k]["verdict"] for k in miss), "their verdicts", src)
    same = sum(len({r[k]["seq"] for r in runs}) == 1 and bool(runs[0][k]["seq"]) for k in all_keys)
    ctx.add("det.sup.cold_runs_identical", f"{same}/{len(all_keys)}",
            "samples with byte-identical delivered sequences in all three timed runs", "ms/cold_r1..r3")
    ctx.add("det.sup.across_fc.ms", across_fc(ctx, runs[0]),
            "designs whose delivered sequence is byte-identical on all four flow cells", src)
    add_qc(ctx, "qc.sup.ms", runs[0], src)
    add_mixtures(ctx, "mix.ms", "ms", "cold_r1", runs[0])


def fmt_counter(items) -> str:
    c = Counter(i or "none" for i in items)
    return ", ".join(f"{k} {c[k]}" for k in sorted(c)) or "none"


def across_fc(ctx: Ctx, run: dict) -> str:
    bcs = ctx.sc.barcodes
    same = sum(len({run[(fc, bc)]["seq"].upper() for fc in FLOW_CELLS}) == 1 and bool(run[(FLOW_CELLS[0], bc)]["seq"])
               for bc in bcs)
    return f"{same}/{len(bcs)}"


def classify_flag(reasons: str) -> str:
    """Why a flagged sample was flagged, in the paper's two groups."""
    r = reasons.lower()
    if "not a single plasmid" in r or "second version" in r or "mixed clone" in r or "minority" in r:
        return "mixture or minority variant"
    if "homopolymer" in r:
        return "homopolymer length"
    return "other"


def add_qc(ctx: Ctx, prefix: str, run: dict, src: str) -> None:
    """Table 2: design agreement against verdict; and why exact samples were flagged."""
    keys = ctx.keys()
    ex = [k for k in keys if run[k]["exact"]]
    df = [k for k in keys if not run[k]["exact"]]
    v = lambda ks: Counter(run[k]["verdict"] for k in ks)          # noqa: E731
    e, d = v(ex), v(df)
    ctx.add(f"{prefix}.exact.pass_warn_fail", f"{e['PASS']}/{e['WARN']}/{e['FAIL']}",
            "Table 2: exact samples by verdict (PASS/WARN/FAIL)", src)
    ctx.add(f"{prefix}.differs.pass_warn_fail", f"{d['PASS']}/{d['WARN']}/{d['FAIL']}",
            "Table 2: differing samples by verdict (PASS/WARN/FAIL)", src)
    flagged = [k for k in ex if run[k]["verdict"] in ("WARN", "FAIL")]
    ctx.add(f"{prefix}.exact.flagged", f"{len(flagged)} of {len(ex)} ({pct(len(flagged), len(ex), 0)})",
            "exact samples with a WARN or FAIL", src)
    why = Counter(classify_flag(run[k]["reasons"]) for k in flagged)
    ctx.add(f"{prefix}.exact.flagged.why", f"{why['mixture or minority variant']} mixture or minority variant, "
            f"{why['homopolymer length']} homopolymer length, {why['other']} other", "why", src)
    mix_bcs = sorted({k[1] for k in flagged if classify_flag(run[k]["reasons"]).startswith("mixture")})
    ctx.add(f"{prefix}.exact.flagged.mixture_barcodes", ", ".join(mix_bcs) or "none",
            "barcodes flagged for a mixture or minority variant", src)
    ctx.add(f"{prefix}.differs.pass", sum(run[k]["verdict"] == "PASS" for k in df),
            "differing samples that received a PASS", src)
    # the same split over every sample (Supplementary Table S8 from 16 Dec 2026): barcodes 02 and 19
    # are among the differing, and the reads back their delivered sequence
    da = Counter(run[k]["verdict"] for k in ctx.keys(basis=False) if not run[k]["exact"])
    ctx.add(f"{prefix}.differs_all.pass_warn_fail", f"{da['PASS']}/{da['WARN']}/{da['FAIL']}",
            "differing samples by verdict (PASS/WARN/FAIL) over all 384, barcodes 02 and 19 included", src)


def _pcts(pattern: str, text: str) -> list[float]:
    return [float(x) for x in re.findall(pattern, text)]


def add_mixtures(ctx: Ctx, prefix: str, root: str, run_name: str, run: dict) -> None:
    """The mixtures and read make-up the Results describe (barcodes 11, 17, 30, 51, 68, 69)."""
    src = f"{root}/{run_name}"
    second, cross = [], {}
    for fc in FLOW_CELLS:
        for bc in ("barcode11", "barcode17"):
            second += _pcts(r"about (\d+)% of the plasmid-length reads come from a different molecule",
                            run[(fc, bc)]["reasons"])
        cc = ctx.inp.path(root, run_name, f"out_{fc}_default", "run_crosscheck.tsv")
        for r in ctx.inp.rows(cc):
            if r["level"] == "mix":
                cross.setdefault(f"{r['barcode']}>{r['source']}", []).append(100 * float(r["share"]))
    ctx.add(f"{prefix}.second_plasmid.share", fmt_range(second, unit="%"),
            "barcodes 11 and 17: plasmid-length reads from a second molecule, on the four flow cells", src)
    ctx.add(f"{prefix}.second_plasmid.verdicts",
            fmt_counter(run[(fc, bc)]["verdict"] for fc in FLOW_CELLS for bc in ("barcode11", "barcode17")),
            "their verdicts", src)
    for pair in ("barcode17>barcode24", "barcode11>barcode21", "barcode11>barcode09"):
        ctx.add(f"{prefix}.crosscheck.{pair.replace('>', '_')}", fmt_range(cross.get(pair, [float("nan")]), unit="%"),
                f"run cross-check: share of {pair.split('>')[0]}'s plasmid-length reads matching "
                f"{pair.split('>')[1]}", src)
    minority = []
    for fc in FLOW_CELLS:
        for bc in ("barcode30", "barcode69"):
            minority += _pcts(r"missing in (\d+)% of reads", run[(fc, bc)]["reasons"])
    ctx.add(f"{prefix}.minority_deletion.share", fmt_range(minority, unit="%"),
            "barcodes 30 and 69: reads carrying the minority deletion", src)
    ctx.add(f"{prefix}.minority_deletion.verdicts",
            fmt_counter(run[(fc, bc)]["verdict"] for fc in FLOW_CELLS for bc in ("barcode30", "barcode69")),
            "their verdicts", src)
    for bc in ("barcode51", "barcode68"):
        ctx.add(f"{prefix}.{bc}.verdicts", fmt_counter(run[(fc, bc)]["verdict"] for fc in FLOW_CELLS),
                f"{bc}'s verdict on the four flow cells", src)
    allk = ctx.keys(basis=False)
    poor = [100 * float(run[k]["qc"]["non_plasmid_reads"]) for k in allk if run[k]["qc"].get("non_plasmid_reads")]
    ecoli = [100 * float(run[k]["qc"]["ecoli_reads"]) for k in allk if run[k]["qc"].get("ecoli_reads")]
    ctx.add(f"{prefix}.poorly_aligned", f"{statistics.median(poor):.0f}% ({fmt_range(poor, unit='%')})",
            f"median (range) share of the reads checked aligning poorly to the plasmid, {len(poor)} samples", src)
    ctx.add(f"{prefix}.ecoli", f"{statistics.median(ecoli):.1f}% ({fmt_range(ecoli, unit='%')})",
            f"median (range) share of the reads checked that are E. coli, {len(ecoli)} samples", src)


def sec_sup_epi2me(ctx: Ctx) -> None:
    """EPI2ME on sup: the rerun in the published configuration, the default Flye rerun and
    Oxford Nanopore's published outputs, each against PlasValidate (ms/cold_r1)."""
    pv = ctx.pv_run("ms", "cold_r1", "ms/cold_r1")
    rerun = ctx.epi_run("ms/epi2me/published", {fc: ctx.inp.path("ms", "epi2me", "published", fc, "out")
                                                for fc in FLOW_CELLS})
    add_accuracy(ctx, "sup.epi2me_rerun", rerun, "ms/epi2me/published")
    add_paired(ctx, "sup.pv_vs_epi2me_rerun", pv, rerun, "ms/cold_r1 against ms/epi2me/published")
    ctx.cache["epi2me_rerun"] = rerun
    pub = ctx.epi_run("data/sup", {fc: ctx.inp.path("data", "analysis", "outputs", "outputs", "sup", fc)
                                   for fc in FLOW_CELLS})
    add_accuracy(ctx, "sup.epi2me_published", pub, "data/analysis/outputs/outputs/sup")
    add_paired(ctx, "sup.pv_vs_epi2me_published", pv, pub, "ms/cold_r1 against the published outputs")
    flye_fcs = tuple(fc for fc in FLOW_CELLS if ctx.inp.path("ms", "epi2me", "default_flye", fc, "out").is_dir())
    flye = ctx.epi_run("ms/epi2me/default_flye", {fc: ctx.inp.path("ms", "epi2me", "default_flye", fc, "out")
                                                  for fc in flye_fcs})
    add_accuracy(ctx, "sup.epi2me_flye", flye, f"ms/epi2me/default_flye ({len(flye_fcs)} flow cells kept)", flye_fcs)
    add_paired(ctx, "sup.pv_vs_epi2me_flye", pv, flye, "ms/cold_r1 against ms/epi2me/default_flye", flye_fcs)
    missing = [fc for fc in FLOW_CELLS if fc not in flye_fcs]
    if missing:
        ctx.notes.append(f"EPI2ME default Flye: no outputs for {', '.join(missing)}, so its four-flow-cell "
                         "total cannot be worked out from the files")


def sec_sup_others(ctx: Ctx) -> None:
    """Autocycler 0.6.3 and the PlasCAT pipeline (Unicycler 0.4.8 and 0.5.1) on sup."""
    pv = ctx.pv_run("ms", "cold_r1", "ms/cold_r1")
    ac = {}
    for fc in FLOW_CELLS:
        for bc in ctx.sc.barcodes:
            seq = ctx.inp.seq(ctx.inp.path("ms", "autocycler", fc, bc, "consensus_assembly.fasta"))
            ac[(fc, bc)] = ctx._sample("ms/autocycler", fc, bc, seq, {})
    add_accuracy(ctx, "sup.autocycler", ac, "ms/autocycler")
    add_paired(ctx, "sup.pv_vs_autocycler", pv, ac, "ms/cold_r1 against ms/autocycler")
    if "epi2me_rerun" in ctx.cache:
        add_paired(ctx, "sup.autocycler_vs_epi2me_rerun", ac, ctx.cache["epi2me_rerun"],
                   "ms/autocycler against ms/epi2me/published")
    for tag, folder in (("plascat048", "plascat"), ("plascat051", "plascat_u051")):
        pc = {}
        for fc in FLOW_CELLS:
            summ = {r["barcode"]: r for r in ctx.inp.rows(ctx.inp.path("ms", folder, "sup", fc, "summary.tsv"))}
            for bc in ctx.sc.barcodes:
                seq = ctx.inp.seq(ctx.inp.path("ms", folder, "sup", fc, bc, "asm", "final_assembly.fasta"))
                s = ctx._sample(f"ms/{folder}", fc, bc, seq, {})
                # PlasCAT's rule also needs Unicycler to call the contig circular
                s["exact"] = s["exact"] and summ.get(bc, {}).get("longest_circular") == "yes"
                pc[(fc, bc)] = s
        add_accuracy(ctx, f"sup.{tag}", pc, f"ms/{folder}/sup")
        add_paired(ctx, f"sup.pv_vs_{tag}", pv, pc, f"ms/cold_r1 against ms/{folder}/sup")


def sec_ms79_consoles(ctx: Ctx) -> None:
    """The 79cec33 runs of 26 Sep (outputs not kept): their totals, as the driver logged them."""
    for run, model in MS79_CONSOLE.items():
        p = ctx.inp.path("ms", f"{run}.console.log")
        if not p.is_file():
            continue
        c = parse_console(ctx.inp.text(p))
        if c["total"]:
            t = c["total"]
            ctx.add(f"ms79.{run}.pv", f"{t['pv']}/{t['n']}", f"PlasValidate exact, {model}, all samples, as logged",
                    f"ms/{run}.console.log")
            ctx.add(f"ms79.{run}.epi2me_published", f"{t['epi']}/{t['n']}",
                    "EPI2ME's published outputs exact, as logged", f"ms/{run}.console.log")
    q = ctx.inp.path("ms", "queue.log")
    walls = dict(re.findall(r"(sup_default_r\d) done rc=0 WALL=(\d+)s", ctx.inp.text(q)))
    timed = [int(walls[r]) for r in ("sup_default_r2", "sup_default_r3", "sup_default_r4") if r in walls]
    if timed:
        ctx.add("ms79.sup_default.walls", " / ".join(fmt_int(w) for w in timed),
                "PlasValidate 79cec33 timed runs r2, r3, r4 (s)", "ms/queue.log")
        ctx.add("ms79.sup_default.wall_mean", f"{statistics.mean(timed) / 60:.1f} min", "their mean", "ms/queue.log")


def sec_speed(ctx: Ctx) -> None:
    """Wall time and CPU-hours of every tool on the 384 sup samples, 12 CPU threads each."""
    # PlasValidate 1.0.2, three cold-cache runs: the driver's wall (queue log) and per flow cell
    q14 = ctx.inp.text(ctx.inp.path("ms", "queue_14oct.log"))
    walls = [int(w) for _, w in sorted(re.findall(r"(cold_r\d) done rc=0 WALL=(\d+)s", q14))]
    mean = statistics.mean(walls)
    ctx.add("speed.pv.walls", " / ".join(fmt_int(w) for w in walls), "PlasValidate cold runs r1, r2, r3 (s)",
            "ms/queue_14oct.log")
    ctx.add("speed.pv.wall_range", f"{fmt_int(min(walls))}–{fmt_int(max(walls))} s", "their range", "ms/queue_14oct.log")
    ctx.add("speed.pv.wall_mean", f"{mean / 60:.1f} min", "their mean", "ms/queue_14oct.log", raw=mean)
    ctx.add("speed.pv.wall_mean_s", f"{fmt_int(mean)} s", "their mean in seconds", "ms/queue_14oct.log")
    ctx.add("speed.pv.wall_spread", f"{100 * (max(walls) - min(walls)) / min(walls):.2f}%",
            "longest over shortest, less one", "ms/queue_14oct.log")
    cons = [parse_console(ctx.inp.text(ctx.inp.path("ms", f"{r}.console.log")))["flow_cells"] for r in COLD_RUNS]
    fc_wall = {fc: statistics.mean(c[fc]["wall_s"] for c in cons) for fc in FLOW_CELLS}
    fc_cpu = {fc: statistics.mean(c[fc]["cpu_s"] for c in cons) for fc in FLOW_CELLS}
    ctx.add("speed.pv.per_fc", ", ".join(f"{fc_wall[fc] / 60:.1f} min" for fc in FLOW_CELLS),
            "mean wall per flow cell (auto run)", "ms/cold_r*.console.log")
    ctx.add("speed.pv.per_fc_range", fmt_range([w / 60 for w in fc_wall.values()], 1, " min"),
            "range of those", "ms/cold_r*.console.log")
    ctx.add("speed.pv.per_fc_cpu_h", ", ".join(f"{fc_cpu[fc] / 3600:.1f}" for fc in FLOW_CELLS),
            "mean CPU-hours per flow cell", "ms/cold_r*.console.log")
    pv_cpu = sum(fc_cpu.values()) / 3600
    ctx.add("speed.pv.cpu_h", f"{pv_cpu:.1f}", "CPU-hours, mean of the three runs (GPU time excluded)",
            "ms/cold_r*.console.log", raw=pv_cpu)
    # EPI2ME, published configuration, timed once
    q = ctx.inp.text(ctx.inp.path("ms", "queue.log"))
    ew = {fc: int(s) for fc, s in re.findall(r"EPI2ME published (FBC\d+) done rc=0 WALL=(\d+)s", q)}
    ecpu = {fc: trace_cpu_s(ctx.inp.rows(ctx.inp.path("ms", "epi2me", "published", fc, "trace.txt")))
            for fc in FLOW_CELLS}
    etot, ecpu_h = sum(ew.values()), sum(ecpu.values()) / 3600
    ctx.add("speed.epi2me.wall_s", fmt_int(etot), "EPI2ME published configuration, four flow cells (s)", "ms/queue.log")
    ctx.add("speed.epi2me.wall", f"{etot / 3600:.1f} h", "the same in hours", "ms/queue.log", raw=etot / 3600)
    ctx.add("speed.epi2me.per_fc", "/".join(str(round_half_up(ew[fc] / 60)) for fc in FLOW_CELLS),
            "wall per flow cell, minutes rounded", "ms/queue.log")
    ctx.add("speed.epi2me.per_fc_cpu_h", ", ".join(f"{ecpu[fc] / 3600:.1f}" for fc in FLOW_CELLS),
            "CPU-hours per flow cell (trace: real time x %CPU)", "ms/epi2me/published/*/trace.txt")
    ctx.add("speed.epi2me.cpu_h", f"{ecpu_h:.1f}", "CPU-hours, four flow cells", "ms/epi2me/published/*/trace.txt",
            raw=ecpu_h)
    ctx.add("speed.ratio.wall", f"{etot / mean:.1f}", "EPI2ME wall over PlasValidate's mean", "as above",
            raw=etot / mean)
    ctx.add("speed.ratio.cpu", f"{ecpu_h / pv_cpu:.1f}", "EPI2ME CPU-hours over PlasValidate's", "as above",
            raw=ecpu_h / pv_cpu)
    fw = dict(re.findall(r"EPI2ME default_flye (FBC\d+) done rc=0 WALL=(\d+)s", q))
    if fw:
        kept = [fc for fc in FLOW_CELLS if fc in fw]
        ctx.add("speed.epi2me_flye.per_fc_s", "/".join(fmt_int(int(fw[fc])) for fc in kept),
                f"EPI2ME default Flye, wall (s) on {', '.join(kept)}", "ms/queue.log")
        ctx.add("speed.epi2me_flye.per_fc", "/".join(str(round_half_up(int(fw[fc]) / 60)) for fc in kept),
                "the same in minutes, rounded", "ms/queue.log")
    sec_speed_autocycler(ctx)
    # PlasCAT: wall per flow cell from the queue log, CPU from its summary
    for tag, folder, pat in (("plascat048", "plascat", r"PlasCAT (FBC\d+) done WALL=(\d+)s"),
                             ("plascat051", "plascat_u051", r"PlasCAT 0\.5\.1 (FBC\d+) done WALL=(\d+)s")):
        pw = {fc: int(s) for fc, s in re.findall(pat, q14)}
        pcpu = {fc: sum(float(r["cpu_s"] or 0) for r in ctx.inp.rows(ctx.inp.path("ms", folder, "sup", fc,
                                                                                  "summary.tsv")))
                for fc in FLOW_CELLS}
        ptot, pcpu_h = sum(pw.values()), sum(pcpu.values()) / 3600
        ctx.add(f"speed.{tag}.wall", f"{ptot / 3600:.1f} h", "wall, four flow cells", "ms/queue_14oct.log", raw=ptot)
        ctx.add(f"speed.{tag}.per_fc", "/".join(str(round_half_up(pw[fc] / 60)) for fc in FLOW_CELLS),
                "wall per flow cell, minutes rounded", "ms/queue_14oct.log")
        ctx.add(f"speed.{tag}.cpu_h", f"{pcpu_h:.1f}", "CPU-hours, 384 samples", f"ms/{folder}/sup/*/summary.tsv",
                raw=pcpu_h)
        ctx.add(f"speed.{tag}.per_fc_cpu_h", ", ".join(f"{pcpu[fc] / 3600:.1f}" for fc in FLOW_CELLS),
                "CPU-hours per flow cell", f"ms/{folder}/sup/*/summary.tsv")


AUTOCYCLER_SLOTS = 3     # samples at a time in the run the paper reports


def sec_speed_autocycler(ctx: Ctx) -> None:
    """Autocycler, 3 samples at a time x 4 threads, under the stall rule. The paper reports the
    measured wall; the replay of the three-at-a-time order with the per-sample times checks it.
    A run with samples rerun after a freeze keeps their first times in before_watchdog/."""
    root = ctx.inp.path("ms", "autocycler")
    measured = {fc: int(s) for fc, s in re.findall(r"(FBC\d+) DONE wall=(\d+)s", ctx.inp.text(root / "queue.log"))}
    orig, final, cpu_all, cpu_basis, cpu_fc = {}, {}, 0.0, 0.0, Counter()
    for fc in FLOW_CELLS:
        d_orig, d_final = [], []
        for bc in ctx.sc.barcodes:
            t = parse_time_v(ctx.inp.text(root / f"{fc}_{bc}.time"))
            first = root / "before_watchdog" / f"{fc}_{bc}.time"
            t0 = parse_time_v(ctx.inp.text(first)) if first.is_file() else t
            d_final.append(t["wall_s"])
            d_orig.append(t0["wall_s"])
            cpu_all += t["cpu_s"]
            cpu_fc[fc] += t["cpu_s"]
            cpu_basis += t["cpu_s"] if bc not in EXCLUDED else 0
        orig[fc], final[fc] = replay_wall(d_orig, AUTOCYCLER_SLOTS), replay_wall(d_final, AUTOCYCLER_SLOTS)
    ctx.add("speed.autocycler.measured_per_fc", "/".join(fmt_int(measured[fc]) for fc in FLOW_CELLS),
            "measured wall per flow cell (s), freezes included", "ms/autocycler/queue.log")
    ctx.add("speed.autocycler.measured", f"{sum(measured.values()) / 3600:.2f} h", "measured wall, four flow cells",
            "ms/autocycler/queue.log")
    ctx.add("speed.autocycler.replay_first_per_fc", "/".join(fmt_int(orig[fc]) for fc in FLOW_CELLS),
            "replayed wall per flow cell with the first (frozen) runs' times (s)", "ms/autocycler/*.time")
    worst = max(abs(orig[fc] - measured[fc]) for fc in FLOW_CELLS)
    ctx.add("speed.autocycler.replay_check", f"within {max(1, round_half_up(worst))} s",
            "largest gap between that replay and the measured wall", "as above", raw=worst)
    ctx.add("speed.autocycler.replay_per_fc", "/".join(fmt_int(final[fc]) for fc in FLOW_CELLS),
            "replayed wall per flow cell with the reruns (s)", "ms/autocycler/*.time")
    ctx.add("speed.autocycler.replay_per_fc_h", ", ".join(f"{final[fc] / 3600:.2f}" for fc in FLOW_CELLS),
            "the same in hours", "ms/autocycler/*.time")
    ctx.add("speed.autocycler.per_fc_h1", ", ".join(f"{final[fc] / 3600:.1f} h" for fc in FLOW_CELLS),
            "the same to one decimal", "ms/autocycler/*.time")
    ctx.add("speed.autocycler.wall", f"{sum(final.values()) / 3600:.1f} h", "replayed wall, four flow cells",
            "ms/autocycler/*.time", raw=sum(final.values()) / 3600)
    ctx.add("speed.autocycler.wall_2dp", f"{sum(final.values()) / 3600:.2f} h", "the same to two decimals",
            "ms/autocycler/*.time")
    ctx.add("speed.autocycler.per_fc_cpu_h", ", ".join(f"{cpu_fc[fc] / 3600:.1f}" for fc in FLOW_CELLS),
            "CPU-hours per flow cell", "ms/autocycler/*.time")
    ctx.add("speed.autocycler.cpu_h", f"{cpu_all / 3600:.1f}", "CPU-hours, 384 samples (reruns in place)",
            "ms/autocycler/*.time", raw=cpu_all / 3600)
    ctx.add("speed.autocycler.cpu_h_376", f"{cpu_basis / 3600:.1f}", "CPU-hours over the 376 scored samples",
            "ms/autocycler/*.time", raw=cpu_basis / 3600)


def sec_final2(ctx: Ctx) -> None:
    """The release-engine runs (PlasValidate 1.0.0): hac, sizes given, low depth, Table 2,
    determinism across flow cells, the stage table and per-sample times."""
    sup = [ctx.pv_run("final2", r, f"final2/{r}") for r in FINAL2_SUP]
    src = "final2/sup_r1"
    add_accuracy(ctx, "final2.sup.pv", sup[0], src)
    allk = ctx.keys(basis=False)
    same = sum(len({r[k]["seq"] for r in sup}) == 1 and bool(sup[0][k]["seq"]) for k in allk)
    ctx.add("det.sup.final2_runs_identical", f"{same}/{len(allk)}",
            "byte-identical delivered sequences in the three release-engine sup runs", "final2/sup_r1..r3")
    if ("pv", "ms", "cold_r1") in ctx.cache:
        cold = ctx.cache[("pv", "ms", "cold_r1")]
        same = sum(cold[k]["seq"] == sup[0][k]["seq"] for k in allk)
        ctx.add("det.sup.final2_vs_cold", f"{same}/{len(allk)}",
                "sequences identical between the release engine (1.0.0) and 1.0.2", "final2/sup_r1 against ms/cold_r1")
    ctx.add("det.sup.across_fc", across_fc(ctx, sup[0]),
            "designs whose delivered sequence is byte-identical on all four flow cells (sup)", src)
    add_qc(ctx, "qc.sup", sup[0], src)
    add_mixtures(ctx, "mix", "final2", "sup_r1", sup[0])
    sizes = ctx.pv_run("final2", "sup_sizes", "final2/sup_sizes")
    ctx.add("sup.sizes.identical", f"{sum(sizes[k]['seq'] == sup[0][k]['seq'] for k in allk)}/{len(allk)}",
            "sizes given: sequences byte-identical to the reads-only run", "final2/sup_sizes against final2/sup_r1")
    ctx.add("sup.sizes.exact", count(sizes, ctx.keys()), "sizes given: exact, 376 scored", "final2/sup_sizes")
    # hac
    hac = ctx.pv_run("final2", "hac", "final2/hac")
    add_accuracy(ctx, "hac.pv", hac, "final2/hac")
    pub = ctx.epi_run("data/hac", {fc: ctx.inp.path("data", "analysis", "outputs", "outputs", "hac", fc)
                                   for fc in FLOW_CELLS})
    add_accuracy(ctx, "hac.epi2me_published", pub, "data/analysis/outputs/outputs/hac")
    add_paired(ctx, "hac.pv_vs_epi2me_published", hac, pub, "final2/hac against the published outputs")
    ctx.add("det.hac.across_fc", across_fc(ctx, hac),
            "designs whose delivered sequence is byte-identical on all four flow cells (hac)", "final2/hac")
    add_qc(ctx, "qc.hac", hac, "final2/hac")
    hs = ctx.pv_run("final2", "hac_sizes", "final2/hac_sizes")
    ctx.add("hac.sizes.identical", f"{sum(hs[k]['seq'] == hac[k]['seq'] for k in allk)}/{len(allk)}",
            "hac, sizes given: byte-identical to the reads-only run", "final2/hac_sizes against final2/hac")
    held = [k for k in ctx.keys() if holdout_half(k[1])]
    hx = [k for k in held if hac[k]["exact"]]
    hd = [k for k in held if not hac[k]["exact"]]
    ctx.add("holdout.designs", sum(holdout_half(bc) for bc in ctx.sc.barcodes), "designs in the held-out half", "")
    ctx.add("holdout.exact", f"{len(hx)}/{len(held)}", "held-out hac samples matching the design", "final2/hac")
    ctx.add("holdout.differs.verdicts", fmt_counter(hac[k]["verdict"] for k in hd), "verdicts of those that differ",
            "final2/hac")
    ctx.add("holdout.differs.why", fmt_counter(classify_flag(hac[k]["reasons"]) for k in hd), "why they were flagged",
            "final2/hac")
    # low depth
    for run, tier in FINAL2_TIERS:
        t = ctx.pv_run("final2", run, f"final2/{run}")
        ex = [k for k in allk if t[k]["exact"]]
        wrong = [k for k in allk if not t[k]["exact"]]
        ctx.add(f"lowdepth.{tier}.exact", f"{len(ex)}/{len(allk)}", f"{tier}: exact, all samples", f"final2/{run}")
        ctx.add(f"lowdepth.{tier}.exact.verdicts", fmt_counter(t[k]["verdict"] for k in ex),
                f"{tier}: verdicts of the exact samples", f"final2/{run}")
        ctx.add(f"lowdepth.{tier}.differs.verdicts", fmt_counter(t[k]["verdict"] for k in wrong),
                f"{tier}: verdicts of the differing samples (no sequence: none)", f"final2/{run}")
        ctx.add(f"lowdepth.{tier}.fail", f"{sum(t[k]['verdict'] == 'FAIL' for k in allk)}/{len(allk)}",
                f"{tier}: samples that FAIL", f"final2/{run}")
        ctx.add(f"lowdepth.{tier}.differs.pass", sum(t[k]["verdict"] == "PASS" for k in wrong),
                f"{tier}: differing samples with a PASS", f"final2/{run}")
    stage_table(ctx, "final2", "sup_r1")
    per_sample_times(ctx, "final2", FINAL2_SUP, "FBC24981")
    q = ctx.inp.text(ctx.inp.path("final2", "queue.log"))
    w = dict(re.findall(r"(\w+) done rc=0 WALL=(\d+)s", q))
    ctx.add("final2.speed.sup_walls", " / ".join(fmt_int(int(w[r])) for r in FINAL2_SUP if r in w),
            "release engine sup runs r1-r3, warm annotation cache (s)", "final2/queue.log")
    if "hac" in w:
        ctx.add("final2.speed.hac_wall", f"{int(w['hac']) / 60:.1f} min", "release engine hac run, warm cache",
                "final2/queue.log")


def stage_table(ctx: Ctx, root: str, run: str) -> None:
    """Exact matches after each stage: draft, read-anchored refine, Medaka, final (384 samples)."""
    tot = Counter()
    for fc in FLOW_CELLS:
        rd = ctx.inp.path(root, run, f"out_{fc}_default", "barcodes")
        for bc in ctx.sc.barcodes:
            sub = rd / bc
            for stage, d in (("draft", "08_reconcile"), ("refine", "08b_refine"), ("medaka", "09_polish")):
                tot[stage] += ctx.sc.exact(ctx.inp.seq(sub / d / f"{bc}.fasta"), bc)
    run_samples = ctx.cache[("pv", root, run)]
    tot["final"] = sum(v["exact"] for v in run_samples.values())
    for stage, what in (("draft", "the assembly draft"), ("refine", "the read-anchored consensus"),
                        ("medaka", "Medaka"), ("final", "the final sequence")):
        ctx.add(f"stages.{stage}", tot[stage], f"exact after {what}, all 384 samples", f"{root}/{run}")


def per_sample_times(ctx: Ctx, root: str, runs, fc: str) -> None:
    """One flow cell's per-sample times over the timed runs, from each sample's step timings:
    a sample's time is its last step's end less its first step's start; the first report is
    the earliest sample's end less the run's start, and the flow cell's time the last end less
    the start. The per-sample median and range pool the runs; the others are their means."""
    first, total, dur = [], [], []
    for run in runs:
        rd = ctx.inp.path(root, run, f"out_{fc}_default", "barcodes")
        spans = {}
        for bc in ctx.sc.barcodes:
            p = rd / bc / "_timings.json"
            if p.is_file():
                s = json.loads(ctx.inp.text(p))["spans"]
                spans[bc] = (min(x["start"] for x in s), max(x["end"] for x in s))
        t0 = min(a for a, _ in spans.values())
        first.append(min(b for _, b in spans.values()) - t0)
        total.append(max(b for _, b in spans.values()) - t0)
        dur += [b - a for a, b in spans.values()]
    src = f"{root}/{{{','.join(runs)}}}/out_{fc}_default/barcodes/*/_timings.json"
    ctx.add("persample.first_report", f"{statistics.mean(first):.0f} s",
            f"{fc}: first sample finished after (mean of {len(runs)} runs)", src, raw=first)
    ctx.add("persample.median", f"{statistics.median(dur):.0f} s", f"{fc}: median time per sample, runs pooled", src)
    ctx.add("persample.range", f"{min(dur):.0f}–{max(dur):.0f} s", f"{fc}: range per sample, runs pooled", src)
    ctx.add("persample.flow_cell", f"{statistics.mean(total) / 60:.1f} min",
            f"{fc}: all 96 samples (mean of {len(runs)} runs)", src, raw=total)


def sec_rel(ctx: Ctx) -> None:
    """Flye as the first assembler (release candidate 12fe868), beside a reads-only run of the
    same commit."""
    flye = ctx.pv_run("rel", "sup_flye_first", "rel/sup_flye_first")
    base = ctx.pv_run("rel", "sup_default_r4", "rel/sup_default_r4")
    allk = ctx.keys(basis=False)
    ctx.add("sup.flye_first.exact", f"{count(flye, allk)}/{len(allk)}", "Flye first: exact, all samples",
            "rel/sup_flye_first")
    changed = [k for k in allk if base[k]["exact"] != flye[k]["exact"]]
    ctx.add("sup.flye_first.changed", ", ".join(f"{fc} {bc}" for fc, bc in changed) or "none",
            "samples whose match changed against the reads-only run", "rel/sup_flye_first against rel/sup_default_r4")
    ctx.add("sup.flye_first.changed.verdicts", fmt_counter(flye[k]["verdict"] for k in changed),
            "their verdicts with Flye first", "rel/sup_flye_first")


def sec_p12(ctx: Ctx) -> None:
    """The ELP plasmid p12 (22,256 bp) on 4 CPU threads, every tool."""
    design = ""
    if ctx.inp.has("elp_designs"):
        design = ctx.inp.seq(ctx.inp.path("elp_designs", "p12.fasta"))
    from validation_engine.benchmark import compare_detail, exact_match
    if ctx.inp.has("final2"):
        seq = ctx.inp.seq(ctx.inp.path("final2", "p12_4threads", "10_reorient", "barcode01.fasta"))
        w = dict(re.findall(r"(\w+) done rc=0 WALL=(\d+)s", ctx.inp.text(ctx.inp.path("final2", "queue.log"))))
        ctx.add("p12.pv.wall", f"{int(w['p12_4threads']) / 60:.0f} min", "PlasValidate on 4 threads",
                "final2/queue.log", raw=int(w["p12_4threads"]))
        ctx.add("p12.pv.length", f"{len(seq):,} bp", "PlasValidate's sequence", "final2/p12_4threads")
        qc = ctx.inp.rows(ctx.inp.path("final2", "p12_4threads", "qc_summary.tsv"), quoting=csv.QUOTE_NONE)
        ctx.add("p12.pv.verdict", qc[0]["verdict"], "its verdict", "final2/p12_4threads")
        if design:
            ctx.add("p12.pv.exact", "yes" if exact_match(seq, design) else "no", "exact to the design",
                    "final2/p12_4threads against elp_designs/p12.fasta")
    if ctx.inp.has("epi2me_p12"):
        seq = ctx.inp.seq(ctx.inp.path("epi2me_p12", "out", "p12.final.fasta"))
        walls = [int(m) for f in ("done_first_run.txt", "done.txt")
                 for m in re.findall(r"wall=(\d+)s", ctx.inp.text(ctx.inp.path("epi2me_p12", f)))]
        ctx.add("p12.epi2me.wall", f"{sum(walls) / 3600:.1f} h", "EPI2ME on 4 CPUs (first run, then the resumed "
                "polish)", "epi2me_p12/done_first_run.txt, done.txt", raw=sum(walls))
        ctx.add("p12.epi2me.length", f"{len(seq):,} bp", "EPI2ME's sequence", "epi2me_p12/out")
        status = ctx.inp.path("epi2me_p12", "out", "sample_status.txt")
        if status.is_file():
            last = next(csv.reader([ctx.inp.text(status).strip().splitlines()[-1]]))
            ctx.add("p12.epi2me.status", last[1] if len(last) > 1 else last[0],
                    "EPI2ME's status for the sample", "epi2me_p12/out/sample_status.txt")
        if design:
            d = compare_detail(seq, design, want_msa=False)
            ctx.add("p12.epi2me.short_by", f"{len(design) - len(seq):,} bp", "shorter than the design", "")
            big = max(d["variants"], key=lambda v: v.get("len", 1)) if d["variants"] else None
            ctx.add("p12.epi2me.other_differences", len(d["variants"]) - (1 if big else 0),
                    "differences from the design besides the longest one", "epi2me_p12/out against the design",
                    raw=json.dumps({k: d[k] for k in ("snps", "indel_bp", "unaligned_bp", "missing_bp")}))
    if ctx.inp.has("ms"):
        ac = ctx.inp.path("ms", "autocycler", "elp", "p12", "consensus_assembly.fasta")
        seq = ctx.inp.seq(ac) if ac.is_file() else ""
        ctx.add("p12.autocycler", f"{len(seq):,} bp" if seq else "no assembly", "Autocycler's result",
                "ms/autocycler/elp/p12")
        t = parse_time_v(ctx.inp.text(ctx.inp.path("ms", "autocycler", "elp_p12.time")))
        ctx.add("p12.autocycler.wall", f"{t['wall_s'] / 60:.0f} min", "its wall time", "ms/autocycler/elp_p12.time")
        pc = ctx.inp.path("ms", "plascat", "elp_p12")
        done = ctx.inp.text(pc / "done.txt").strip()
        fa = pc / "asm" / "final_assembly.fasta"
        seq = ctx.inp.seq(fa) if fa.is_file() else ""
        ctx.add("p12.plascat", f"{len(seq):,} bp" if seq else "no assembly", "PlasCAT's result",
                "ms/plascat/elp_p12", raw=done)


SECTIONS = [
    (("ms", "data"), sec_sup_pv),
    (("ms", "data"), sec_sup_epi2me),
    (("ms", "data"), sec_sup_others),
    (("ms",), sec_ms79_consoles),
    (("ms",), sec_speed),
    (("final2", "data"), sec_final2),
    (("rel", "data"), sec_rel),
    (("data",), sec_p12),
]


# --------------------------------------------------------------------------------------- #
# Checking against the documents                                                           #
# --------------------------------------------------------------------------------------- #
def load_expected(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def check(numbers: dict[str, str], expected: list[dict]) -> tuple[list[str], int, int, int]:
    """Each quoted number beside the worked-out one. Returns (lines, matched, differ, absent)."""
    lines, ok, bad, absent = [], 0, 0, 0
    for e in expected:
        got = numbers.get(e["id"])
        if got is None:
            status, absent = "NOT WORKED OUT", absent + 1
        elif got == e["expected"]:
            status, ok = "MATCH", ok + 1
        else:
            status, bad = "DIFFERS", bad + 1
        lines.append(f"{status:15}\t{e['id']}\t{e['document']}: {e['expected']!r}\tworked out: "
                     f"{got!r}" + (f"\t({e['note']})" if e.get("note") else ""))
    return lines, ok, bad, absent


def write_tsv(path: Path, header: list[str], rows) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def parse_roots(items: list[str]) -> dict[str, Path]:
    roots = {}
    for item in items:
        name, sep, path = item.partition("=")
        if not sep or name not in ROOTS:
            raise SystemExit(f"--root takes NAME=DIR with NAME one of {', '.join(ROOTS)}: {item!r}")
        roots[name] = Path(path)
    return roots


def run(roots: dict[str, Path]) -> Ctx:
    inp = Inputs(roots)
    ctx = Ctx(inp)
    for needs, fn in SECTIONS:
        if not inp.has(*needs):
            ctx.notes.append(f"{fn.__name__} skipped: needs --root {' and '.join(needs)}")
            continue
        try:
            fn(ctx)
        except (OSError, KeyError, ValueError, StopIteration) as exc:
            ctx.notes.append(f"{fn.__name__} stopped: {type(exc).__name__}: {exc}")
    return ctx


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", type=Path, required=True, help="the plasmid_2025.04 dataset root")
    ap.add_argument("--root", action="append", default=[], metavar="NAME=DIR",
                    help=f"a folder of runs (repeatable); NAME is one of {', '.join(n for n in ROOTS if n != 'data')}")
    ap.add_argument("--out", type=Path, required=True, help="where the tables go")
    ap.add_argument("--check", type=Path, help="expected.tsv: the numbers as the documents quote them")
    a = ap.parse_args(argv)
    roots = parse_roots(a.root)
    roots["data"] = a.data
    for name, p in roots.items():
        if not p.is_dir():
            ap.error(f"--root {name}: not a directory: {p}")
    t0 = time.time()
    ctx = run(roots)
    a.out.mkdir(parents=True, exist_ok=True)
    write_tsv(a.out / "numbers.tsv", ["id", "value", "exact_value", "what", "source"], ctx.numbers)
    write_tsv(a.out / "per_sample.tsv", ["run", "flow_cell", "barcode", "in_376", "length", "sequence_sha256_16",
                                         "exact", "verdict"], ctx.samples)
    write_tsv(a.out / "inputs_used.tsv", ["root", "path"], sorted(ctx.inp.used))
    for n in ctx.notes:
        print(f"note: {n}", file=sys.stderr)
    print(f"{len(ctx.numbers)} numbers from {len(ctx.inp.used)} files in {time.time() - t0:.0f} s -> {a.out}")
    if not a.check:
        return 0
    lines, ok, bad, absent = check({n[0]: n[1] for n in ctx.numbers}, load_expected(a.check))
    summary = f"{ok} match, {bad} differ, {absent} not worked out (of {ok + bad + absent} quoted numbers)"
    (a.out / "check.txt").write_text("\n".join(lines + ["", summary] + [f"note: {n}" for n in ctx.notes]) + "\n",
                                     encoding="utf-8")
    for ln in lines:
        if not ln.startswith("MATCH"):
            print(ln)
    print(summary)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

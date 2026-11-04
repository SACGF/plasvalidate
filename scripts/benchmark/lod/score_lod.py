#!/usr/bin/env python
"""Score limits-of-detection runs: per cell flagged/runs, LoD95, false flags, wrong PASSes.

A run is caught when a check relevant to its kind flags it (WARN or FAIL); "FAIL" counts only
the checks that FAIL it (``*_fail``, recorded from 1.3.0 on; an older archive shows n/a). A
cell is one kind, reads (sup or hac), depth and share: 3 clones x 5 seeds = 15 runs. LoD95 is
the lowest share caught in at least 95% of the runs there and at every higher share tested.
With 15 runs that means 15 of 15, whose Clopper-Pearson lower 95% bound is 78%.

    python scripts/benchmark/lod/score_lod.py --results R.jsonl[.gz] [--results ...] \
        [--out DIR] [--check EXPECTED.tsv] [--cli CLI.jsonl]

Writes to ``--out`` (default: beside the first results file): ``lod_cells.tsv``,
``lod95.tsv`` and ``LOD.md`` (the tables, the false flags in the clean controls, and every
wrong sequence that PASSes). ``--check`` compares ``lod_cells.tsv`` with EXPECTED and exits 1
on any difference. ``--cli`` sets runs made through the command line beside the same runs
in-process (verdict, sequence and flags) in ``LOD.md``.
"""

from __future__ import annotations

import argparse
import collections
import gzip
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_lod import classify  # noqa: E402

ORDER = ("plasmid", "shared", "snp", "del10", "mixed3", "sv500", "ins1k")
CHECKS = ("second_plasmid", "second_version", "mixed_clone", "structural", "minority_clone")
RELEVANT = {"plasmid": ("second_plasmid",), "shared": ("second_plasmid", "structural"),
            "snp": ("second_version", "mixed_clone"), "del10": ("second_version", "mixed_clone"),
            "mixed3": ("mixed_clone", "second_version", "minority_clone"),
            "sv500": ("structural", "second_version"),
            "ins1k": ("structural", "second_version")}
NAME = {"plasmid": "Second plasmid (unrelated)",
        "shared": "Second plasmid sharing 74% (backbone)",
        "snp": "Second version: one-base substitution",
        "del10": "Second version: 10 bp deletion",
        "mixed3": "Mixed clone: three substitutions together",
        "sv500": "Subpopulation: 500 bp deletion",
        "ins1k": "Subpopulation: 1.3 kb insertion"}
# which kinds the report's sentence speaks for
SECOND_PLASMID_KINDS = ("plasmid", "shared")
SECOND_VERSION_KINDS = ("snp", "del10", "mixed3", "sv500", "ins1k")
TYPES = ("sup", "hac")
DEPTHS = (100, 500, 2000)
CELL_COLUMNS = ("kind", "reads", "depth", "share", "runs", "flagged", "flagged_lower95",
                "failed")
LOD_COLUMNS = ("kind", "reads", "depth", "lod95_flagged", "lod95_fail")


def load(paths) -> list[dict]:
    rs = []
    for p in paths:
        op = gzip.open if str(p).endswith(".gz") else open
        with op(p, "rt", encoding="utf-8") as fh:
            rs += [json.loads(ln) for ln in fh if ln.strip()]
    return rs


def flags(r: dict) -> dict:
    """The checks that flagged run *r*, from its reasons (so every engine is read the same
    way)."""
    return classify(r.get("reasons", ""))


def caught(r: dict, checks) -> bool:
    f = flags(r)
    return any(f[c] for c in checks)


def caught_fail(r: dict, checks):
    """True or False when the run recorded its FAIL-level checks, else None."""
    if "second_plasmid_fail" not in r:
        return None
    return any(r.get(f"{c}_fail") for c in checks)


def lower95(k: int, n: int) -> float:
    """Clopper-Pearson two-sided 95% lower bound for k of n."""
    if n == 0 or k == 0:
        return 0.0
    if k == n:
        return 0.025 ** (1 / n)

    def tail(p):           # P(X >= k | n, p)
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if tail(mid) < 0.025:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def pct(f: float) -> str:
    return f"{f * 100:g}%"


class Scored:
    def __init__(self, rs: list[dict]):
        self.all = rs
        self.ok = [r for r in rs if not r.get("error")]
        self.errors = [r for r in rs if r.get("error")]
        self.by = collections.defaultdict(list)
        for r in self.ok:
            self.by[(r["kind"], r["type"], r["depth"], r["frac"])].append(r)
        self.shares = sorted({r["frac"] for r in self.ok if r.get("frac", 0) > 0})

    def kind_shares(self, kind):
        return [f for f in self.shares
                if any(self.by[(kind, t, d, f)] for t in TYPES for d in DEPTHS)]

    def rate(self, kind, t, d, f, fail=False):
        v = self.by[(kind, t, d, f)]
        if fail:
            got = [caught_fail(r, RELEVANT[kind]) for r in v]
            if any(g is None for g in got):
                return None, len(v)
            return sum(got), len(v)
        return sum(caught(r, RELEVANT[kind]) for r in v), len(v)

    def lod(self, kind, t, d, fail=False):
        """(lowest share caught in >= 95% there and at every higher share, or None) and
        whether it could be worked out (False: FAIL levels weren't recorded)."""
        best = None
        for f in reversed(self.shares):
            k, n = self.rate(kind, t, d, f, fail)
            if not n:
                continue
            if k is None:
                return None, False
            if k / n >= 0.95:
                best = f
            else:
                break
        return best, True

    def cells(self) -> list[dict]:
        out = []
        for kind in ORDER:
            for t in TYPES:
                for d in DEPTHS:
                    for f in self.shares:
                        k, n = self.rate(kind, t, d, f)
                        if not n:
                            continue
                        kf, _ = self.rate(kind, t, d, f, fail=True)
                        out.append({"kind": kind, "reads": t, "depth": d, "share": f"{f:g}",
                                    "runs": n, "flagged": k,
                                    "flagged_lower95": f"{lower95(k, n):.3f}",
                                    "failed": "n/a" if kf is None else kf})
        return out

    def lod_rows(self) -> list[dict]:
        out = []
        for kind in ORDER:
            for t in TYPES:
                for d in DEPTHS:
                    if not any(self.by[(kind, t, d, f)] for f in self.shares):
                        continue
                    best, _ = self.lod(kind, t, d)
                    bf, known = self.lod(kind, t, d, fail=True)
                    out.append({"kind": kind, "reads": t, "depth": d,
                                "lod95_flagged": pct(best) if best else ">50%",
                                "lod95_fail": ("n/a" if not known
                                               else pct(bf) if bf else ">50%")})
        return out


def write_tsv(path: Path, rows: list[dict], columns) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in columns) + "\n")


def read_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        lines = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    return [dict(zip(lines[0], ln)) for ln in lines[1:]]


def lod_range(rows: list[dict], kinds, column: str = "lod95_flagged") -> tuple[int, int]:
    """(lowest, highest) LoD95 in percent over *kinds*, every reads and depth; a limit above
    the highest share tested counts as 50."""
    vals = []
    for r in rows:
        if r["kind"] in kinds and r[column] != "n/a":
            v = r[column]
            vals.append(50.0 if v.startswith(">") else float(v.rstrip("%")))
    if not vals:
        raise ValueError(f"no LoD95 for {kinds}")
    return round(min(vals)), round(max(vals))


def markdown(s: Scored, cli: list[dict] | None = None) -> str:
    eng = collections.defaultdict(set)
    for r in s.ok:
        eng[r["kind"]].add(r.get("engine") or "unknown")
    engines = sorted({e for v in eng.values() for e in v})
    backends = sorted({r.get("medaka_backend", "not recorded") for r in s.ok})
    out = [f"# Limits of detection, engine {', '.join(engines)}", "",
           "Engine per kind: " + "; ".join(f"{k} {', '.join(sorted(v))}"
                                            for k, v in sorted(eng.items())) + ".",
           f"Medaka: {', '.join(backends)}. Runs: {len(s.all)}, errors: {len(s.errors)}.", "",
           "Real FBC24981 reads of three clean clones (barcode55 2.7 kb, barcode88 5.2 kb, "
           "barcode09 7.2 kb), with a known share of reads replaced or edited; 5 seeds x 3 "
           "clones = 15 runs per cell. A run is caught when the check named in brackets flags "
           "it (WARN or FAIL). LoD = the lowest share caught in >= 95% of runs at that share "
           "and every share above it. 15 of 15 has a Clopper-Pearson lower 95% bound of 78%.",
           ""]
    summary = []
    for kind in ORDER:
        checks = RELEVANT[kind]
        kfr = s.kind_shares(kind)
        if not kfr:
            continue
        out += [f"## {NAME[kind]}  (check: {' or '.join(checks)})", "",
                "| reads | depth | " + " | ".join(f"{f * 100:g}%" for f in kfr) + " | LoD |",
                "|---|---|" + "---|" * (len(kfr) + 1)]
        for t in TYPES:
            for d in DEPTHS:
                best, _ = s.lod(kind, t, d)
                rates = [s.rate(kind, t, d, f) for f in s.shares]
                if not any(n for _, n in rates):
                    continue
                cells = [f"{k}/{n}" for k, n in rates if n]
                out.append(f"| {t} | {d}x | " + " | ".join(cells)
                           + (f" | {best * 100:g}% |" if best else " | >50% |"))
                summary.append((kind, t, d, best))
        for f in (0.20, 0.50):
            pool = [r for (k, t, d, fr), v in s.by.items() if k == kind and fr == f for r in v]
            if pool:
                c = collections.Counter()
                for r in pool:
                    fl = flags(r)
                    for name in CHECKS:
                        c[name] += bool(fl[name])
                out.append(f"\nAt {f * 100:g}%: {len(pool)} runs; flagged as "
                           + ", ".join(f"{k} {v}" for k, v in c.items() if v))
        if kind in SECOND_VERSION_KINDS:
            flip = {f: sum(r["exact_variant"] for (k, t, d, fr), v in s.by.items()
                           if k == kind and fr == f for r in v) for f in s.shares}
            n50 = sum(1 for (k, t, d, fr), v in s.by.items() if k == kind and fr == 0.5
                      for r in v)
            out.append("Delivered sequence is the minority version: "
                       + ", ".join(f"{f * 100:g}% {flip[f]}" for f in s.shares if flip[f])
                       + (f" (of {n50} per share)" if any(flip.values()) else "never"))
        else:
            notA = {f: sum(not r["exact_A"] for (k, t, d, fr), v in s.by.items()
                           if k == kind and fr == f for r in v) for f in s.shares}
            out.append("Delivered sequence not clone A: "
                       + (", ".join(f"{f * 100:g}% {notA[f]}" for f in s.shares if notA[f])
                          or "never"))
        out.append("")
    out += ["## Clean controls (0%): false flags", "",
            "| reads | depth | runs | second plasmid | second version | mixed clone | "
            "structural | any WARN/FAIL |", "|---|---|---|---|---|---|---|---|"]
    for t in TYPES:
        for d in DEPTHS:
            v = s.by[("control", t, d, 0.0)]
            out.append(f"| {t} | {d}x | {len(v)} | "
                       + " | ".join(str(sum(bool(flags(r)[f]) for r in v))
                                    for f in ("second_plasmid", "second_version", "mixed_clone",
                                              "structural"))
                       + f" | {sum(r['verdict'] != 'PASS' for r in v)} |")
    minority = sum(flags(r)["minority_clone"] for t in TYPES for d in DEPTHS
                   for r in s.by[("control", t, d, 0.0)])
    out.append("")
    out.append(f"Possible minority clone in a clean control: {minority}.")
    out.append("")
    out.append("## LoD summary")
    out.append("")
    out.append("| check | sup 100x | sup 500x | sup 2000x | hac 100x | hac 500x | hac 2000x |")
    out.append("|---|---|---|---|---|---|---|")
    for kind in ORDER:
        row = {(t, d): b for k, t, d, b in summary if k == kind}
        if not row:
            continue
        out.append(f"| {NAME[kind]} | "
                   + " | ".join((f"{row.get((t, d)) * 100:g}%" if row.get((t, d)) else ">50%")
                                for t in TYPES for d in DEPTHS) + " |")
    rows = s.lod_rows()
    if any(r["lod95_fail"] != "n/a" for r in rows):
        out += ["", "## LoD summary, FAIL only", "",
                "| check | sup 100x | sup 500x | sup 2000x | hac 100x | hac 500x | hac 2000x |",
                "|---|---|---|---|---|---|---|"]
        for kind in ORDER:
            got = {(r["reads"], r["depth"]): r["lod95_fail"] for r in rows if r["kind"] == kind}
            if got:
                out.append(f"| {NAME[kind]} | "
                           + " | ".join(got.get((t, d), "") for t in TYPES for d in DEPTHS) + " |")
    v3 = [r for r in s.ok if r["kind"] != "plasmid"]
    wp = [r for r in v3 if r["verdict"] == "PASS" and not r["exact_A"]
          and not r.get("exact_variant")]
    out += ["", "## Wrong sequence and PASS", "",
            f"{len(wp)} of {len(v3)} runs (every kind but the unrelated second plasmid) "
            f"delivered a sequence that is neither clone A nor the edited version and PASSed."]
    out += [f"- {r['id']}: {r['length']} bp; {r['reasons'][:150]}" for r in wp]
    if s.errors:
        out += ["", "## Errors", ""] + [f"- {r['id']}: {r['error']}" for r in s.errors]
    if cli is not None:
        ip = {r["id"]: r for r in s.ok}
        same = {"verdict": 0, "sequence": 0, "flags": 0}
        pairs = [(c, ip[c["id"]]) for c in cli if not c.get("error") and c["id"] in ip]
        diffs = []
        for c, r in pairs:
            sv = c["verdict"] == r["verdict"]
            sq = (c["exact_A"], c["exact_variant"], c["length"]) == \
                (r["exact_A"], r["exact_variant"], r["length"])
            sf = flags(c) == flags(r)
            same["verdict"] += sv
            same["sequence"] += sq
            same["flags"] += sf
            if not (sv and sq and sf):
                diffs.append(f"- {c['id']}: in-process {r['verdict']} {r['length']} bp, "
                             f"command line {c['verdict']} {c['length']} bp")
        out += ["", "## Command line against in-process", "",
                f"{len(pairs)} runs both ways: the same verdict in {same['verdict']}, the same "
                f"sequence in {same['sequence']}, the same checks flagged in {same['flags']}."]
        out += diffs
    return "\n".join(out) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--results", type=Path, action="append", required=True,
                    help="JSONL (or .jsonl.gz) of runs; repeatable")
    ap.add_argument("--out", type=Path, help="where the tables go (default: beside --results)")
    ap.add_argument("--check", type=Path, help="expected lod_cells.tsv; exit 1 on a difference")
    ap.add_argument("--cli", type=Path, help="the same runs through the command line")
    a = ap.parse_args(argv)
    s = Scored(load(a.results))
    out = a.out or a.results[0].parent
    out.mkdir(parents=True, exist_ok=True)
    cells = s.cells()
    write_tsv(out / "lod_cells.tsv", cells, CELL_COLUMNS)
    write_tsv(out / "lod95.tsv", s.lod_rows(), LOD_COLUMNS)
    (out / "LOD.md").write_text(markdown(s, load([a.cli]) if a.cli else None),
                                encoding="utf-8")
    print(f"{len(s.all)} runs ({len(s.errors)} errors), {len(cells)} cells -> {out}")
    if a.check:
        want = read_tsv(a.check)
        got = [{c: str(r[c]) for c in CELL_COLUMNS} for r in cells]
        if want != got:
            wk = {(r["kind"], r["reads"], r["depth"], r["share"]): r for r in want}
            gk = {(r["kind"], r["reads"], r["depth"], r["share"]): r for r in got}
            for k in sorted(set(wk) | set(gk)):
                if wk.get(k) != gk.get(k):
                    print(f"differs: {k}: expected {wk.get(k)}, got {gk.get(k)}",
                          file=sys.stderr)
            return 1
        print(f"check: {len(got)} cells equal {a.check}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

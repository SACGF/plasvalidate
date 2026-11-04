#!/usr/bin/env python
"""Score the depth tiers: exact sequences, and how each verdict catches the wrong ones (K1).

Reads the runs laid out as

    RUNS/full/nodesign/out_<FC>_default/            the full-depth reads (the baseline)
    RUNS/full/design/out_<FC>_default/              the same with the designs (if run)
    RUNS/x<NN>/{nodesign,design}/out_<FC>_default/  each thinned tier, without and with the
                                                    designs (named by barcode)

and, per tier, arm and flow cell, counts the exact sequences (of 384, and of the 376 that
leave out barcodes 02 and 19, whose reads and published design differ at one base), the wrong
ones by verdict, and which check caught each wrong one:

  reference      the sequence differs from the supplied design (design arm only)
  second plasmid not a single plasmid, possible second plasmid
  second version possible second version, most reads disagree
  mixed clone    mixed clone, possible minority clone
  homopolymer    a homopolymer length the reads don't settle
  structural     a structural variant
  size/assembly  size, length, tandem, collapse or circularity reasons
  depth only     nothing but the depth reasons (consensus depth, low depth, low read diversity)

``--rule`` predicts each sample's verdict offline under a proposed rule:

  R0  reference-free: a FAIL whose only reasons are the depth reasons becomes a WARN
  R1  the same, only with a design that matches exactly (0 differences, compared over the
      whole design), only on the default floor (the target coverage), and only from
      ``--min-frac`` of that floor up (the proposed qc.py change, LOW_DEPTH_WARN_FRAC)

and reports, per tier and set of flow cells, the exact FAILs it turns amber (recovered), the
wrong sequences it turns amber, and the samples it turns amber whose full-depth verdict is a
FAIL. ``--split`` names the tuning and test flow cells; ``--sets tune`` scores only the tuning
flow cells (the test flow cells are scored once, after the fraction is chosen).

    python scripts/benchmark/score_tiers.py --runs RUNS --data ONT_DATA \
        --split tune=FBC24981,FBC27737 test=FBC27807,FBC27848 [--sets tune|test|all] \
        [--rule R0|R1] [--min-frac 0.4] [--tune 0.25,0.4,0.5,0.67] [--out DIR]

Writes ``tiers_summary.tsv``, ``tiers_per_sample.tsv`` and ``tiers.md`` to ``--out``
(default: RUNS).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import sys
from pathlib import Path

_REPO = Path(__file__).resolve().parents[2]
if (_REPO / "validation_engine" / "__init__.py").is_file():
    sys.path.insert(0, str(_REPO))

FLOW_CELLS = ("FBC24981", "FBC27737", "FBC27807", "FBC27848")
LEFT_OUT = ("barcode02", "barcode19")       # reads and published design differ at one base
ARMS = ("nodesign", "design")
# The depth reasons, as qc.py words them. A reason can hold "; " itself, so the reasons column
# (joined with "; ") is matched whole, never split.
_DEPTH_FAIL = (r"read-anchored consensus depth (?P<shown>\d+)x is below the (?P<floor>\d+)x "
               r"(?P<name>target coverage|minimum consensus depth); too few reads aligned to "
               r"support the consensus")
_LOW_DEPTH = r"low depth \d+x \(min \d+x\)"
_LOW_DIVERSITY = (r"low read diversity: only \d+x distinct coverage across all subsamples vs "
                  r"\d+x per subsample; reads were heavily reused \(subsamples not independent\)")
DEPTH_ONLY = re.compile(rf"{_DEPTH_FAIL}(?:; {_LOW_DEPTH})?(?:; {_LOW_DIVERSITY})?")
DEPTH_WARNS = re.compile(rf"(?:{_LOW_DEPTH})?(?:; )?(?:{_LOW_DIVERSITY})?")
CATEGORIES = ("reference", "second plasmid", "second version", "mixed clone", "homopolymer",
              "structural", "size/assembly", "depth only", "other")
_CATCH = (
    ("reference", ("differs from the reference", "does not align to the supplied reference",
                   "does not cover the whole reference", "identity ", "the reference (",
                   "a reference was supplied", "the supplied reference could not",
                   "run length unresolved", "the reference")),
    ("second plasmid", ("not a single plasmid", "possible second plasmid")),
    ("second version", ("possible second version", "most reads disagree")),
    ("mixed clone", ("mixed clone:", "possible minority clone")),
    ("homopolymer", ("homopolymer length",)),
    ("structural", ("structural variant",)),
    ("size/assembly", ("not assembled", "no assembly produced", "not processed", "not finished",
                       "tandem repeat", "near-identical", "outside the expected",
                       "differs from the read prediction", "size conflict",
                       "collapsed a long repeat", "reads indicate", "read-length",
                       "assembly not circularised", "circularity not supported",
                       "consensus columns", "recovered ")),
)
# the four wrong sequences whose only reasons were the depth family in the old tiers
# (CHANGELOG 1.2.0): flow cell, barcode, old tiers
KNOWN_CASES = (("FBC27737", "barcode90", (50,)), ("FBC27848", "barcode22", (50, 30)),
               ("FBC24981", "barcode51", (30,)))
def caught_by(reasons) -> set[str]:
    """The checks that flag a sample (its reasons, as the qc_summary.tsv column or a list):
    every category whose wording is in them, "depth only" when the depth reasons are all
    there is, or "other"."""
    text = reasons if isinstance(reasons, str) else "; ".join(reasons)
    if not text:
        return set()
    if DEPTH_ONLY.fullmatch(text) or DEPTH_WARNS.fullmatch(text):
        return {"depth only"}
    cats = {name for name, keys in _CATCH if any(k in text for k in keys)}
    return cats or {"other"}


def predict(row: dict, rule: str | None, min_frac: float) -> str:
    """The verdict under *rule* (None: as it is)."""
    v = row["verdict"]
    if not rule or v != "FAIL":
        return v
    m = DEPTH_ONLY.fullmatch(row["reasons"] or "")
    if not m:
        return v                              # another reason, or no depth FAIL at all
    floor_name = m.group("name")
    if rule == "R0":
        return "WARN"
    if rule != "R1":
        raise ValueError(rule)
    if floor_name != "target coverage":
        return v                              # an explicit --min-consensus-depth keeps it
    depth, floor = row.get("consensus_depth"), row.get("floor")
    if depth is None or floor is None or depth < min_frac * floor:
        return v
    if row.get("ref_variants") != "0" or not row.get("ref_identity"):
        return v                              # needs a design, matched with no difference
    return "WARN"


def _read_tsv(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _floor(run: Path, barcode: str) -> float | None:
    """The consensus-depth floor QC judged *barcode* against: its own qc_config.json (an auto
    run keeps one per barcode), else the run's, read as qc.py reads it."""
    from validation_engine.qc import QCThresholds
    for path in (run / "barcodes" / barcode / "qc_config.json", run / "qc_config.json"):
        if path.is_file():
            floor = QCThresholds.from_file(path).consensus_depth_floor()
            return floor[0] if floor else None
    return None


def designs(data: Path) -> dict[str, tuple[str, str, bool]]:
    """``{barcode: (alias, design sequence, md5 odd)}``."""
    from validation_engine import benchmark as B
    sheet = data / "analysis" / "inputs" / "sample_sheet.csv"
    refs = data / "analysis" / "inputs" / "references" / "full_reference"
    out = {}
    for bc, alias, _exp in B.load_sample_sheet(sheet):
        seq = (B._longest_seq(refs / f"{alias}.full_reference.fasta") or "").upper()
        out[bc] = (alias, seq, int(hashlib.md5(seq.encode()).hexdigest(), 16) % 2 == 1)
    return out


def load_run(run: Path, fc_designs: dict) -> dict[str, dict]:
    """``{barcode: row}`` for one auto run: verdict, reasons, the float consensus depth and
    floor, the reference columns, and whether the delivered sequence is the design."""
    from validation_engine import benchmark as B
    qc = {r["barcode"]: r for r in _read_tsv(run / "qc_summary.tsv")}
    refine = {r["barcode"]: r for r in _read_tsv(run / "08b_refine" / "refine_summary.tsv")}
    out = {}
    for bc, (alias, des, odd) in fc_designs.items():
        q = qc.get(bc, {})
        f = B._find_our_final(run, bc)
        seq = (B._longest_seq(f) or "").upper() if f else ""
        try:
            depth = float(refine.get(bc, {}).get("mean_depth", ""))
        except ValueError:
            depth = None
        out[bc] = {"barcode": bc, "alias": alias, "verdict": q.get("verdict", "none"),
                   "reasons": q.get("reasons", ""), "ref_variants": q.get("ref_variants", ""),
                   "ref_identity": q.get("ref_identity", ""), "consensus_depth": depth,
                   "floor": _floor(run, bc), "delivered": bool(seq),
                   "exact": bool(seq) and bool(des) and B.exact_match(seq, des),
                   "md5_odd": odd}
    return out


def tiers_present(runs: Path) -> list[str]:
    found = [p.name for p in runs.iterdir() if p.is_dir() and re.fullmatch(r"x\d+", p.name)]
    return (["full"] if (runs / "full").is_dir() else []) + \
        sorted(found, key=lambda t: -int(t[1:]))


def collect(runs: Path, data: Path, fcs) -> dict:
    """``{(tier, arm, fc): {barcode: row}}`` for every run present."""
    des = designs(data)
    out = {}
    for tier in tiers_present(runs):
        for arm in ARMS:
            for fc in fcs:
                run = runs / tier / arm / f"out_{fc}_default"
                if (run / "qc_summary.tsv").is_file():
                    out[(tier, arm, fc)] = load_run(run, des)
    return out


def summarise(rows: list[dict]) -> dict:
    n = len(rows)
    s = {"samples": n, "exact": sum(r["exact"] for r in rows),
         "exact_376": sum(r["exact"] for r in rows if r["barcode"] not in LEFT_OUT),
         "none": sum(not r["delivered"] for r in rows)}
    wrong = [r for r in rows if r["delivered"] and not r["exact"]]
    s["wrong"] = len(wrong)
    for v in ("PASS", "WARN", "FAIL"):
        s[f"wrong_{v}"] = sum(r["verdict"] == v for r in wrong)
    for c in CATEGORIES:
        s[f"caught_{c}"] = sum(c in caught_by(r["reasons"]) for r in wrong
                               if r["verdict"] != "PASS")
    for v in ("PASS", "WARN", "FAIL"):
        s[f"exact_{v}"] = sum(r["verdict"] == v for r in rows if r["exact"])
    return s


def rule_stats(rows: list[dict], full: dict, rule: str, frac: float) -> dict:
    """What *rule* does to *rows* (one tier, arm and set of flow cells). *full* maps
    (fc, barcode) to the full-depth verdict."""
    s = {"exact_fail": 0, "exact_fail_depth_only": 0, "recovered": 0, "wrong_amber": 0,
         "full_fail_amber": 0, "wrong": 0}
    for r in rows:
        new = predict(r, rule, frac)
        changed = r["verdict"] == "FAIL" and new == "WARN"
        if r["exact"] and r["verdict"] == "FAIL":
            s["exact_fail"] += 1
            s["exact_fail_depth_only"] += caught_by(r["reasons"]) == {"depth only"}
            s["recovered"] += changed
        if r["delivered"] and not r["exact"]:
            s["wrong"] += 1
            s["wrong_amber"] += changed
        if changed and full.get((r["fc"], r["barcode"])) == "FAIL":
            s["full_fail_amber"] += 1
    return s


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--runs", type=Path, required=True)
    ap.add_argument("--data", type=Path, required=True, help="plasmid_2025.04 dataset root")
    ap.add_argument("--split", nargs="*", default=[],
                    help="tune=FC,FC test=FC,FC (default: every flow cell in one set)")
    ap.add_argument("--sets", choices=("tune", "test", "all"), default="all",
                    help="which flow cells to score (default: all)")
    ap.add_argument("--rule", choices=("R0", "R1"))
    ap.add_argument("--min-frac", type=float, default=0.4)
    ap.add_argument("--tune", help="fractions to try with --rule R1, e.g. 0.25,0.4,0.5,0.67")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    sets = {}
    for part in a.split:
        name, _, fcs = part.partition("=")
        sets[name] = [f for f in fcs.split(",") if f]
    if not sets:
        sets = {"all": list(FLOW_CELLS)}
    if a.sets != "all":
        if a.sets not in sets:
            ap.error(f"--sets {a.sets} needs --split {a.sets}=...")
        sets = {a.sets: sets[a.sets]}
    fcs = [fc for v in sets.values() for fc in v]
    data = collect(a.runs, a.data, fcs)
    out = a.out or a.runs
    out.mkdir(parents=True, exist_ok=True)
    full = {(fc, bc): r["verdict"] for (t, arm, fc), rows in data.items()
            if t == "full" and arm == "nodesign" for bc, r in rows.items()}
    for (t, arm, fc), rows in data.items():
        for r in rows.values():
            r["fc"] = fc

    # per sample
    cols = ["tier", "arm", "flow_cell", "set", "barcode", "alias", "in_376", "design_md5_odd",
            "delivered", "exact", "verdict", "predicted", "full_depth_verdict", "caught_by",
            "consensus_depth", "ref_variants", "reasons"]
    set_of = {fc: name for name, v in sets.items() for fc in v}
    with open(out / "tiers_per_sample.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for (t, arm, fc), rows in data.items():
            for bc, r in rows.items():
                cats = caught_by(r["reasons"]) if r["verdict"] != "PASS" else set()
                fh.write("\t".join(str(x) for x in (
                    t, arm, fc, set_of[fc], bc, r["alias"], bc not in LEFT_OUT, r["md5_odd"],
                    r["delivered"], r["exact"], r["verdict"],
                    predict(r, a.rule, a.min_frac), full.get((fc, bc), ""),
                    ",".join(sorted(cats)),
                    "" if r["consensus_depth"] is None else f"{r['consensus_depth']:.1f}",
                    r["ref_variants"], r["reasons"])) + "\n")

    # per tier, arm and flow cell, and per set
    scols = ["tier", "arm", "flow_cells"] + list(summarise([]).keys())
    lines = []
    md = ["# Depth tiers", "",
          f"Runs: `{a.runs.name}`; sets: "
          + "; ".join(f"{k} {', '.join(v)}" for k, v in sets.items()) + ".", ""]
    md += ["## Exact sequences and the wrong ones, by verdict", "",
           "| tier | arm | flow cells | exact /384 | exact /376 | no sequence | wrong | "
           "wrong PASS | wrong WARN | wrong FAIL | exact FAIL |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    caught_md = ["## How the wrong ones were caught (WARN or FAIL)", "",
                 "| tier | arm | wrong | " + " | ".join(CATEGORIES) + " |",
                 "|---|---|---|" + "---|" * len(CATEGORIES)]
    for t in tiers_present(a.runs):
        for arm in ARMS:
            groups = [(fc, [fc]) for fc in fcs] + [(name, v) for name, v in sets.items()]
            for label, members in groups:
                rows = [r for fc in members for r in data.get((t, arm, fc), {}).values()]
                if not rows or any((t, arm, fc) not in data for fc in members):
                    continue
                s = summarise(rows)
                lines.append([t, arm, label] + [s[k] for k in scols[3:]])
                if label in sets:
                    md.append(f"| {t} | {arm} | {label} | {s['exact']}/{s['samples']} | "
                              f"{s['exact_376']} | {s['none']} | {s['wrong']} | "
                              f"{s['wrong_PASS']} | {s['wrong_WARN']} | {s['wrong_FAIL']} | "
                              f"{s['exact_FAIL']} |")
                    caught_md.append(f"| {t} | {arm} | {s['wrong']} | "
                                     + " | ".join(str(s[f"caught_{c}"]) for c in CATEGORIES)
                                     + " |")
    with open(out / "tiers_summary.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(scols) + "\n")
        for ln in lines:
            fh.write("\t".join(str(x) for x in ln) + "\n")
    md += [""] + caught_md + [""]

    # the known cases
    md += ["## The four cases of 1.2.0 (wrong in the old tiers, depth reasons only)", "",
           "| flow cell | barcode | tier | arm | exact | verdict | predicted | reasons |",
           "|---|---|---|---|---|---|---|---|"]
    for fc, bc, _old in KNOWN_CASES:
        for t in tiers_present(a.runs):
            for arm in ARMS:
                r = data.get((t, arm, fc), {}).get(bc)
                if r:
                    md.append(f"| {fc} | {bc} | {t} | {arm} | {r['exact']} | {r['verdict']} | "
                              f"{predict(r, a.rule, a.min_frac)} | {r['reasons'][:120]} |")
    md.append("")

    # the rule
    if a.rule:
        fracs = ([float(x) for x in a.tune.split(",")] if a.tune else [a.min_frac])
        md += [f"## Rule {a.rule}" + ("" if a.rule == "R0" else " (design required)"), "",
               "| set | designs | min frac | tier | arm | exact FAIL | of which depth only | "
               "recovered | wrong | wrong amber | full-depth FAIL amber |",
               "|---|---|---|---|---|---|---|---|---|---|---|"]
        for name, members in sets.items():
            for subset in ("all", "odd md5"):
                for frac in (fracs if a.rule == "R1" else [0.0]):
                    tot = dict.fromkeys(("exact_fail", "recovered", "wrong", "wrong_amber",
                                         "full_fail_amber"), 0)
                    for t in tiers_present(a.runs):
                        for arm in ARMS:
                            if a.rule == "R1" and arm == "nodesign":
                                continue           # R1 never applies without a design
                            rows = [r for fc in members
                                    for r in data.get((t, arm, fc), {}).values()
                                    if subset == "all" or r["md5_odd"]]
                            if not rows:
                                continue
                            st = rule_stats(rows, full, a.rule, frac)
                            if t != "full":        # full depth: shown, kept out of the totals
                                for k in tot:
                                    tot[k] += st[k]
                            md.append(f"| {name} | {subset} | {frac:g} | {t} | {arm} | "
                                      f"{st['exact_fail']} | {st['exact_fail_depth_only']} | "
                                      f"{st['recovered']} | {st['wrong']} | {st['wrong_amber']}"
                                      f" | {st['full_fail_amber']} |")
                    bound = (f"{3 / tot['wrong'] * 100:.1f}%" if tot["wrong"] else "n/a")
                    md.append(f"| **{name}** | {subset} | {frac:g} | all | | "
                              f"{tot['exact_fail']} | | **{tot['recovered']}** | {tot['wrong']} | "
                              f"**{tot['wrong_amber']}** (rule of three: under {bound}) | "
                              f"**{tot['full_fail_amber']}** |")
        md.append("")
    (out / "tiers.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"scored {len(data)} runs -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

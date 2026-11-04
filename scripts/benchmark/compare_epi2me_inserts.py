#!/usr/bin/env python3
"""--primers against EPI2ME's own inserts, on one flow cell of plasmid_2025.04.

Two measures, each sample's insert compared base for base:

(a) PlasValidate's primer search run on EPI2ME's own final sequences, against EPI2ME's
    ``<alias>.insert.fasta``: the extraction alone, the assemblies held equal.
(b) PlasValidate's insert from its own delivered sequence (a finished ``auto`` run), against
    EPI2ME's insert. Where they differ, each is also compared with the insert reference (edit
    distance, with edlib), which says whose assembly is off.

No data ships with the repository: the paths are arguments.

    python scripts/benchmark/compare_epi2me_inserts.py --data <plasmid_2025.04 root> \
        --pv-run <auto -o folder> --primers m13_primers.tsv [--flow-cell FBC24981] \
        [--basecalls sup] [--out inserts_vs_epi2me.tsv]
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from validation_engine import inserts as ins  # noqa: E402
from validation_engine.export import _final_fasta  # noqa: E402


def _seq(path: Path) -> str:
    if not path.is_file():
        return ""
    return "".join(l.strip() for l in path.read_text(encoding="utf-8").splitlines()
                   if not l.startswith(">")).upper()


def _edit(a: str, b: str) -> int | None:
    try:
        import edlib
    except ImportError:
        return None
    if not a or not b:
        return None
    return edlib.align(a, b, task="distance")["editDistance"]


def _search(seq: str, pairs) -> tuple[str, list[str]]:
    """(status, inserts) over every pair: the first pair that finds anything."""
    status = ins.NOT_FOUND
    for pair in pairs:
        st, found = ins.find(seq, pair)
        if found:
            return st, [x.seq for x in found]
        status = st
    return status, []


def measure(data: Path, pv_run: Path, primers: Path, flow_cell: str, basecalls: str):
    pairs = ins.read_primers(primers)
    ep = data / "analysis" / "outputs" / "outputs" / basecalls / flow_cell
    refs = data / "analysis" / "inputs" / "references" / "inserts"
    with open(data / "analysis" / "inputs" / "sample_sheet.csv", encoding="utf-8") as fh:
        sheet = list(csv.DictReader(fh))
    rows = []
    for r in sheet:
        alias, bc = r["alias"], r["barcode"]
        e_ins = _seq(ep / f"{alias}.insert.fasta")
        a_status, a_found = _search(_seq(ep / f"{alias}.final.fasta"), pairs)
        fa = _final_fasta(pv_run, bc) or _final_fasta(pv_run / "barcodes" / bc, bc)
        b_status, b_found = _search(_seq(fa) if fa else "", pairs)
        ref = _seq(refs / f"{alias}.insert_reference.fasta")
        row = {"alias": alias, "barcode": bc, "epi2me_insert": len(e_ins) or "",
               "a_status": a_status, "a_identical": "yes" if e_ins and e_ins in a_found else "no",
               "b_status": b_status, "b_identical": "yes" if e_ins and e_ins in b_found else "no",
               "pv_vs_reference": "", "epi2me_vs_reference": ""}
        if row["b_identical"] == "no" and ref:
            pv = min(b_found, key=lambda s: _edit(s, ref) or 0) if b_found else ""
            row["pv_vs_reference"] = _edit(pv, ref) if pv else ""
            row["epi2me_vs_reference"] = _edit(e_ins, ref) if e_ins else ""
        rows.append(row)
    return rows


def summary(rows) -> str:
    with_e = [r for r in rows if r["epi2me_insert"]]
    lines = [f"{len(rows)} samples, {len(with_e)} with an EPI2ME insert"]
    for key, what in (("a", "PV's search on EPI2ME's sequences"),
                      ("b", "PV's own sequences")):
        single = [r for r in with_e if r[f"{key}_status"] == ins.FOUND]
        same = sum(1 for r in single if r[f"{key}_identical"] == "yes")
        more = [r["alias"] for r in with_e if r[f"{key}_status"] == ins.FOUND_MORE]
        lines.append(f"({key}) {what}: {same} of {len(single)} single-site samples identical to "
                     f"EPI2ME's insert; found more than once: {', '.join(more) or 'none'}; "
                     f"{sum(1 for r in with_e if r[f'{key}_identical'] == 'yes')} of "
                     f"{len(with_e)} identical in all")
    for r in with_e:
        if r["b_identical"] == "no":
            lines.append(f"  {r['alias']}: {r['b_status']}; edits to the insert reference: "
                         f"PV {r['pv_vs_reference']}, EPI2ME {r['epi2me_vs_reference']}")
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", type=Path, required=True, help="the plasmid_2025.04 root")
    ap.add_argument("--pv-run", type=Path, required=True, help="a finished auto -o folder")
    ap.add_argument("--primers", type=Path, required=True, help="the primers file (EPI2ME's)")
    ap.add_argument("--flow-cell", default="FBC24981")
    ap.add_argument("--basecalls", default="sup", choices=("sup", "hac"))
    ap.add_argument("--out", type=Path, default=None, help="write the per-sample table here")
    args = ap.parse_args(argv)
    rows = measure(args.data, args.pv_run, args.primers, args.flow_cell, args.basecalls)
    if args.out:
        with open(args.out, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    print(summary(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""A validation against designs: the part shared by the portal's worker and the command line.

The portal validates a finished sample against a reference set (or one design) and bakes a
report of what each difference does; the command line now does the same from a run folder
(``validation-engine validate``). Both use this module, so they rank the designs, judge the
differences, compare with the runner-up design and read the library positions the same way:

* :func:`run_inputs` - a barcode's delivered sequence, read support, run lengths and features
  from a run folder;
* :func:`validate` - the closest design (or the one asked for) and the engine's check
  against it, with the alignment, the runner-up comparison and the library (IUPAC) positions;
* :func:`differences_csv` - the differences as a spreadsheet (the portal's download, and the
  ``consequences.tsv`` an export writes).

Pure Python apart from the alignment (mappy, through reference_match and benchmark).
"""

from __future__ import annotations

import csv
import io
from pathlib import Path

DIFF_COLUMNS = (
    "plasmid_pos", "reference_pos", "kind", "change", "plasmid_bases", "reference_bases",
    "impact", "consequence", "gene", "codon", "reference_codon", "plasmid_codon",
    "reference_aa", "plasmid_aa", "hgvs", "features", "reads_as_here_pct",
    "reads_as_reference_pct", "reads", "what_the_reads_suggest", "where_reads_often_go_wrong",
    "counts")


def _cell(value) -> str:
    """Text a spreadsheet won't run as a formula."""
    text = "" if value is None else str(value)
    return "'" + text if text.startswith(("=", "+", "-", "@")) else text


def differences_csv(diffs: list[dict], delimiter: str = ",") -> str:
    """The differences (reference_verdict's, with what each does) as a table: where, what,
    what it does, the reads."""
    buf = io.StringIO()
    w = csv.writer(buf, delimiter=delimiter, lineterminator="\n")
    w.writerow(DIFF_COLUMNS)
    from .reference_support import table_row
    pct = lambda x: "" if x is None else f"{x * 100:.1f}"           # noqa: E731
    # counts: whether the Validation counts it (1.3.5): "yes", or why not
    why_not = {"read_error": "no: possible read error", "run": "no: run length unresolved"}
    for d in diffs:
        c = d.get("coding") or {}
        w.writerow([
            d.get("plasmid_pos") or "", d.get("ref_pos") or "", d.get("kind", ""),
            _cell(d.get("change")), d.get("plasmid", ""), d.get("design", ""),
            d.get("impact", ""), _cell(d.get("consequence")), _cell(c.get("gene")),
            c.get("codon_no", ""), c.get("codon_ref", ""), c.get("codon_alt", ""),
            c.get("aa_ref", ""), c.get("aa_alt", ""), c.get("hgvs", ""),
            _cell("; ".join(f["name"] for f in d.get("features") or [])),
            pct(d.get("plasmid_share")), pct(d.get("reference_share")), d.get("depth") or "",
            _cell(d.get("reading")), "yes" if d.get("likely_artifact") else "no",
            why_not.get(table_row(d)["doubt"], "yes")])
    return buf.getvalue()


def run_inputs(run_dir: Path, barcode: str) -> dict:
    """``{"seq", "rows", "runs", "features"}`` for *barcode* in a run folder (its own folder,
    or a batch run's): the delivered sequence, the per-base support track, the per-read run
    lengths (read_alignments.ReadRuns: any other stretch is measured from the reads' kept
    alignments) and pLannotate's features, each empty when missing."""
    from .export import _final_fasta
    from .read_alignments import ReadRuns, path_for
    from .reference_support import read_runs
    from .steps.reorient import _longest_seq
    from .steps.variants import load_features

    run_dir = Path(run_dir)
    out = {"seq": "", "rows": None, "runs": {}, "features": []}
    folders = (run_dir, run_dir / "barcodes" / barcode)
    fasta = next((f for f in (_final_fasta(d, barcode) for d in folders) if f is not None), None)
    if fasta is None:
        return out
    out["seq"] = (_longest_seq(fasta) or "").upper()
    # a batch run keeps the delivered sequences together at its top but each barcode's read
    # support in its own folder, so each is looked for in both (the barcode's own first)
    support = next((d / "13_support" for d in reversed(folders)
                    if (d / "13_support" / f"{barcode}.base_support.tsv").is_file()),
                   folders[0] / "13_support")
    # any other stretch measured from the reads' kept alignments, when there are any
    out["runs"] = ReadRuns(path=path_for(support, barcode), seq=out["seq"])
    track = support / f"{barcode}.base_support.tsv"
    if track.is_file():
        with open(track, encoding="utf-8") as fh:
            out["rows"] = list(csv.DictReader(fh, delimiter="\t"))
    for name in ("homopolymers.tsv", "indel_runs.tsv"):
        out["runs"].update(read_runs(support / f"{barcode}.{name}"))
    annotate = next((d / "11_annotate" for d in reversed(folders)
                     if (d / "11_annotate").is_dir() and any((d / "11_annotate").glob(f"{barcode}*"))),
                    None) or next((d / "11_annotate" for d in folders
                                   if (d / "11_annotate").is_dir()), None)
    if annotate is not None:
        out["features"] = load_features(annotate, barcode)
    return out


def _with_design(features, design_feats, design: str, our: str) -> list:
    """*features* (pLannotate's, on the clone) with the design's own lifted onto the clone
    first (design_features), when the design came as GenBank."""
    if not design_feats:
        return list(features or ())
    from .design_features import lift
    return lift(design_feats, design, our) + list(features or ())


def _runner_up(our, ranked, designs, check, features, rows, runs,
               design_features=None) -> dict | None:
    """Against the runner-up design: at the positions where the two designs differ, whose
    version the clone carries (a parent and its mutant, 4 plasmids x 12 clones)."""
    from .reference_validation import reference_verdict
    if not (len(ranked) > 1 and ranked[1].aligned and ranked[1].tier == ranked[0].tier < 2):
        return None
    name = ranked[1].name
    seq, is_insert = designs[name]
    rcheck = reference_verdict(our, seq, support_rows=rows, runs=runs, insert=is_insert,
                               features=_with_design(features, (design_features or {}).get(name),
                                                     seq, our),
                               design_features=(design_features or {}).get(name))
    vs_best = {(d.get("plasmid_pos"), d["kind"]): d for d in check.differences}
    vs_run = {(d.get("plasmid_pos"), d["kind"]): d for d in rcheck.differences}
    sites = []
    for k, d in vs_run.items():
        if k not in vs_best:
            sites.append({"pos": k[0], "kind": k[1], "best": d.get("plasmid", ""),
                          "runner": d.get("design", ""), "clone": "best",
                          "share": d.get("plasmid_share")})
    for k, d in vs_best.items():
        other = vs_run.get(k)
        if other is None:
            sites.append({"pos": k[0], "kind": k[1], "best": d.get("design", ""),
                          "runner": d.get("plasmid", ""), "clone": "runner",
                          "share": d.get("plasmid_share")})
        elif other.get("design") != d.get("design"):
            sites.append({"pos": k[0], "kind": k[1], "best": d.get("design", ""),
                          "runner": other.get("design", ""), "clone": "neither",
                          "share": d.get("plasmid_share")})
    sites.sort(key=lambda x: x["pos"] or 0)
    return {"name": name, "sites": sites[:60], "n_sites": len(sites),
            "tied": (ranked[1].differences == ranked[0].differences),
            "clone_best": sum(1 for x in sites if x["clone"] == "best"),
            "clone_runner": sum(1 for x in sites if x["clone"] == "runner"),
            "clone_neither": sum(1 for x in sites if x["clone"] == "neither")}


def _iupac(full_detail: dict, our: str, features, rows) -> list[dict]:
    """What the library (IUPAC) positions became, with the reads behind each base."""
    from .consequence import iupac_picks
    picks = iupac_picks(full_detail.get("msa"), our, features)
    if rows and len(rows) == len(our):
        for pk in picks:
            shares = []
            for j, b in enumerate(pk["bases"]):
                row = rows[(pk["plasmid_pos"] - 1 + j) % len(rows)] if not (
                    full_detail.get("msa") or {}).get("minus") else None
                try:
                    depth = int(row.get("depth") or 0) if row else 0
                    shares.append(int(row.get(b) or 0) / depth if depth else None)
                except (TypeError, ValueError):
                    shares.append(None)
            known = [x for x in shares if x is not None]
            pk["share"] = min(known) if known else None
    return picks


def candidates(ranked, name=lambda c: c.name) -> list[dict]:
    """Every design's score for the report, closest first."""
    return [{
        "name": name(c), "length": c.length,
        "kind": ("does not align" if c.tier == 2 else "insert" if c.insert else "whole design"),
        "differences": c.differences if c.tier < 2 else None,
        "identity": round(c.identity * 100, 3) if c.aligned else None,
        "ref_covered": round(c.ref_covered * 100, 1) if c.aligned else None,
        "chosen": i == 0,
        "more": ((c.differences - ranked[0].differences)
                 if c.tier == ranked[0].tier < 2 else None),
    } for i, c in enumerate(ranked)]


def validate(our: str, designs: dict, *, features=(), rows=None, runs=None,
             prefer: str | None = None, design_features: dict | None = None) -> dict:
    """*our* (the delivered plasmid) checked against *designs* ({name: (sequence,
    is_insert)}): ``ranked`` (every design scored, closest first; on a tie *prefer*, the one
    the run itself chose, goes first), ``best`` (its name), ``check`` (reference_verdict's,
    with what each difference does), ``full_detail`` (the alignment, for the base-for-base
    view), ``runner`` and ``iupac``, and ``design_features`` (the chosen design's own
    features on the clone, from *design_features*: {name: features on the design}, for a
    design given as GenBank; they come first in saying what a difference does). Raises
    ValueError when no design has a sequence."""
    from .benchmark import compare_detail
    from .reference_match import _key, rank
    from .reference_validation import reference_verdict

    our = our.upper()
    designs = {k: (s.upper(), bool(i)) for k, (s, i) in designs.items() if s}
    if not designs:
        raise ValueError("no readable reference sequences")
    ranked = rank(our, [(k, s) for k, (s, _i) in designs.items()],
                  inserts=[k for k, (_s, i) in designs.items() if i])
    if len(ranked) > 1 and prefer:
        top = _key(ranked[0])[:4]
        pick = next((c for c in ranked if _key(c)[:4] == top and c.name == prefer), None)
        if pick is not None and pick is not ranked[0]:
            ranked.remove(pick)
            ranked.insert(0, pick)
    best = ranked[0].name
    seq, is_insert = designs[best]
    full_detail = compare_detail(our, seq, want_msa=True)
    best_feats = _with_design(features, (design_features or {}).get(best), seq, our)
    check = reference_verdict(our, seq, features=best_feats, support_rows=rows,
                              runs=runs or {}, insert=is_insert,
                              design_features=(design_features or {}).get(best))
    lifted = [f for f in best_feats if len(f) > 6 and str(f[6]).startswith("design")]
    return {"ranked": ranked, "best": best, "check": check, "full_detail": full_detail,
            "runner": _runner_up(our, ranked, designs, check, list(features or ()), rows,
                                 runs or {}, design_features),
            "iupac": _iupac(full_detail, our, best_feats, rows),
            "design_features": lifted}


def consequences_tsv(run_dir: Path, barcode: str) -> str | None:
    """What each difference from the design the barcode was checked against does (the
    codon, amino acid, HGVS and the reads, as the validation report lists them), as a
    tab-separated table; None without a design or without differences."""
    from .reference_match import REFERENCE_SUFFIX, read_match
    from .reference_validation import reference_verdict
    from .steps.reorient import _longest_seq

    run_dir = Path(run_dir)
    for folder in (run_dir, run_dir / "barcodes" / barcode):
        design = folder / "10a_reference" / f"{barcode}.{REFERENCE_SUFFIX}"
        if design.is_file():
            break
    else:
        return None
    match = read_match(design.parent, barcode) or {}
    inp = run_inputs(run_dir, barcode)
    seq = (_longest_seq(design) or "").upper()
    if not inp["seq"] or not seq:
        return None
    # the design's own features, as the run's check used them (design_features.save_used)
    from .design_features import lift, load_used
    dfeats = load_used(run_dir, barcode)
    check = reference_verdict(inp["seq"], seq,
                              features=lift(dfeats, seq, inp["seq"]) + list(inp["features"]),
                              support_rows=inp["rows"], runs=inp["runs"],
                              insert=bool(match.get("insert")), design_features=dfeats)
    return differences_csv(check.differences, "\t") if check.differences else None

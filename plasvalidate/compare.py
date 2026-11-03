"""Two clones of a run side by side (#25): are they the same, and if not, where do they differ?

On the run page, ticking two finished samples offers Compare. One sample (A) is the frame of
reference: the one with the better verdict (PASS, then WARN, then FAIL), then the lower
barcode; the page's Swap turns them round. Its delivered sequence stands where a design
stands in the design check (validation_engine.reference_validation.reference_verdict, the
same comparison, circular-aware and on either strand), and the other's (B) is compared with
it. So each difference is "B relative to A": its position on A and on B, the change, what it
does (the codon and amino-acid change, a frameshift, what a long deletion removes), the
feature it falls in (the design's own first, as the run named it, then B's annotation), and
the reads behind it in each sample (a substitution from each sample's per-base support; a
run's length from B's measured runs; other insertions and deletions not measured, as the
reads are not kept after the run, #7).

Nothing here changes a sequence or a verdict. The result is kept as JSON in A's
deliverables (``compare/<B sample id>.json``), keyed on both samples' jobs, so reopening is
instant, a re-run of either is noticed, and it goes when the run's results do.
"""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path

from . import models
from . import references as references_mod

log = logging.getLogger(__name__)

CACHE_VERSION = 1
# Below this share of B aligning to A they are different plasmids: no list of differences.
SAME_PLASMID_MIN = 0.5
_ORDER = {"PASS": 0, "WARN": 1, "FAIL": 2}
_COMP = str.maketrans("ACGTN", "TGCAN")


class NotComparable(ValueError):
    """A sample that can't be compared, with why, in words for the page."""


def _name(s: models.Sample) -> str:
    return s.alias or s.barcode


def order(a: models.Sample, b: models.Sample) -> tuple[models.Sample, models.Sample]:
    """(A, B): the better verdict first, then the lower barcode."""
    def key(s):
        return (_ORDER.get((s.job.verdict if s.job else "") or "", 3), s.barcode, s.id)
    return (a, b) if key(a) <= key(b) else (b, a)


def _check(s: models.Sample) -> Path:
    """The sample's delivered sequence, or NotComparable."""
    if s.role == models.ROLE_NEGATIVE:
        raise NotComparable(f"{_name(s)} is a blank well: it has no plasmid of its own")
    if s.job is None or s.job.status != models.JOB_DONE:
        raise NotComparable(f"{_name(s)} hasn't finished")
    asm = references_mod.assembly_path(s)
    if asm is None or not references_mod.load_seq(asm):
        raise NotComparable(f"{_name(s)} has no delivered sequence (it didn't assemble)")
    return asm


def _design(s: models.Sample, asm: Path) -> tuple[str, str, list]:
    """(name, sequence, features in its own positions) of the design the run checked the
    sample against, each empty without one."""
    rr = {}
    if s.job is not None and s.job.reference_result:
        try:
            rr = json.loads(s.job.reference_result) or {}
        except ValueError:
            rr = {}
    name = rr.get("name") or ""
    seq, feats = "", []
    if name:
        for f in sorted(asm.parent.glob("*.design.fasta")):
            seq = references_mod.load_seq(f).upper()
            break
        from validation_engine.design_features import read_used
        feats = read_used(asm.parent / "support" / f"{s.barcode}.design_features.json") or []
    return name, seq, feats


def _inputs(s: models.Sample) -> dict:
    from . import jobs
    from validation_engine.design_features import lift
    asm = _check(s)
    seq = references_mod.load_seq(asm).upper()
    rows, runs, features = jobs._support_for(s, asm)
    dname, dseq, dfeats = _design(s, asm)
    lifted = lift(dfeats, dseq, seq) if (dfeats and dseq) else []
    # a feature the design and the clone's annotation both name: the design's, once
    named = {(f[0], f[1]) for f in lifted}
    own = [f for f in features or () if (f[0], f[1]) not in named]
    return {"sample": s, "seq": seq, "rows": rows, "runs": runs,
            "features": lifted + own, "design": dname}


def _share(rows, pos: int, base: str) -> float | None:
    """The share of a sample's reads with *base* at *pos* (1-based) of its own sequence."""
    if not rows or not pos or not 0 < pos <= len(rows):
        return None
    row = rows[pos - 1]
    try:
        depth = int(float(row.get("depth") or 0))
        n = int(float(row.get(base) or 0))
    except (TypeError, ValueError):
        return None
    return n / depth if depth else None


def _key(a: models.Sample, b: models.Sample) -> str:
    return "|".join(str(x) for x in (CACHE_VERSION, a.job.id, a.job.finished_at, b.job.id,
                                     b.job.finished_at))


def _cache_path(a: models.Sample, b: models.Sample) -> Path | None:
    if a.job is None or not a.job.deliverables_path:
        return None
    return Path(a.job.deliverables_path) / "compare" / f"{b.id}.json"


def compare(a: models.Sample, b: models.Sample) -> dict:
    """B compared with A (see the module docstring): JSON-ready. Raises NotComparable."""
    path = _cache_path(a, b)
    if path is not None:
        try:
            kept = json.loads(path.read_text(encoding="utf-8"))
            if kept.get("key") == _key(a, b):
                return kept
        except (OSError, ValueError):
            pass
    out = _compare(a, b)
    out["key"] = _key(a, b)
    if path is not None:
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(out), encoding="utf-8")
            tmp.replace(path)
        except OSError as exc:
            log.warning("comparison of %s and %s not kept: %s", a.id, b.id, exc)
    return out


def _compare(a: models.Sample, b: models.Sample) -> dict:
    from validation_engine.reference_support import briefs
    from validation_engine.reference_validation import reference_verdict
    ia, ib = _inputs(a), _inputs(b)
    na, nb = _name(a), _name(b)
    # A stands where a design stands: never a region check, both are whole plasmids
    check = reference_verdict(ib["seq"], ia["seq"], features=ib["features"],
                              support_rows=ib["rows"], runs=ib["runs"])
    aligned = check.status in ("ok", "identical", "partial", "low_coverage")
    covered = check.plasmid_covered or 0.0
    same_plasmid = aligned and covered >= SAME_PLASMID_MIN
    diffs = []
    minus = _minus(ib["seq"], ia["seq"]) if same_plasmid and check.differences else False
    for i, d in enumerate(check.differences if same_plasmid else [], 1):
        pa = d.get("ref_pos")
        # the changed bases as A reads them (B may run the other way round)
        a_bases, b_bases = (_rc(d.get("design") or ""), _rc(d.get("plasmid") or "")) if minus \
            else (d.get("design") or "", d.get("plasmid") or "")
        a_base = a_bases if d["kind"] == "SNP" else ""
        coding = d.get("coding") or {}
        diffs.append({
            "n": i, "kind": d["kind"], "pos_a": pa, "pos_b": d.get("plasmid_pos"),
            "a": a_bases, "b": b_bases,
            "change": _change(d["kind"], a_bases, b_bases, na, nb),
            "where": ", ".join(f["name"] for f in d.get("features") or []) or "-",
            "effect": d.get("consequence") or "",
            "impact": d.get("impact") or "",
            "hgvs": coding.get("hgvs") or "",
            "a_share": (_share(ia["rows"], pa, a_base) if a_base else None),
            "a_share_other": (_share(ia["rows"], pa, b_bases) if a_base else None),
            "b_share": d.get("plasmid_share"), "b_share_other": d.get("reference_share"),
            "read_error": bool(d.get("likely_artifact")),
        })
    words = briefs(check.differences) if same_plasmid else []
    la, lb = len(ia["seq"]), len(ib["seq"])
    if not same_plasmid:
        summary = (f"{na} and {nb} are different plasmids: "
                   + (f"only {covered * 100:.0f}% of {nb} aligns to {na}." if aligned
                      else f"{nb} doesn't align to {na}."))
    elif not diffs and la == lb:
        summary = f"{na} and {nb} are identical ({la:,} bp)."
    elif not diffs:
        summary = (f"{na} and {nb} hold the same sequence over the stretch compared, but differ "
                   f"in length ({la:,} and {lb:,} bp).")
    else:
        n = len(diffs)
        summary = (f"{na} and {nb} differ at {n} position{'' if n == 1 else 's'} "
                   f"({check.identity:.2f}% identical): " + "; ".join(words) + ".")
    context = []
    da, db = ia["design"], ib["design"]
    if da and da == db:
        context.append(f"Both were checked against {da}, so {na}'s positions are the design's, "
                       f"give or take its own differences from it.")
    elif da or db:
        context.append(f"They were checked against different designs: {da or 'none'} and "
                       f"{db or 'none'}.")
    for s in (a, b):
        if s.job and s.job.verdict_reason and s.job.verdict != "PASS":
            context.append(f"{_name(s)}: {s.job.verdict}, {s.job.verdict_reason.split('; ')[0]}.")
    if any(d["kind"] != "SNP" and d["b_share"] is None for d in diffs):
        context.append("The reads behind an insertion or deletion outside a homopolymer aren't "
                       "measured here: each sample's reads are not kept after its run.")
    return {
        "a": _card(a, ia), "b": _card(b, ib), "summary": summary, "context": context,
        "same_plasmid": same_plasmid, "identity": check.identity if aligned else None,
        "covered": covered, "differences": diffs,
        "map_a": _map(ia["seq"], ia["features"], [(d["n"], d["pos_a"]) for d in diffs]),
        "map_b": _map(ib["seq"], ib["features"], [(d["n"], d["pos_b"]) for d in diffs]),
    }


def _rc(seq: str) -> str:
    return seq.upper().translate(_COMP)[::-1]


def _minus(b_seq: str, a_seq: str) -> bool:
    """B reads A's other strand."""
    from validation_engine.benchmark import compare_detail
    msa = compare_detail(b_seq, a_seq, want_msa=True).get("msa") or {}
    return bool(msa.get("minus"))


def _change(kind: str, a_bases: str, b_bases: str, na: str, nb: str) -> str:
    """The change in words, its bases as A reads them."""
    if kind == "SNP":
        return f"{a_bases or '?'} in {na}, {b_bases or '?'} in {nb}"
    bases = b_bases if kind == "INS" else a_bases
    shown = f" ({bases})" if len(bases) <= 20 else ""
    if kind == "INS":
        return f"{len(bases):,} base{'' if len(bases) == 1 else 's'}{shown} in {nb}, not in {na}"
    return f"{len(bases):,} base{'' if len(bases) == 1 else 's'}{shown} in {na}, not in {nb}"


def _card(s: models.Sample, inp: dict) -> dict:
    j = s.job
    return {"id": s.id, "name": _name(s), "barcode": s.barcode, "verdict": j.verdict or "",
            "length": len(inp["seq"]), "design": inp["design"],
            "report": f"/r/{s.public_id}" if s.public_id else f"/samples/{s.id}/report"}


# -- the maps: a circle per plasmid, its features as arcs and each difference as a tick ----

_COLOURS = (("cds", "#0B6E64"), ("promoter", "#B7791F"), ("rep_origin", "#6B46C1"),
            ("origin", "#6B46C1"), ("terminator", "#9B2C2C"))


def _colour(ftype: str) -> str:
    t = (ftype or "").lower()
    return next((c for k, c in _COLOURS if k in t), "#7C8A87")


def _map(seq: str, features, marks) -> dict:
    """What the page draws: the length, each feature's arc (start and end as fractions of
    the circle, its colour and name) and each difference's place."""
    n = len(seq) or 1
    arcs, seen = [], set()
    for f in features or ():
        name, ftype, start, end = f[:4]
        key = (name, start, end)
        if key in seen:
            continue
        seen.add(key)
        span = (end - start + 1) if start <= end else (n - start + 1 + end)
        arcs.append({"name": name, "colour": _colour(ftype), "start": (start - 1) / n,
                     "span": span / n, "label": span / n >= 0.02})
    arcs.sort(key=lambda x: -x["span"])
    return {"length": len(seq), "arcs": arcs[:40],
            "marks": [{"n": i, "at": (p - 1) / n} for i, p in marks if p]}


def svg(m: dict, title: str) -> str:
    """One map as inline SVG (escaped here: names come from annotations and aliases)."""
    from html import escape
    cx = cy = 150
    r = 98

    def pt(frac, rad):
        a = 2 * math.pi * frac - math.pi / 2
        return cx + rad * math.cos(a), cy + rad * math.sin(a)

    parts = [f'<svg class="cmpmap" viewBox="0 0 300 300" role="img" aria-label="{escape(title)}">',
             f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="#DBE6E3" stroke-width="10"/>']
    for a in m["arcs"]:
        span = min(a["span"], 0.9999)
        x1, y1 = pt(a["start"], r)
        x2, y2 = pt(a["start"] + span, r)
        large = 1 if span > 0.5 else 0
        parts.append(f'<path d="M{x1:.1f},{y1:.1f} A{r},{r} 0 {large} 1 {x2:.1f},{y2:.1f}" '
                     f'fill="none" stroke="{a["colour"]}" stroke-width="10" opacity=".85">'
                     f'<title>{escape(a["name"])}</title></path>')
        if a["label"]:
            lx, ly = pt(a["start"] + span / 2, r + 22)
            anchor = "start" if lx > cx + 4 else ("end" if lx < cx - 4 else "middle")
            parts.append(f'<text x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anchor}" '
                         f'class="cmplbl">{escape(a["name"][:18])}</text>')
    for mk in m["marks"]:
        x1, y1 = pt(mk["at"], r - 16)
        x2, y2 = pt(mk["at"], r + 8)
        tx, ty = pt(mk["at"], r - 28)
        parts.append(f'<g class="cmpmark" data-d="{mk["n"]}"><line x1="{x1:.1f}" y1="{y1:.1f}" '
                     f'x2="{x2:.1f}" y2="{y2:.1f}"/><text x="{tx:.1f}" y="{ty + 3:.1f}" '
                     f'text-anchor="middle">{mk["n"]}</text></g>')
    parts.append(f'<text x="{cx}" y="{cy - 4}" text-anchor="middle" class="cmpname">{escape(title[:24])}</text>')
    parts.append(f'<text x="{cx}" y="{cy + 14}" text-anchor="middle" class="cmplen">{m["length"]:,} bp</text>')
    parts.append("</svg>")
    return "".join(parts)


def tsv(result: dict) -> str:
    """The differences as a tab-separated table."""
    a, b = result["a"]["name"], result["b"]["name"]
    cols = ["n", f"position_in_{a}", f"position_in_{b}", "kind", f"in_{a}", f"in_{b}", "change",
            "where", "what_it_does", f"reads_{a}_own_base", f"reads_{b}_own_base"]

    from .services import _sheet_safe

    def cell(x):
        if x is None:
            return ""
        if isinstance(x, float):
            return f"{x * 100:.1f}%"
        # an alias or a feature name is text someone typed: never a formula
        return _sheet_safe(str(x).replace("\t", " ").replace("\n", " "))
    lines = ["\t".join(cell(c) for c in cols)]
    for d in result["differences"]:
        lines.append("\t".join(cell(x) for x in (
            d["n"], d["pos_a"], d["pos_b"], d["kind"], d["a"], d["b"], d["change"],
            "" if d["where"] == "-" else d["where"], d["effect"], d["a_share"], d["b_share"])))
    return "\n".join(lines) + "\n"

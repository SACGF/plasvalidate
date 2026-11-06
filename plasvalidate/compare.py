"""Two clones of a run side by side (#25): are they the same, and if not, where do they differ?

On the run page, ticking two finished samples offers Compare. One sample (A) is the frame of
reference: the one with the better verdict (PASS, then WARN, then FAIL), then the lower
barcode; the page's Swap turns them round. Its delivered sequence stands where a design
stands in the design check (validation_engine.reference_validation.reference_verdict, the
same comparison, circular-aware and on either strand), and the other's (B) is compared with
it. So each difference is "B relative to A": its position on A and on B, the change, what it
does (the codon and amino-acid change, a frameshift, what a long deletion removes), the
feature it falls in (the design's own first, as the run named it, then B's annotation), and
the reads behind it in each sample (a substitution from each sample's per-base support; an
insertion or deletion from its stretch's length in each read, as the run measured it or from
the sample's kept read alignments, #7; not measured for a sample run before those were kept).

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

CACHE_VERSION = 5          # 5: insertions and deletions measured from kept alignments (#7)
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


def _overlap(f, g, n: int) -> float:
    """The share of the shorter of two features (on one plasmid of length *n*) they share."""
    def span(x):
        s, e = x[2], x[3]
        return set(range(s, e + 1)) if s <= e else set(range(s, n + 1)) | set(range(1, e + 1))
    a, b = span(f), span(g)
    return len(a & b) / max(1, min(len(a), len(b)))


def _inputs(s: models.Sample) -> dict:
    from . import jobs
    from validation_engine.design_features import lift
    asm = _check(s)
    seq = references_mod.load_seq(asm).upper()
    rows, runs, features = jobs._support_for(s, asm)
    dname, dseq, dfeats = _design(s, asm)
    lifted = lift(dfeats, dseq, seq) if (dfeats and dseq) else []
    # a feature the design and the clone's annotation both have (by name, or in the same
    # place under another name, "Amp(R)" and "AmpR"): the design's, once
    n = len(seq) or 1
    own = [f for f in features or ()
           if not any((f[0], f[1]) == (g[0], g[1]) or (f[1] == g[1] and _overlap(f, g, n) >= 0.8)
                      for g in lifted)]
    return {"sample": s, "seq": seq, "rows": rows, "runs": runs,
            "features": lifted + own, "design": dname}


def _key(a: models.Sample, b: models.Sample) -> str:
    # both jobs (a re-run), both names (an alias edited since) and the design features each
    # check used (a design annotated since)
    def used(s):
        p = (Path(s.job.deliverables_path) / "support" / f"{s.barcode}.design_features.json"
             if s.job.deliverables_path else None)
        try:
            return int(p.stat().st_mtime) if p else 0
        except OSError:
            return 0
    return "|".join(str(x) for x in (CACHE_VERSION, a.job.id, a.job.finished_at, b.job.id,
                                     b.job.finished_at, _name(a), _name(b), used(a), used(b)))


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


_ALIGNED = ("ok", "identical", "partial", "low_coverage", "region")
# Read in the other direction (A against B), a change B has over A is the opposite one
_OPPOSITE = {"SNP": "SNP", "INS": "DEL", "DEL": "INS"}
SUMMARY_MAX = 3


def _pct_floor(x: float) -> str:
    """A percentage rounded down: one difference in 25 kb is "99.99%", never "100.00%"."""
    return f"{math.floor(x * 100) / 100:.2f}%"


def _a_side(ia: dict, ib: dict) -> dict:
    """A's own reads at each difference: B read where a design stands and A as the clone, so
    A's support track and measured runs give A's shares, keyed by (kind as B has it, A's
    position)."""
    from validation_engine.reference_validation import reference_verdict
    back = reference_verdict(ia["seq"], ib["seq"], support_rows=ia["rows"], runs=ia["runs"])
    out = {}
    for d in back.differences:
        if d.get("plasmid_pos"):
            out[(_OPPOSITE[d["kind"]], d["plasmid_pos"])] = d
    return out


def _find(side: dict, kind: str, pos: int | None, size: int = 1):
    """The other direction's difference at *pos*, the nearest: an indel's anchor can sit a
    base or two apart either way, or the *size* of the change when B runs the other way
    round (read from A, it is placed from its other end)."""
    if not pos:
        return None
    for k in range(max(2, size + 1) + 1):
        for hit in (side.get((kind, pos + k)), side.get((kind, pos - k))):
            if hit is not None:
                return hit
    return None


def _compare(a: models.Sample, b: models.Sample) -> dict:
    from validation_engine.reference_support import briefs
    from validation_engine.reference_validation import reference_verdict
    ia, ib = _inputs(a), _inputs(b)
    na, nb = _name(a), _name(b)
    la, lb = len(ia["seq"]), len(ib["seq"])
    # A stands where a design stands; its features (A's positions) name what a long
    # deletion takes out of it
    check = reference_verdict(ib["seq"], ia["seq"], features=ib["features"],
                              support_rows=ib["rows"], runs=ib["runs"],
                              design_features=ia["features"])
    aligned = check.status in _ALIGNED
    of_b = check.plasmid_covered or 0.0       # the share of B that A covers
    of_a = check.ref_covered or 0.0           # the share of A that B covers
    # the same plasmid both ways round, so Swap gives the same answer
    same_plasmid = aligned and min(of_a, of_b) >= SAME_PLASMID_MIN
    side = _a_side(ia, ib) if same_plasmid and check.differences else {}
    diffs, for_words = [], []
    for i, d in enumerate(check.differences if same_plasmid else [], 1):
        pa = d.get("ref_pos")
        # the changed bases as A reads them: a substitution's are on B's strand (B may run
        # the other way round), an insertion's or deletion's already on A's
        if d["kind"] == "SNP":
            a_bases = ia["seq"][pa - 1] if pa and pa <= la else (d.get("design") or "")
            b_bases = (d.get("plasmid") or "") if d.get("design") == a_bases else \
                (d.get("plasmid") or "").translate(_COMP)
        else:
            a_bases, b_bases = d.get("design") or "", d.get("plasmid") or ""
        back = _find(side, d["kind"], pa, max(len(a_bases), len(b_bases)))
        coding = d.get("coding") or {}
        effect = (d.get("consequence") or "").replace(" from the design", f" from {na}")
        diffs.append({
            "n": i, "kind": d["kind"], "pos_a": pa, "pos_b": d.get("plasmid_pos"),
            "a": a_bases, "b": b_bases,
            "change": _change(d["kind"], a_bases, b_bases, na, nb),
            "where": ", ".join(f["name"] for f in d.get("features") or []) or "-",
            "effect": effect,
            "impact": d.get("impact") or "",
            "hgvs": coding.get("hgvs") or "",
            "a_share": back.get("plasmid_share") if back else None,
            "a_share_other": back.get("reference_share") if back else None,
            "a_depth": back.get("depth") if back else None,
            "b_share": d.get("plasmid_share"), "b_share_other": d.get("reference_share"),
            "b_depth": d.get("depth"),
            "read_error": bool(d.get("likely_artifact")),
        })
        # primers either side on B and the enzymes telling B from A (#14); never lose the
        # difference to them
        try:
            from validation_engine import confirm
            diffs[-1]["confirm"] = (confirm.for_compare(ia["seq"], ib["seq"], diffs[-1], na, nb)
                                    if i <= confirm.MAX_DIFFERENCES else None)
        except Exception:
            log.warning("confirmation aids not worked out", exc_info=True)
            diffs[-1]["confirm"] = None
        # in the summary, as the table gives it: A's position, A's strand
        for_words.append({**d, "plasmid_pos": pa, "design": a_bases, "plasmid": b_bases})
    words = briefs(for_words)
    unmatched_a = round((1 - of_a) * la) if same_plasmid else 0
    unmatched_b = round((1 - of_b) * lb) if same_plasmid else 0
    if not same_plasmid:
        less = na if of_a < of_b else nb          # the one the other covers least of
        summary = (f"{na} ({la:,} bp) and {nb} ({lb:,} bp) are different plasmids: "
                   + (f"only {min(of_a, of_b) * 100:.0f}% of {less} matches the other."
                      if aligned else "they don't align."))
    elif not diffs and not (unmatched_a > 10 or unmatched_b > 10):
        summary = (f"{na} and {nb} are identical ({la:,} bp)." if la == lb else
                   f"{na} and {nb} hold the same sequence, but differ in length ({la:,} and "
                   f"{lb:,} bp).")
    else:
        n = len(diffs)
        shown = words[:SUMMARY_MAX]
        more = f" and {n - SUMMARY_MAX} more" if n > SUMMARY_MAX else ""
        summary = (f"{na} and {nb} differ at {n} position{'' if n == 1 else 's'} "
                   f"({_pct_floor(check.identity or 0)} identical)"
                   + (": " + "; ".join(shown) + more + "." if shown else "."))
    context = []
    if unmatched_a > 10 or unmatched_b > 10:
        context.append("Part of one has no match in the other: "
                       + " and ".join(x for x in (
                           f"{unmatched_a:,} bp of {na}" if unmatched_a > 10 else "",
                           f"{unmatched_b:,} bp of {nb}" if unmatched_b > 10 else "") if x)
                       + ". Only the stretch they share is compared base by base.")
    da, db = ia["design"], ib["design"]
    if da and da == db:
        matches = [_name(s) for s in (a, b) if _design_matches(s)]
        context.append(f"Both were checked against {da}" + (
            f"; {' and '.join(matches)} {'match' if len(matches) > 1 else 'matches'} it." if matches
            else "; neither matches it exactly."))
    elif da and db:
        context.append(f"They were checked against different designs: {_name(a)} against {da}, "
                       f"{_name(b)} against {db}.")
    elif da or db:
        context.append(f"Only {_name(a) if da else _name(b)} was checked against a design "
                       f"({da or db}).")
    for s in (a, b):
        if s.job and s.job.verdict_reason and s.job.verdict != "PASS":
            context.append(f"{_name(s)}: {s.job.verdict}, {s.job.verdict_reason.split('; ')[0]}.")
    older = [_name(s) for s, inp in ((a, ia), (b, ib))
             if not getattr(inp["runs"], "has_alignments", False)]
    if older and any(d["kind"] != "SNP" and (d["b_share"] is None or d["a_share"] is None)
                     for d in diffs):
        context.append("The reads behind an insertion or deletion outside a homopolymer "
                       f"aren't measured for {' or '.join(older)}: "
                       + ("its reads' alignment wasn't kept when it ran." if len(older) == 1
                          else "their reads' alignments weren't kept when they ran."))
    return {
        "a": _card(a, ia), "b": _card(b, ib), "summary": summary, "context": context,
        "same_plasmid": same_plasmid,
        "identity": check.identity if aligned else None, "covered": min(of_a, of_b),
        "differences": diffs,
        "map_a": _map(ia["seq"], ia["features"], [(d["n"], d["pos_a"]) for d in diffs]),
        "map_b": _map(ib["seq"], ib["features"], [(d["n"], d["pos_b"]) for d in diffs]),
    }


def _design_matches(s: models.Sample) -> bool:
    try:
        rr = json.loads(s.job.reference_result or "{}") or {}
    except ValueError:
        return False
    return bool(rr.get("aligned")) and rr.get("n_differences") == 0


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

# feature colours, with the legend's words (the last for any other type)
_COLOURS = (("cds", "#0B6E64", "coding sequence"), ("promoter", "#B7791F", "promoter"),
            ("rep_origin", "#6B46C1", "origin"), ("origin", "#6B46C1", "origin"),
            ("terminator", "#9B2C2C", "terminator"))
_OTHER = ("#7C8A87", "other feature")
# Marks closer than this share of the plasmid are drawn as one ("3-5"), and labels stand at
# least this far apart (SVG units) down each side.
_GROUP_FRAC = 0.01
_LABEL_GAP = 10


def _colour(ftype: str) -> tuple[str, str]:
    t = (ftype or "").lower()
    return next(((c, w) for k, c, w in _COLOURS if k in t), _OTHER)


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
        colour, kind = _colour(ftype)
        arcs.append({"name": name, "colour": colour, "kind": kind, "start": (start - 1) / n,
                     "span": span / n, "label": span / n >= 0.02})
    arcs.sort(key=lambda x: -x["span"])
    return {"length": len(seq), "arcs": arcs[:40],
            "marks": [{"n": i, "at": (p - 1) / n} for i, p in marks if p]}


def _mark_groups(marks: list) -> list:
    """Marks closer together than _GROUP_FRAC, as one each: ``[(at, [n, ...])]``."""
    groups: list = []
    for mk in sorted(marks, key=lambda x: x["at"]):
        if groups and mk["at"] - groups[-1][0][-1] < _GROUP_FRAC:
            groups[-1][0].append(mk["at"])
            groups[-1][1].append(mk["n"])
        else:
            groups.append(([mk["at"]], [mk["n"]]))
    return [(sum(ats) / len(ats), sorted(ns)) for ats, ns in groups]


def _numbers(ns: list) -> str:
    """"3", "3-5" for a run, else "3, 7"."""
    if len(ns) == 1:
        return str(ns[0])
    if ns == list(range(ns[0], ns[-1] + 1)):
        return f"{ns[0]}-{ns[-1]}"
    return ", ".join(str(x) for x in ns)


def _spread(items: list, lo: float, hi: float) -> None:
    """Move labels (dicts with "y") down one side apart, at least _LABEL_GAP, within lo..hi."""
    items.sort(key=lambda x: x["y"])
    for i in range(1, len(items)):
        items[i]["y"] = max(items[i]["y"], items[i - 1]["y"] + _LABEL_GAP)
    over = (items[-1]["y"] - hi) if items else 0
    if over > 0:                                  # ran off the bottom: push them back up
        items[-1]["y"] -= over
        for i in range(len(items) - 2, -1, -1):
            items[i]["y"] = min(items[i]["y"], items[i + 1]["y"] - _LABEL_GAP)
    for it in items:
        it["y"] = max(it["y"], lo)


def legend(*maps) -> list:
    """The feature colours the maps use, in the legend's words: ``[(colour, words)]``."""
    out, seen = [], set()
    order = [w for _, _, w in _COLOURS] + [_OTHER[1]]
    for m in maps:
        for a in m["arcs"]:
            kind = a.get("kind") or _OTHER[1]
            if kind not in seen:
                seen.add(kind)
                out.append((a["colour"], kind))
    return sorted(out, key=lambda x: order.index(x[1]) if x[1] in order else len(order))


def svg(m: dict, title: str) -> str:
    """One map as inline SVG (escaped here: names come from annotations and aliases). Labels
    are moved apart down each side with a leader line to their arc; marks closer than 1% of
    the plasmid are drawn as one; each mark is a link to its row of the table (#40)."""
    from html import escape
    cx = cy = 150
    r = 98

    def pt(frac, rad):
        a = 2 * math.pi * frac - math.pi / 2
        return cx + rad * math.cos(a), cy + rad * math.sin(a)

    # room either side for the labels (one at the circle's edge ran out of a 300-wide box)
    nm = len(m["marks"])
    marked = (f"; {nm} difference{'' if nm == 1 else 's'} marked, numbered as in the table"
              if nm else "")
    parts = [f'<svg class="cmpmap" viewBox="-50 0 400 300" role="group" '
             f'aria-label="Map of {escape(title)}, {m["length"]:,} bp{marked}">',
             f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="#DBE6E3" stroke-width="10"/>']
    left, right = [], []
    for a in m["arcs"]:
        span = min(a["span"], 0.9999)
        x1, y1 = pt(a["start"], r)
        x2, y2 = pt(a["start"] + span, r)
        large = 1 if span > 0.5 else 0
        parts.append(f'<path d="M{x1:.1f},{y1:.1f} A{r},{r} 0 {large} 1 {x2:.1f},{y2:.1f}" '
                     f'fill="none" stroke="{a["colour"]}" stroke-width="10" opacity=".85">'
                     f'<title>{escape(a["name"])}</title></path>')
        if a["label"]:
            mid = a["start"] + span / 2
            ex, ey = pt(mid, r + 6)
            bx, by = pt(mid, r + 16)
            item = {"name": a["name"], "ex": ex, "ey": ey, "bx": bx, "by": by, "y": by}
            (right if bx >= cx else left).append(item)
    for side, items in ((1, right), (-1, left)):
        _spread(items, 8, 296)
        for it in items:
            lx = cx + side * (r + 28)
            anchor = "start" if side > 0 else "end"
            parts.append(f'<polyline class="cmplead" points="{it["ex"]:.1f},{it["ey"]:.1f} '
                         f'{it["bx"]:.1f},{it["by"]:.1f} {lx - side * 3:.1f},{it["y"]:.1f}"/>')
            parts.append(f'<text x="{lx:.1f}" y="{it["y"] + 3:.1f}" text-anchor="{anchor}" '
                         f'class="cmplbl">{escape(it["name"][:16])}</text>')
    for at, ns in _mark_groups(m["marks"]):
        x1, y1 = pt(at, r - 16)
        x2, y2 = pt(at, r + 8)
        tx, ty = pt(at, r - 30)
        label = _numbers(ns)
        words = (f"Difference {ns[0]}" if len(ns) == 1 else
                 f"Differences {label}")
        parts.append(f'<a class="cmpmark" href="#cmpd-{ns[0]}" data-ds="{" ".join(map(str, ns))}" '
                     f'aria-label="{words}"><title>{words}: see the table</title>'
                     f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}"/>'
                     f'<text x="{tx:.1f}" y="{ty + 3:.1f}" text-anchor="middle">{label}</text></a>')
    parts.append(f'<text x="{cx}" y="{cy - 4}" text-anchor="middle" class="cmpname">{escape(title[:24])}</text>')
    parts.append(f'<text x="{cx}" y="{cy + 14}" text-anchor="middle" class="cmplen">{m["length"]:,} bp</text>')
    parts.append("</svg>")
    return "".join(parts)


def tsv(result: dict) -> str:
    """The differences as a tab-separated table."""
    a, b = result["a"]["name"], result["b"]["name"]
    from validation_engine import confirm
    cols = ["n", f"position_in_{a}", f"position_in_{b}", "kind", f"in_{a}", f"in_{b}", "change",
            "where", "what_it_does", f"reads_{a}_own_base", f"reads_{b}_own_base",
            *confirm.TABLE_COLUMNS]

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
            "" if d["where"] == "-" else d["where"], d["effect"], d["a_share"], d["b_share"],
            *confirm.table_fields(d.get("confirm")).values())))
    return "\n".join(lines) + "\n"


# -- every clone of one design (a run's 4-12 colonies of one construct) --------------------

_SERIOUS = ("protein broken", "protein changed", "regulatory element")


def _rr(s: models.Sample) -> dict:
    try:
        return json.loads(s.job.reference_result or "{}") or {}
    except ValueError:
        return {}


def design_clones(samples: list, design: str) -> dict:
    """Every finished clone of *samples* that the run checked against *design*, each against
    it: one row per difference any of them has from the design (by the design's position),
    one column per clone, closest to the design first, with why in words. Cached per clone
    (its check against the design), so a run of 96 opens quickly the second time."""
    clones, skipped = [], []
    for s in samples:
        if s.job is None or s.job.status != models.JOB_DONE or _rr(s).get("name") != design:
            continue
        try:
            clones.append(_against_design(s))
        except NotComparable as exc:
            skipped.append(str(exc))
    rows: dict = {}
    for c in clones:
        for d in c["diffs"]:
            row = rows.setdefault(d["key"], {"pos": d["pos"], "kind": d["kind"],
                                             "design": d["design"], "change": d["change"],
                                             "where": d["where"], "effect": d["effect"],
                                             "impact": d["impact"], "cells": {}})
            row["cells"][c["id"]] = d
    order = sorted(clones, key=lambda c: c["rank"])
    for i, c in enumerate(order, 1):
        c["place"] = i
    table = sorted(rows.values(), key=lambda r: (r["pos"] or 0, r["kind"]))
    for r in table:
        r["carriers"] = len(r["cells"])
    return {"design": design, "clones": order, "rows": table, "skipped": skipped}


def best_clones(samples: list, excluded=()) -> dict:
    """The clone to pick for each design two or more of *samples* were checked against
    (#34): design_clones' first, if it matches the design (or does but for possible read
    errors) and its QC didn't fail for anything else. A clone in *excluded* (one carrying a
    second plasmid) never gets it; nor does any clone when none qualifies, which says as much.
    ``{sample id: {"design", "of", "why"}}``."""
    designs: dict = {}
    for s in samples:
        if (s.job is None or s.job.status != models.JOB_DONE
                or s.role == models.ROLE_NEGATIVE):
            continue
        rr = _rr(s)
        if rr.get("aligned") and rr.get("name"):
            designs.setdefault(rr["name"], []).append(s)
    out = {}
    for design, group in sorted(designs.items()):
        if len(group) < 2:
            continue
        try:
            m = design_clones(group, design)
        except Exception:                       # a run-level extra: never stop the others
            log.warning("best clone of %s not found", design, exc_info=True)
            continue
        for c in m["clones"]:
            if c["id"] in excluded:
                continue
            if any(not d["read_error"] for d in c["diffs"]):
                break                           # the closest changes the design: no pick
            if c["verdict"] == "FAIL" and not c["diffs"]:
                break                           # matches, but failed QC on something else
            out[c["id"]] = {"design": design, "of": len(m["clones"]), "why": c["why"]}
            break
    return out


def _against_design(s: models.Sample) -> dict:
    """One clone against the design the run checked it against, kept in its deliverables."""
    from validation_engine.reference_support import _doubtful, briefs
    from validation_engine.reference_validation import reference_verdict
    asm = _check(s)
    dname, dseq, dfeats = _design(s, asm)
    if not dseq:
        raise NotComparable(f"{_name(s)}: the design it was checked against wasn't kept")
    import hashlib
    key = "|".join(str(x) for x in (CACHE_VERSION, s.job.id, s.job.finished_at, _name(s),
                                    hashlib.sha256(dseq.encode()).hexdigest()[:16]))
    path = (Path(s.job.deliverables_path) / "compare" / "design.json"
            if s.job.deliverables_path else None)
    if path is not None:
        try:
            kept = json.loads(path.read_text(encoding="utf-8"))
            if kept.get("key") == key:
                return kept
        except (OSError, ValueError):
            pass
    inp = _inputs(s)
    rr = _rr(s)
    check = reference_verdict(inp["seq"], dseq, features=inp["features"],
                              support_rows=inp["rows"], runs=inp["runs"],
                              insert=bool(rr.get("insert")), design_features=dfeats)
    diffs, for_words = [], []
    for d in check.differences:
        pos = d.get("ref_pos")
        if d["kind"] == "SNP":            # as the design reads it (the clone may run the other way)
            dbase = dseq[pos - 1] if pos and pos <= len(dseq) else (d.get("design") or "")
            cbase = (d.get("plasmid") or "") if d.get("design") == dbase else \
                (d.get("plasmid") or "").translate(_COMP)
        else:
            dbase, cbase = d.get("design") or "", d.get("plasmid") or ""
        doubt = _doubtful(d)
        if not doubt:
            for_words.append({**d, "plasmid_pos": pos, "design": dbase, "plasmid": cbase})
        diffs.append({
            "key": f"{pos}:{d['kind']}:{dbase}>{cbase}", "pos": pos, "kind": d["kind"],
            "cpos": d.get("plasmid_pos"),               # on the clone, for its report's #pos=
            "design": dbase, "clone": cbase,
            "change": _change(d["kind"], dbase, cbase, "the design", "the clone"),
            "where": ", ".join(f["name"] for f in d.get("features") or []) or "-",
            "effect": d.get("consequence") or "", "impact": d.get("impact") or "",
            "share": d.get("plasmid_share"), "depth": d.get("depth"), "read_error": doubt})
    firm = [d for d in diffs if not d["read_error"]]
    serious = [d for d in firm if d["impact"] in _SERIOUS]
    depths = [int(float(r.get("depth") or 0)) for r in inp["rows"] or ()]
    mean_depth = round(sum(depths) / len(depths)) if depths else 0
    words = briefs(for_words)
    if not diffs:
        why = "matches the design"
    elif not firm:
        n = len(diffs)
        why = f"matches the design but for {n} possible read error{'' if n == 1 else 's'}"
    else:
        n = len(firm)
        why = f"{n} change{'' if n == 1 else 's'}: " + "; ".join(words[:2]) + (
            f" and {n - 2} more" if n > 2 else "")
    out = {
        "id": s.id, "name": _name(s), "barcode": s.barcode, "verdict": s.job.verdict or "",
        "report": f"/r/{s.public_id}" if s.public_id else f"/samples/{s.id}/report",
        "length": len(inp["seq"]), "depth": mean_depth, "why": why, "diffs": diffs,
        # closest first: no change that alters a protein or a regulatory element, then the
        # fewest firm changes, fewest possible read errors, the better verdict, more reads
        "rank": [len(serious), len(firm), len(diffs) - len(firm),
                 _ORDER.get(s.job.verdict or "", 3), -mean_depth, s.barcode],
        "key": key,
    }
    if path is not None:
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(out), encoding="utf-8")
            tmp.replace(path)
        except OSError as exc:
            log.warning("%s against its design not kept: %s", s.id, exc)
    return out


def design_tsv(m: dict) -> str:
    """The clones-of-one-design table as tab-separated text (cells never a formula)."""
    from .services import _sheet_safe

    def cell(x):
        return "" if x is None else _sheet_safe(str(x).replace("\t", " ").replace("\n", " "))
    clones = m["clones"]
    lines = ["\t".join(cell(x) for x in ["design_position", "kind", "in_the_design", "where",
                                         "what_it_does"] + [c["name"] for c in clones])]
    for r in m["rows"]:
        cells = []
        for c in clones:
            d = r["cells"].get(c["id"])
            if d is None:
                cells.append("as designed")
            else:
                share = f" {d['share'] * 100:.1f}%" if d.get("share") is not None else ""
                cells.append((d["clone"] or "-") + share + (" (may be a read error)"
                                                            if d["read_error"] else ""))
        lines.append("\t".join(cell(x) for x in [r["pos"], r["kind"], r["design"] or "-",
                                                 "" if r["where"] == "-" else r["where"],
                                                 r["effect"]] + cells))
    lines.append("\t".join(cell(x) for x in ["", "", "", "", "closest to the design"]
                           + [f"{c['place']}: {c['why']}" for c in clones]))
    return "\n".join(lines) + "\n"

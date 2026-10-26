"""A GenBank design's own features, carried over to the clone.

A design uploaded as GenBank carries the user's own annotation: their genes by their own
names, exactly where they put them. What each difference does was worked out from
pLannotate's features alone, so a change in a gene pLannotate doesn't know came out "between
features", and a frameshift that made pLannotate call a fragment couldn't count codons. Here
the design's features are read (:func:`genbank_features`) and lifted onto the delivered
plasmid through the alignment of the two (:func:`lift`), turned with it when the design runs
the other way round, and cut short where the clone lacks the design's ends. They come first
when consequence says what a difference does (marked ``source="design"``).

Features are in steps.variants.load_features form with a seventh element, the source:
(name, type, start, end, strand, partial, "design"); 1-based, inclusive, a feature across
base 1 has start > end. Reading GenBank needs Biopython (the genbank extra): without it a
design simply brings no features.
"""

from __future__ import annotations

import io
import logging
from pathlib import Path

log = logging.getLogger(__name__)

# Feature types that aren't features of the plasmid's sequence.
_SKIP = {"source", "misc_difference", "variation", "primer", "old_sequence"}


def _name(f) -> str:
    q = f.qualifiers
    for key in ("label", "gene", "product", "standard_name", "note", "locus_tag"):
        if q.get(key):
            return str(q[key][0])
    return f.type


def genbank_features(source) -> dict[str, list[tuple]]:
    """{record name: features} from a GenBank file or text, in the design's own positions.
    Empty without Biopython or when it can't be read."""
    try:
        from Bio import SeqIO
    except ImportError:
        return {}
    try:
        text = Path(source).read_text(encoding="utf-8") if isinstance(source, Path) else source
        records = list(SeqIO.parse(io.StringIO(text), "genbank"))
    except (OSError, ValueError) as exc:
        log.warning("design features not read: %s", exc)
        return {}
    out = {}
    for rec in records:
        n = len(rec.seq)
        feats = []
        for f in rec.features:
            if f.type in _SKIP or f.location is None:
                continue
            parts = sorted(getattr(f.location, "parts", [f.location]), key=lambda p: int(p.start))
            starts = [int(p.start) for p in parts]
            ends = [int(p.end) for p in parts]
            if len(parts) > 1 and min(starts) == 0 and max(ends) == n:
                # a join across base 1: from the part at the end round to the part at the start
                start = max(s for s in starts if s > 0) + 1 if any(s > 0 for s in starts) else 1
                end = min(e for e, s in zip(ends, starts) if s == 0)
            else:
                start, end = min(starts) + 1, max(ends)
            strand = -1 if (f.location.strand or 1) < 0 else 1
            feats.append((_name(f), f.type, start, end, strand, None, "design"))
        out[(rec.name or rec.id or "").split()[0]] = feats
    return out


def _position_map(design: str, assembly: str) -> tuple[dict[int, int], bool] | None:
    """{design position: assembly position} (0-based) where the two align base to base, and
    whether the design runs the other way round. None when they don't align."""
    from .benchmark import compare_detail
    d = compare_detail(assembly, design, want_msa=True)
    msa = d.get("msa")
    if not d.get("aligned") or not msa:
        return None
    n_ref, n_asm, minus = msa["ref_len"], msa["qry_len"], bool(msa.get("minus"))
    rp, qp = msa["ref_start"] - 1, msa["qry_start"]
    out = {}
    for rc, qc in zip(msa["ref"], msa["qry"]):
        if rc != "-" and qc != "-":
            q = qp % n_asm
            out.setdefault(rp % n_ref, (n_asm - 1 - q) if minus else q)
        if rc != "-":
            rp += 1
        if qc != "-":
            qp += 1
        if rp - (msa["ref_start"] - 1) >= n_ref:
            break                         # past one turn of the design: the uncovered tail
    return out, minus


def lift(features: list[tuple], design: str, assembly: str) -> list[tuple]:
    """*features* (on *design*) placed on *assembly*: each end at the base it aligns to,
    turned when the design runs the other way, and cut back to the part the clone holds
    (then marked partial). A feature with no aligned base is left out."""
    if not features:
        return []
    mapped = _position_map(design.upper(), assembly.upper())
    if mapped is None:
        return []
    pos, minus = mapped
    n = len(design)
    out = []
    for f in features:
        name, ftype, start, end, strand = f[:5]
        span = (list(range(start - 1, end)) if start <= end
                else list(range(start - 1, n)) + list(range(0, end)))
        hit = [p for p in span if p in pos]
        if not hit:
            continue
        first, last = pos[hit[0]], pos[hit[-1]]
        partial = (len(hit), len(span)) if (hit[0] != span[0] or hit[-1] != span[-1]) else None
        if minus:
            first, last, strand = last, first, -strand
        out.append((name, ftype, first + 1, last + 1, strand, partial, "design"))
    return out

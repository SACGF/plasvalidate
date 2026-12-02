"""What each difference from the reference does: the deep dive the validation report shows.

The assembly report lists each difference with the reads behind it. This works out what it
means for the plasmid: the codon and amino acid a substitution changes (with an HGVS-style
line to forward), where a frameshift's new stop falls and how long the protein then is, what
an in-frame insertion or deletion adds or removes, every annotated feature the change falls
in with a plain-words role (a promoter, an origin, a binding site...), the nearest features
when it falls between them, and a short stretch of the reference over the clone with the
change in place. Positions are on the delivered plasmid; features are pLannotate's on it
(steps.variants.load_features form: name, type, start, end, strand, partial; 1-based and
inclusive, a feature across base 1 has start > end).

Pure Python, no aligner: everything is read from the delivered sequence and the differences
(reference_support.describe), so the report can be rebuilt from a stored validation.
"""

from __future__ import annotations

_COMP = str.maketrans("ACGTN", "TGCAN")
_CODON = {a + b + c: aa for (a, b, c), aa in zip(
    ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
_AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
        "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
        "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter"}
WINDOW = 30            # bases either side in the reference-over-clone view
NEAR = 500             # how far to look for the nearest features of a change between them

# Impact, most serious first (the report groups by it).
IMPACTS = ("protein broken", "protein changed", "regulatory element", "other feature",
           "silent", "between features")

# A plain-words role per pLannotate feature type (matched on lower-case substrings).
_ROLES = (
    ("promoter", "a promoter: the change may alter how much of the gene it drives is made"),
    ("rbs", "a ribosome-binding site: the change may alter how much protein is made"),
    ("ribosome", "a ribosome-binding site: the change may alter how much protein is made"),
    ("terminator", "a terminator: the change may let transcription read through"),
    ("rep_origin", "an origin of replication: the change may alter copy number, or stop the "
                   "plasmid replicating"),
    ("origin", "an origin of replication: the change may alter copy number, or stop the "
               "plasmid replicating"),
    ("primer_bind", "a primer-binding site: that primer may bind less well"),
    ("protein_bind", "a protein-binding site (such as lacO, loxP or att): it may no longer be "
                     "recognised"),
    ("polya", "a polyadenylation signal: the change may affect transcript ending"),
    ("enhancer", "an enhancer: the change may alter expression"),
    ("ltr", "a long terminal repeat: the change may affect packaging or expression"),
    ("rna", "an RNA: the change alters its sequence and may alter its structure"),
)
_REGULATORY = ("promoter", "rbs", "ribosome", "terminator", "rep_origin", "origin",
               "protein_bind", "primer_bind", "polya", "enhancer", "ltr")
_MARKERS = ("ampr", "kanr", "cmr", "tetr", "smr", "specr", "hygr", "neor", "bsd", "zeor",
            "puror", "gentr", "bla", "aph(", "cat ")


def _covers(f, p: int) -> bool:
    s, e = f[2], f[3]
    return s <= p <= e if s <= e else (p >= s or p <= e)


def _role(ftype: str, name: str) -> str:
    t = (ftype or "").lower()
    if t == "cds":
        n = (name or "").lower()
        if any(m in n + " " for m in _MARKERS):
            return ("the selection marker: the clone grew on selection, so a change here was "
                    "probably tolerated")
        return "a protein-coding gene"
    for key, words in _ROLES:
        if key in t:
            return words
    return f"a {ftype or 'feature'}"


def _span(f, n: int) -> list[int]:
    """The feature's plasmid positions (1-based) in its reading order (its strand)."""
    s, e = f[2], f[3]
    span = list(range(s, e + 1)) if s <= e else list(range(s, n + 1)) + list(range(1, e + 1))
    return span[::-1] if (len(f) > 4 and f[4] == -1) else span


def _base(seq: str, p: int, minus: bool) -> str:
    b = seq[(p - 1) % len(seq)]
    return b.translate(_COMP) if minus else b


def _translate_from(seq: str, start_pos: int, minus: bool, limit: int) -> tuple[str, bool]:
    """Codons read from *start_pos* (1-based) along a strand, round the circle, up to and
    without the first stop: (protein, whether a stop was met within *limit* bases)."""
    n, aa, step = len(seq), [], -1 if minus else 1
    for k in range(0, limit - 2, 3):
        codon = "".join(_base(seq, start_pos + step * (k + j), minus) for j in range(3))
        a = _CODON.get(codon, "X")
        if a == "*":
            return "".join(aa), True
        aa.append(a)
    return "".join(aa), False


def _substitution(d: dict, f, seq: str, design_at: dict[int, str]) -> dict | None:
    """The codon, amino acid and HGVS-style change of a substitution in a whole gene."""
    n = len(seq)
    minus = len(f) > 4 and f[4] == -1
    span = _span(f, n)
    try:
        k = span.index(d["plasmid_pos"])
    except ValueError:
        return None
    cpos = span[k - k % 3: k - k % 3 + 3]
    if len(cpos) < 3:
        return None
    comp = (lambda b: b.translate(_COMP)) if minus else (lambda b: b)
    clone = "".join(comp(seq[q - 1]) for q in cpos)
    design = "".join(comp(design_at.get(q, seq[q - 1])) for q in cpos)
    a, b = _CODON.get(design), _CODON.get(clone)
    if a is None or b is None:
        return None
    no = k // 3 + 1
    if a == b:
        effect, p_txt = "synonymous", f"p.{_AA3[a]}{no}="
    elif b == "*":
        effect, p_txt = "nonsense", f"p.{_AA3[a]}{no}Ter"
    elif a == "*":
        effect, p_txt = "stop lost", f"p.Ter{no}{_AA3[b]}ext"
    else:
        effect, p_txt = "missense", f"p.{_AA3[a]}{no}{_AA3[b]}"
    ref_b, alt_b = comp(design_at.get(d["plasmid_pos"], "")) or "?", comp(d.get("plasmid") or "")
    return {"gene": f[0], "codon_no": no, "codons": len(span) // 3,
            "strand": -1 if minus else 1, "codon_ref": design, "codon_alt": clone, "aa_ref": _AA3[a], "aa_alt": _AA3[b],
            "effect": effect, "hgvs": f"c.{k + 1}{ref_b}>{alt_b} {p_txt}",
            "short": p_txt[2:],
            "words": (f"{f[0]}: {effect}, codon {no} {design}→{clone} "
                      f"({_AA3[a]}→{_AA3[b]}), residue {no} of {len(span) // 3 - 1 or 1}"
                      if effect != "synonymous" else
                      f"{f[0]}: silent, codon {no} {design}→{clone} still {_AA3[a]}")}


def _indel(d: dict, f, seq: str) -> dict | None:
    """Where an insertion or deletion in a whole gene leaves the protein: the clone's gene
    read from its start to its first stop."""
    n = len(seq)
    minus = len(f) > 4 and f[4] == -1
    span = _span(f, n)
    try:
        k = span.index(d["plasmid_pos"])
    except ValueError:
        return None
    if d["kind"] == "DEL" and not minus:
        # a deletion is placed on the base before its gap: in reading order the change is
        # at the next base (on the minus strand that next base is the placed one itself)
        k = min(k + 1, len(span) - 1)
    net = len(d.get("plasmid") or "") - len(d.get("design") or "")
    codons = len(span) // 3
    protein, stopped = _translate_from(seq, span[0], minus, len(span) + 900)
    no = k // 3 + 1
    if net % 3 and stopped and len(protein) >= codons - 2:
        # the clone's gene reads through to its own stop at the annotated length: it is whole
        # here, so it is the reference that has the extra or missing base (a design typo)
        shift, effect = "frameshift", "whole in the clone"
        words = (f"{f[0]}: a frameshift against the reference, but this plasmid's gene reads "
                 f"through to its stop ({len(protein)} residues, as annotated), so its gene is "
                 "whole; the reference may have an extra or missing base here")
    elif net % 3:
        shift = "frameshift"
        if stopped:
            tail = max(0, len(protein) - no + 1)
            words = (f"{f[0]}: frameshift at codon {no}; {tail} changed residue"
                     f"{'' if tail == 1 else 's'} then a stop, so the protein ends at residue "
                     f"{len(protein)} (the gene as annotated is {codons} codons)")
        else:
            words = (f"{f[0]}: frameshift at codon {no}; no stop within 900 bases past the "
                     f"gene, so the protein runs on")
        effect = "frameshift"
    if not net % 3:
        shift = "in-frame"
        c = abs(net) // 3
        verb = "inserted" if net > 0 else "deleted"
        words = f"{f[0]}: in frame, {c} codon{'' if c == 1 else 's'} {verb} at codon {no}"
        if stopped and len(protein) + 1 < codons - c - 1:
            words += f", and the protein now ends early, at residue {len(protein)}"
            effect = "truncated"
        else:
            effect = "in-frame"
    return {"gene": f[0], "codon_no": no, "codons": codons, "effect": effect,
            "frame": shift, "protein_length": len(protein) if stopped else None,
            "short": (f"whole; the reference is out of frame at codon {no}"
                      if effect == "whole in the clone" else
                      f"frameshift at codon {no}" if shift == "frameshift" else
                      f"{abs(net) // 3}-codon {'insertion' if net > 0 else 'deletion'} at codon {no}"),
            "words": words}


def _nearest(features, p: int, n: int) -> list[dict]:
    """The features within NEAR bases of a change between features, nearest first, each
    said from the feature's own direction (before its start, after its end)."""
    out = []
    for f in features:
        s, e = f[2], f[3]
        minus = len(f) > 4 and f[4] == -1
        first, last = (e, s) if minus else (s, e)          # its start and end in reading order
        # distance from the change to the feature's start (going towards it) and end
        to_start = ((first - p) % n) if not minus else ((p - first) % n)
        from_end = ((p - last) % n) if not minus else ((last - p) % n)
        if 0 < to_start <= NEAR and to_start <= from_end:
            out.append({"name": f[0], "type": f[1], "bases": to_start, "where": "before"})
        elif 0 < from_end <= NEAR:
            out.append({"name": f[0], "type": f[1], "bases": from_end, "where": "after"})
    out.sort(key=lambda x: x["bases"])
    return out[:2]


def _window(seq: str, diffs: list[dict], centre: int) -> dict:
    """Reference over clone for WINDOW bases either side of *centre* (1-based), with every
    difference in the stretch in place: (reference row, clone row, marks row), '-' where one
    lacks bases the other has, '^' under each difference."""
    n = len(seq)
    sub, ins, dels = {}, set(), {}
    for d in diffs:
        p = d.get("plasmid_pos")
        if not p:
            continue
        if d["kind"] == "SNP":
            sub[p] = d.get("design") or "?"
        elif d["kind"] == "INS":
            for j in range(len(d.get("plasmid") or "") or 1):
                ins.add(((p - 1 + j) % n) + 1)
        elif d["kind"] == "DEL":
            dels[p] = d.get("design") or ""
    ref, clone, mark = [], [], []
    lo = centre - WINDOW
    for q in range(lo, centre + WINDOW + 1):
        p = ((q - 1) % n) + 1
        b = seq[p - 1]
        if p in ins:
            ref.append("-"), clone.append(b), mark.append("^")
        elif p in sub:
            ref.append(sub[p]), clone.append(b), mark.append("^")
        else:
            ref.append(b), clone.append(b), mark.append(" ")
        if p in dels and q < centre + WINDOW:
            for c in dels[p]:
                ref.append(c), clone.append("-"), mark.append("^")
    return {"ref": "".join(ref), "clone": "".join(clone), "marks": "".join(mark),
            "start": ((lo - 1) % n) + 1}


def describe_all(seq: str, differences: list[dict], features) -> list[dict]:
    """Each difference (reference_support.describe form, with ``plasmid`` and ``design``
    bases) with what it does: ``features`` (every one it falls in, with its role),
    ``nearest`` (between features), ``coding`` (the codon or protein change in a whole gene),
    ``impact`` (one of IMPACTS), ``consequence`` (one sentence) and ``window`` (reference
    over clone)."""
    seq = (seq or "").upper()
    n = len(seq)
    features = list(features or [])
    design_at = {d["plasmid_pos"]: d.get("design") or "" for d in differences
                 if d.get("kind") == "SNP" and d.get("plasmid_pos")}
    out = []
    for d in differences:
        e = dict(d)
        p = d.get("plasmid_pos")
        e.update(features=[], nearest=[], coding=None, impact="between features",
                 consequence="", window=None)
        if not p or not n:
            e["consequence"] = "outside the plasmid's sequence (at the reference's ends)"
            out.append(e)
            continue
        hits = [f for f in features if _covers(f, p)]
        # genes first, and the design's own (its GenBank, design_features) before pLannotate's
        hits.sort(key=lambda f: (f[1] != "CDS", not (len(f) > 6 and str(f[6]).startswith("design")),
                                 f[0]))
        # the design's copy of a feature the clone's annotation also names: once, the design's
        seen, kept = set(), []
        for f in hits:
            if (f[0], f[1]) not in seen:
                seen.add((f[0], f[1]))
                kept.append(f)
        hits = kept
        e["features"] = [{"name": f[0], "type": f[1], "role": _role(f[1], f[0]),
                          "partial": bool(len(f) > 5 and f[5]),
                          "source": f[6] if len(f) > 6 else "pLannotate"} for f in hits]
        cds = next((f for f in hits if f[1] == "CDS"), None)
        gone = d.get("removes") or []
        if gone and not (cds is not None and not (len(cds) > 5 and cds[5])):
            # a long deletion, named by what it takes out of the design
            from .reference_support import removes_text
            types = [r.get("type", "").lower() for r in gone]
            e["impact"] = ("protein broken" if "cds" in types
                           else "regulatory element" if any(k in t for t in types for k in _REGULATORY)
                           else "other feature")
            e["consequence"] = f"removes {removes_text(d)} from the design"
            e["window"] = _window(seq, differences, p)
            out.append(e)
            continue
        if cds is not None and not (len(cds) > 5 and cds[5]):
            e["coding"] = (_substitution(d, cds, seq, design_at) if d["kind"] == "SNP"
                           else _indel(d, cds, seq))
        if e["coding"]:
            eff = e["coding"]["effect"]
            e["impact"] = ("protein broken" if eff in ("frameshift", "nonsense", "stop lost",
                                                        "truncated")
                           else "silent" if eff == "synonymous"
                           else "other feature" if eff == "whole in the clone"
                           else "protein changed")
            e["consequence"] = e["coding"]["words"]
            if gone:
                from .reference_support import removes_text
                e["consequence"] += f"; it removes {removes_text(d)}"
        elif cds is not None:                      # a partial copy: its codons can't be counted
            e["impact"] = "protein changed" if d["kind"] == "SNP" else "protein broken"
            frame = d.get("frame") or ""
            e["consequence"] = (f"{cds[0]} (a partial copy of the gene, so its codons can't be "
                                f"counted){': ' + frame if frame else ''}")
        elif hits:
            t = hits[0][1].lower()
            e["impact"] = ("regulatory element" if any(k in t for k in _REGULATORY)
                           else "other feature")
            e["consequence"] = f"in {hits[0][0]}, {e['features'][0]['role']}"
        else:
            e["nearest"] = _nearest(features, p, n)
            e["consequence"] = ("between features: " + "; ".join(
                f"{x['bases']} bases {x['where']} the {'start' if x['where'] == 'before' else 'end'} "
                f"of {x['name']}" for x in e["nearest"])) if e["nearest"] else \
                "between features, none annotated within 500 bases"
        e["window"] = _window(seq, differences, p)
        out.append(e)
    return out


def _label(item: dict) -> str:
    c = item.get("coding")
    gone = item.get("removes") or []
    if gone and not c:
        names = [r["name"] for r in gone]
        return (", ".join(names[:-1]) + " and " + names[-1] if len(names) > 1 else names[0]) + " removed"
    if c:
        return f"{c['gene']} {c['short']}"
    if item.get("features"):
        return item["features"][0]["name"]
    return f"base {item['plasmid_pos']:,}" if item.get("plasmid_pos") else "the reference's end"


# (key, singular, plural) for the summary sentence
_SUMMARY = (("protein broken", "breaks a protein", "break a protein"),
            ("protein changed", "changes a protein", "change a protein"),
            ("regulatory element", "sits in a regulatory element", "sit in a regulatory element"),
            ("other feature", "sits in another feature", "sit in another feature"),
            ("silent", "is silent", "are silent"),
            ("between features", "falls between features", "fall between features"))


def summary(items: list[dict]) -> str:
    """The differences in one or two plain sentences, most serious first, for the top of
    the validation report."""
    if not items:
        return ""
    parts = []
    for key, one, many in _SUMMARY:
        group = [i for i in items if i["impact"] == key]
        if not group:
            continue
        names = "; ".join(_label(g) for g in group[:3])
        more = f" and {len(group) - 3} more" if len(group) > 3 else ""
        parts.append(f"{len(group)} {one if len(group) == 1 else many} ({names}{more})")
    text = "; ".join(parts) + "."
    # those the reads don't back (1.3.5): one at such a site that 90% of reads carry is counted
    from .reference_support import possible_read_error, unresolved_run
    artefacts = sum(1 for i in items if possible_read_error(i) or unresolved_run(i))
    if artefacts:
        text += (f" {artefacts} {'sits' if artefacts == 1 else 'sit'} where nanopore reads "
                 "often go wrong (a homopolymer or a methylation site), so the reads may "
                 "not settle it.")
    return text


def iupac_picks(msa: dict | None, seq: str, features=None) -> list[dict]:
    """What the clone carries at each stretch of ambiguous (IUPAC) bases in the reference,
    for a library or saturation design (NNK, NNS...): the reference's codes, the clone's
    bases and plasmid position, and the amino acid when the stretch is one codon of a gene.
    Read from the base-for-base alignment (benchmark.compare_detail's msa)."""
    if not msa or not msa.get("ref") or not seq:
        return []
    ref, qry = msa["ref"], msa["qry"]
    n, rl = len(seq), msa.get("ref_len") or 0
    minus = bool(msa.get("minus"))
    qi, ri = msa.get("qry_start", 0), (msa.get("ref_start") or 1) - 1
    sites, cur = [], None
    for r, q in zip(ref, qry):
        if r != "-" and q != "-" and r not in "ACGT":
            pos = (n - qi) if minus else (qi + 1)            # the clone base's plasmid position
            if cur is not None and cur["last_ref"] == ri - 1:
                cur["codes"] += r
                cur["bases"] += q
                cur["positions"].append(((pos - 1) % n) + 1)
                cur["last_ref"] = ri
            else:
                cur = {"ref_pos": (ri % rl) + 1 if rl else ri + 1, "codes": r, "bases": q,
                       "positions": [((pos - 1) % n) + 1], "last_ref": ri}
                sites.append(cur)
        if r != "-":
            ri += 1
        if q != "-":
            qi += 1
    out = []
    for s in sites:
        item = {"ref_pos": s["ref_pos"], "codes": s["codes"], "bases": s["bases"],
                "plasmid_pos": min(s["positions"]), "amino_acid": None, "gene": None}
        if len(s["bases"]) == 3:
            p0 = s["positions"][0]
            for f in features or ():
                if f[1] == "CDS" and _covers(f, p0) and not (len(f) > 5 and f[5]):
                    span = _span(f, n)
                    if all(p in span for p in s["positions"]):
                        k = sorted(span.index(p) for p in s["positions"])
                        if k[0] % 3 == 0 and k == list(range(k[0], k[0] + 3)):
                            codon = "".join(_base(seq, span[j], len(f) > 4 and f[4] == -1)
                                            for j in k)
                            a = _CODON.get(codon)
                            item.update(gene=f[0], codon_no=k[0] // 3 + 1,
                                        amino_acid=_AA3.get(a) if a else None)
                    break
        out.append(item)
    return out

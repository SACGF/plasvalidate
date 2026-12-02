"""Self-contained HTML report for one reference validation: what each difference does.

The assembly report already says whether a clone matches its reference and lists each
difference with the reads behind it. This is the deep dive behind its "validation report"
link, in the portal's petrol-teal style, static HTML with no script so it works offline,
prints and forwards:

  * in short: the differences in a sentence or two, most serious first, the verdict's
    reasons, and the sample's own result (so a clean validation can't hide a WARN);
  * what each difference does (validation_engine.consequence): the codon and amino acid, a
    frameshift's new stop, every feature it falls in and what that element does, the
    nearest features between them, the reads behind it, and the reference over the clone;
  * against the runner-up reference: whose version the clone carries where the two differ;
  * what a library design's ambiguous (IUPAC) positions became;
  * the numbers, every reference compared, the insert check, and the base-for-base
    alignment (only the stretches with a difference, the whole of it folded away);
  * downloads: the differences as a CSV, a VCF, the clone's GenBank with them marked.

Baked by the worker (``jobs._bake_validation``) and persisted to
``settings.refval_dir/<id>.html``; a lighter version is rebuilt from a stored
``RefValidation`` row alone (app._ref_report_html) when the file is gone.
"""

from __future__ import annotations

from html import escape

from validation_engine.limits import lod_sentence

# Every file a validation writes beside its report (jobs._bake_validation), by suffix on its
# id: the purges delete them all, and only those a validation listed are ever served.
VALIDATION_SUFFIXES = (".html", ".differences.csv", ".vcf", ".gbk", ".design.gbk")

_IMPACTS = ("protein broken", "protein changed", "regulatory element", "other feature",
            "silent", "between features")
_IMPACT_CLASS = {"protein broken": "ib", "protein changed": "ic", "regulatory element": "ir",
                 "other feature": "io", "silent": "is", "between features": "ig"}


def _n(v) -> str:
    return "-" if v is None else f"{int(v):,}"


def _pct(v, digits: int = 2) -> str:
    return "-" if v is None else f"{float(v):.{digits}f}%"


def _verdict_chip(verdict: str) -> str:
    v = (verdict or "").upper()
    cls = "pass" if v == "PASS" else ("warn" if v == "WARN" else "fail")
    glyph = {"PASS": "✓", "WARN": "!", "FAIL": "✕"}.get(v, "…")
    return f'<span class="chip {cls}"><span class="g">{glyph}</span>{escape(v or "PENDING")}</span>'


def _validation_chip(v: dict) -> str:
    """The report's Validation (1.3.5): MATCH green, DIFFERS blue (a difference can be the
    point), PARTIAL amber, NO MATCH red, NOT COMPARED grey; why on hover."""
    cls = {"MATCH": "pass", "DIFFERS": "info", "PARTIAL": "warn", "NO_MATCH": "fail"}.get(
        v["state"], "na")
    glyph = {"MATCH": "✓", "DIFFERS": "≠", "PARTIAL": "◐", "NO_MATCH": "✕"}.get(v["state"], "…")
    tip = "; ".join([x for x in [v.get("reason")] + list(v.get("notes") or []) if x])
    title = f' title="{escape(tip)}"' if tip else ""
    label = v["label"] + (" (insert)" if v.get("insert") else "")
    return f'<span class="chip {cls}"{title}><span class="g">{glyph}</span>{escape(label)}</span>'


def _stat(label, big, foot="", tone=None) -> str:
    cls = {"ok": " ok", "bad": " bad", "warn": " warn"}.get(tone or "", "")
    return (f'<div class="stat"><div class="lab">{escape(label)}</div>'
            f'<div class="big{cls}">{big}</div><div class="foot">{escape(foot)}</div></div>')


def _sec(num, title, body, hint="", anchor="") -> str:
    h = f'<span class="hint">{escape(hint)}</span>' if hint else ""
    a = f' id="{anchor}"' if anchor else ""
    return (f'<section{a}><div class="sec-h"><span class="n">{num}</span><h2>{escape(title)}</h2>'
            f'{h}</div>{body}</section>')


# --------------------------------------------------------------------------- in short
def _status_sentence(check: dict) -> str:
    """Why there are no differences to list, when there are none: PASS only says it
    matches; a FAIL or WARN says why (it used to say "matches base for base" under any
    verdict with an empty list)."""
    verdict, status = check.get("verdict") or "", check.get("status") or ""
    if verdict == "PASS":
        return "Identical to the reference across its full length."
    if status == "no_alignment":
        return ("This plasmid doesn't align to the reference, so there are no base-level "
                "differences to list: it is not this design.")
    if status in ("partial", "low_coverage"):
        cov = check.get("ref_covered")
        part = f" (it covers {cov * 100:.0f}% of the reference)" if cov is not None else ""
        return ("The plasmid doesn't hold the whole reference" + part + ", so not every "
                "difference can be listed; the reasons above say what is missing.")
    if status == "region":
        return ("The reference, an insert, matches the stretch of the plasmid it covers; the "
                "rest of the plasmid was not checked.")
    return "No differences to list inside the stretch compared; the reasons above say why."


def _in_short(ctx: dict, check: dict) -> str:
    diffs = check.get("differences") or []
    if diffs and check.get("summary"):
        lead = f'<p class="lead">{escape(check["summary"])}</p>'
    elif diffs:
        lead = (f'<p class="lead">{len(diffs):,} difference{"s" if len(diffs) != 1 else ""} '
                "from the reference, each described below.</p>")
    else:
        ok = check.get("verdict") == "PASS"
        lead = f'<p class="lead{" ok" if ok else ""}">{escape(_status_sentence(check))}</p>'
    # why, named by the Validation (1.3.5) and in its words: the differences the reads back,
    # with possible read errors and unresolved run lengths as notes (the check's own reasons
    # count every difference, so a MATCH would read as differing)
    from validation_engine.reference_validation import check_validation
    v = (check_validation(check, ctx.get("reference_name") or "", ctx.get("intended"))
         if check.get("status") else None)
    if v:
        reasons = ([v["reason"]] if v["reason"] else []) + list(v["notes"])
        if v["state"] == "MATCH" and not v["notes"]:
            reasons = []
        word = v["label"] + (" (insert)" if v["insert"] else "")
        cls = {"NO_MATCH": "why fail", "DIFFERS": "why info", "MATCH": "why info",
               "NOT_COMPARED": "why info"}.get(v["state"], "why")
    else:                                # an old row rebuilt from its counts
        reasons = (check.get("failures") or []) + (check.get("warnings") or [])
        word = check.get("verdict") or ""
        cls = "why fail" if word == "FAIL" else "why"
    why = ""
    if reasons:
        why = (f'<div class="{cls}"><b>Why {escape(word)}:</b><ul>'
               + "".join(f"<li>{escape(r)}</li>" for r in reasons) + "</ul></div>")
    sr = ctx.get("sample_result") or {}
    ctx_bits = []
    steps_html = ""
    if sr.get("verdict") and sr.get("qc_steps"):
        # 1.3.5: the sample's QC, apart from the design, step by step
        ctx_bits.append(f'The sample\'s QC, apart from the design: <b class="v-'
                        f'{escape(sr["verdict"].lower())}">{escape(sr["verdict"])}</b>')
        steps_html = '<ul class="qcsteps">' + "".join(
            f'<li><i class="qd {escape(st["state"])}"></i><b>{escape(st["label"])}</b> '
            f'<span class="v-{escape(st["state"])}">{escape(st["state"].upper())}</span>'
            + (f': {escape("; ".join(st["reasons"]))}' if st.get("reasons") else "")
            + "</li>" for st in sr["qc_steps"]) + "</ul>"
    elif sr.get("verdict"):
        tip = f' title="{escape(sr.get("reasons") or "")}"' if sr.get("reasons") else ""
        ctx_bits.append(f'The sample itself: <b class="v-{escape(sr["verdict"].lower())}"{tip}>'
                        f'{escape(sr["verdict"])}</b>'
                        + (f' ({escape(sr["reasons"])})' if sr.get("reasons") else ""))
    if sr.get("length_range"):
        lo, _, hi = str(sr["length_range"]).partition("-")
        ctx_bits.append(f"its long homopolymers allow {escape(lo)} to {escape(hi)} bp")
    for line in sr.get("crosscheck") or []:
        ctx_bits.append(escape(line))
    context = (f'<p class="ctx">{"; ".join(ctx_bits)}.</p>' if ctx_bits else "") + steps_html
    return lead + why + context


# ------------------------------------------------------------- each difference's card
def _kind_words(d: dict) -> str:
    k = d.get("kind")
    if k == "SNP":
        return (f'substitution <span class="mono">{escape(d.get("design") or "?")}</span> → '
                f'<span class="mono">{escape(d.get("plasmid") or "?")}</span>')
    if k == "INS":
        b = d.get("plasmid") or ""
        return (f'insertion of {len(b) or 1} base{"s" if len(b) > 1 else ""} '
                f'<span class="mono">{escape(b)}</span>')
    b = d.get("design") or ""
    return (f'deletion of {len(b) or 1} base{"s" if len(b) > 1 else ""} '
            f'<span class="mono">{escape(b)}</span>')


def _reads_line(d: dict) -> str:
    ps, rs, depth = d.get("plasmid_share"), d.get("reference_share"), d.get("depth")
    if ps is None:
        note = d.get("share_note") or "the reads behind it aren't available"
        return f'<div class="dc-reads muted">Reads: {escape(note)}.</div>'
    count = f"{round(ps * depth):,} of {depth:,} reads ({ps * 100:.1f}%)" if depth else \
        f"{ps * 100:.1f}% of reads"
    text = (f"Reads: {count} carry this plasmid's version, "
            f"{(rs or 0) * 100:.1f}% the reference's.")
    if d.get("reading"):
        text += " " + d["reading"]
    return f'<div class="dc-reads">{escape(text)}</div>'


def _window_block(w: dict | None, plasmid_pos) -> str:
    if not w:
        return ""
    ref, clone, marks = w["ref"], w["clone"], w["marks"]
    # the clone's own coordinate at the start of the stretch
    label_r, label_c = "reference", f"plasmid {w['start']:,}"
    width = max(len(label_r), len(label_c))
    lines = [f"{label_r:<{width}}  {ref}", f"{label_c:<{width}}  {clone}",
             f"{'':<{width}}  {marks}"]
    return f'<pre class="win" aria-label="reference over this plasmid around base {plasmid_pos}">' \
           + escape("\n".join(lines)) + "</pre>"


def _coding_table(c: dict | None) -> str:
    if not c:
        return ""
    rows = []
    if c.get("codon_ref"):
        rows.append(("Codon" + (" (gene's strand)" if c.get("strand") == -1 else ""),
                     f'{c["codon_no"]} of {c.get("codons", "-")}: '
                              f'<span class="mono">{escape(c["codon_ref"])}</span> → '
                              f'<span class="mono">{escape(c["codon_alt"])}</span>'))
        rows.append(("Amino acid", f'{escape(c["aa_ref"])} → {escape(c["aa_alt"])} '
                                   f'({escape(c["effect"])})'))
        rows.append(("HGVS", f'<span class="mono">{escape(c.get("hgvs", ""))}</span>'))
    else:
        rows.append(("Effect", escape(c.get("short") or c.get("effect") or "")))
        if c.get("protein_length") is not None:
            rows.append(("Protein", f'ends at residue {c["protein_length"]:,} '
                                    f'(the gene as annotated is {c.get("codons", "-")} codons)'))
    return ('<table class="kv">' + "".join(f"<tr><th>{escape(k)}</th><td>{v}</td></tr>"
                                           for k, v in rows) + "</table>")


def _places(d: dict) -> str:
    feats = d.get("features") or []
    if feats:
        items = "; ".join(
            (f'<b title="pLannotate\'s annotation of your reference">{escape(f["name"])}</b>'
             if f.get("source") == "design-pLannotate" else f'<b>{escape(f["name"])}</b>')
            + f' ({escape(f["role"])}'
            + (", a partial copy" if f.get("partial") else "")
            + (", as your reference's GenBank names it" if f.get("source") == "design" else "")
            + ")" for f in feats)
        return f'<div class="dc-where">Falls in {items}.</div>'
    near = d.get("nearest") or []
    if near:
        items = "; ".join(f'{x["bases"]:,} bases {escape(x["where"])} the '
                          f'{"start" if x["where"] == "before" else "end"} of '
                          f'<b>{escape(x["name"])}</b>' for x in near)
        return f'<div class="dc-where">Between features: {items}.</div>'
    return '<div class="dc-where muted">Between features, none annotated within 500 bases.</div>'


def _card(i: int, d: dict, blocks: dict) -> str:
    impact = d.get("impact") or "between features"
    pos = d.get("plasmid_pos")
    where = (f"Base {pos:,}" if pos else "At the reference's end") + (
        f' <small>reference {d["ref_pos"]:,}</small>' if d.get("ref_pos") else "")
    art = ('<span class="badge iart" title="A homopolymer or a methylation site, where '
           'nanopore reads often go wrong: confirm by Sanger">read-error prone</span>'
           if d.get("likely_artifact") else "")
    blk = next((blocks[q] for q in (pos, pos - 1, pos + 1, pos - 2, pos + 2, pos - 5, pos + 5)
                if pos and q in blocks), None)
    link = (f'<a class="dc-go" href="#blk-{blk}">See it in the alignment ↓</a>'
            if blk is not None else "")
    return (f'<div class="dc" id="d-{i}"><div class="dc-h"><span class="dc-pos">{where}</span>'
            f'<span class="dc-kind">{_kind_words(d)}</span>'
            f'<span class="badge {_IMPACT_CLASS.get(impact, "ig")}">{escape(impact)}</span>{art}</div>'
            f'<div class="dc-c">{escape(d.get("consequence") or d.get("change") or "")}</div>'
            f'{_coding_table(d.get("coding"))}{_places(d)}{_reads_line(d)}'
            f'{_window_block(d.get("window"), pos)}{link}</div>')


def _cards(diffs: list[dict], blocks: dict) -> str:
    out = []
    order = sorted(range(len(diffs)), key=lambda i: (
        _IMPACTS.index(diffs[i].get("impact")) if diffs[i].get("impact") in _IMPACTS else 9,
        diffs[i].get("plasmid_pos") or 0))
    shown = set()
    for impact in _IMPACTS + ("",):
        group = [i for i in order if (diffs[i].get("impact") or "") == impact and i not in shown]
        if not group:
            continue
        shown.update(group)
        title = impact[0].upper() + impact[1:] if impact else "Other"
        out.append(f'<h3 class="grp">{escape(title)} <span>{len(group)}</span></h3>')
        out.extend(_card(i, diffs[i], blocks) for i in group[:400])
        if len(group) > 400:
            out.append(f'<div class="note">…and {len(group) - 400:,} more (all in the CSV).</div>')
    return "".join(out)


# ------------------------------------------------------- against the runner-up reference
def _runner_table(r: dict, best_name: str) -> str:
    if not r:
        return ""
    n = r.get("n_sites") or 0
    tie = ('<p class="note warn">These two references are <b>equally close</b> to this plasmid; '
           f"{escape(best_name)} is named because the run was checked against it, or by name.</p>"
           if r.get("tied") else "")
    if not n:
        return tie + (f'<p class="note">{escape(best_name)} and {escape(r["name"])} differ nowhere '
                      "this plasmid tells apart.</p>")
    head = (f'<p class="lead small">At the {n:,} position{"s" if n != 1 else ""} where '
            f'<b>{escape(best_name)}</b> and <b>{escape(r["name"])}</b> differ, this plasmid '
            f'carries {escape(best_name)}\'s version at {r["clone_best"]:,}, '
            f'{escape(r["name"])}\'s at {r["clone_runner"]:,}'
            + (f', and neither at {r["clone_neither"]:,}' if r.get("clone_neither") else "")
            + ".</p>")
    rows = ""
    for x in r.get("sites") or []:
        who = {"best": best_name, "runner": r["name"], "neither": "neither"}[x["clone"]]
        share = "" if x.get("share") is None else f' ({x["share"] * 100:.0f}% of reads)'
        rows += (f'<tr><td class="r mono">{_n(x["pos"])}</td><td class="mono">'
                 f'{escape(x["best"] or "-")}</td><td class="mono">{escape(x["runner"] or "-")}'
                 f'</td><td>{escape(who)}{escape(share)}</td></tr>')
    more = (f'<div class="note">…and {n - len(r.get("sites") or []):,} more.</div>'
            if n > len(r.get("sites") or []) else "")
    return (tie + head + '<table class="vt"><thead><tr><th class="r">Base</th>'
            f'<th>{escape(best_name)}</th><th>{escape(r["name"])}</th><th>This plasmid has</th>'
            '</tr></thead><tbody>' + rows + "</tbody></table>" + more)


def _iupac_table(picks: list[dict]) -> str:
    if not picks:
        return ""
    rows = ""
    for p in picks:
        aa = (f'{escape(p["gene"])} codon {p["codon_no"]}: {escape(p["amino_acid"])}'
              if p.get("amino_acid") else "-")
        share = "-" if p.get("share") is None else f'{p["share"] * 100:.0f}%'
        rows += (f'<tr><td class="r mono">{_n(p["ref_pos"])}</td><td class="mono">'
                 f'{escape(p["codes"])}</td><td class="mono">{escape(p["bases"])}</td>'
                 f'<td class="r mono">{_n(p["plasmid_pos"])}</td><td>{aa}</td>'
                 f'<td class="r">{share}</td></tr>')
    return ('<table class="vt"><thead><tr><th class="r">Reference base</th><th>Codes</th>'
            '<th>This plasmid has</th><th class="r">Plasmid base</th><th>Amino acid</th>'
            '<th class="r">Reads (lowest)</th></tr></thead><tbody>' + rows + "</tbody></table>")


# -------------------------------------------------------------------------- numbers
def _stats(ctx: dict, check: dict) -> str:
    diffs = check.get("differences") or []
    subs = sum(1 for d in diffs if d.get("kind") == "SNP")
    ins = sum(len(d.get("plasmid") or "") or 1 for d in diffs if d.get("kind") == "INS")
    miss = sum(len(d.get("design") or "") or 1 for d in diffs if d.get("kind") == "DEL")
    plen = check.get("plasmid_len") or ctx.get("assembly_len")
    rlen = check.get("ref_len") or ctx.get("reference_len")
    delta = (plen - rlen) if (plen and rlen) else None
    region = check.get("status") == "region"
    ident = check.get("identity")
    rc, pc = check.get("ref_covered"), check.get("plasmid_covered")
    return ('<div class="grid">'
            + _stat("Identity", _pct(ident), "over the stretch compared",
                    None if ident is None else ("ok" if not diffs and ident >= 99.99 else "bad"
                                                if diffs else None))
            + _stat("Reference covered", _pct(rc * 100 if rc is not None else None, 1),
                    "share of the reference this plasmid holds",
                    None if rc is None else ("ok" if rc >= 0.98 else "bad"))
            + _stat("Plasmid covered", _pct(pc * 100 if pc is not None else None, 1),
                    "share of this plasmid the reference holds" + (" (an insert)" if region else ""),
                    None if pc is None or region else ("ok" if pc >= 0.95 else "bad"))
            + _stat("Substitutions", _n(subs) if check.get("status") else "-", "",
                    "ok" if not subs else "bad")
            + _stat("Inserted bases", _n(ins) if check.get("status") else "-",
                    "in this plasmid, not the reference", "ok" if not ins else "bad")
            + _stat("Missing bases", _n(miss) if check.get("status") else "-",
                    "in the reference, not this plasmid", "ok" if not miss else "bad")
            + _stat("Plasmid / reference",
                    f'{_n(plen)} / {_n(rlen)} <small>bp</small>',
                    "" if delta is None else (f"{'+' if delta > 0 else ''}{delta:,} bp" if delta
                                              else "the same length"),
                    None if delta is None or region else ("ok" if delta == 0 else "bad"))
            + "</div>")


def _candidates_table(cands: list[dict]) -> str:
    if len(cands) < 2:
        return ""
    rows = ""
    for c in cands:
        cls = ' class="best"' if c.get("chosen") else ""
        more = ("best" if c.get("chosen") else
                ("-" if c.get("more") is None else
                 ("equally close" if c["more"] == 0 else f'+{c["more"]:,}')))
        rows += (f'<tr{cls}><td class="fname">{escape(c.get("name", "-"))}'
                 f'{" ★" if c.get("chosen") else ""}</td><td>{escape(c.get("kind", ""))}</td>'
                 f'<td class="r mono">{_n(c.get("differences"))}</td>'
                 f'<td class="r mono">{escape(more)}</td>'
                 f'<td class="r mono">{_pct(c.get("identity"))}</td>'
                 f'<td class="r mono">{_pct(c.get("ref_covered"), 1)}</td>'
                 f'<td class="r mono">{_n(c.get("length"))}</td></tr>')
    return ('<table class="vt"><thead><tr><th>Reference</th><th>Kind</th>'
            '<th class="r">Differences</th><th class="r">vs the closest</th>'
            '<th class="r">Identity</th><th class="r">Covers reference</th>'
            '<th class="r">Length</th></tr></thead><tbody>' + rows + '</tbody></table>'
            '<p class="note small">Ranked as the run picks the closest: fewest differences '
            '(substitutions, inserted and missing bases, and for a whole design the plasmid '
            'bases it lacks), whole designs before inserts, then by name.</p>')


# ------------------------------------------------------------------------ alignment
def _alignment(msa: dict | None, width: int = 60):
    """(differences-only blocks, the whole alignment, plasmid position -> block number) from
    benchmark.compare_detail's msa, with both rows numbered (the reference's round its
    circle, the plasmid's on its own strand) and each mismatch marked."""
    if not msa or not msa.get("ref"):
        return "", "", {}
    ref, mid, qry = msa["ref"], msa.get("mid", ""), msa["qry"]
    rl = msa.get("ref_len") or 0
    ql = msa.get("qry_len") or 0
    minus = bool(msa.get("minus"))
    ri = (msa.get("ref_start") or 1) - 1
    qi = msa.get("qry_start") or 0
    blocks, pos_block = [], {}
    for b0 in range(0, len(ref), width):
        rseg, mseg, qseg = ref[b0:b0 + width], mid[b0:b0 + width], qry[b0:b0 + width]
        r_label = (ri % rl) + 1 if rl else ri + 1
        q_label = ((ql - (qi % ql)) if minus else ((qi % ql) + 1)) if ql else qi + 1
        rr, qq, mm = [], [], []
        diff = False
        for rc, mc, qc in zip(rseg, mseg.ljust(len(rseg)), qseg):
            if qc != "-" and ql:
                p = (ql - (qi % ql)) if minus else ((qi % ql) + 1)
                pos_block.setdefault(p, len(blocks))
            if mc == " ":
                diff = True
                rr.append(f'<span class="mm">{escape(rc)}</span>')
                qq.append(f'<span class="mm">{escape(qc)}</span>')
                mm.append(" ")
            elif mc == ":":
                rr.append(f'<span class="iu">{escape(rc)}</span>')
                qq.append(escape(qc))
                mm.append(":")
            else:
                rr.append(escape(rc))
                qq.append(escape(qc))
                mm.append("|")
            if rc != "-":
                ri += 1
            if qc != "-":
                qi += 1
        blocks.append((diff, r_label, q_label, "".join(rr), "".join(mm), "".join(qq)))

    def render(i, b):
        _d, rlab, qlab, r_, m_, q_ = b
        return (f'<div class="blk" id="blk-{i}"><div class="msa-row"><span class="msa-lab">Ref '
                f'{rlab:>6}</span><span class="msa-seq">{r_}</span></div>'
                f'<div class="msa-row"><span class="msa-lab"></span><span class="msa-seq msa-mid">'
                f'{escape(m_)}</span></div><div class="msa-row"><span class="msa-lab">Plasmid '
                f'{qlab:>6}</span><span class="msa-seq">{q_}</span></div></div>')

    note = (' <span class="muted">(this plasmid is shown as its reverse complement, the '
            "reference's strand; its numbers count down)</span>" if minus else "")
    shown, gap = [], 0
    for i, b in enumerate(blocks):
        cols = min(width, len(ref) - i * width)
        if b[0]:
            if gap:
                shown.append(f'<div class="gapnote">… {gap:,} matching columns …</div>')
            gap = 0
            shown.append(render(i, b))
        else:
            gap += cols
    if gap and shown:
        shown.append(f'<div class="gapnote">… {gap:,} matching columns …</div>')
    # the differences-only view uses the blocks' anchors, the whole one does not repeat them
    whole = "".join(render(i, b).replace(f'id="blk-{i}"', "", 1) for i, b in enumerate(blocks))
    diffs_view = ('<div class="msa">' + "".join(shown) + "</div>") if shown else ""
    return (diffs_view + note if diffs_view else ""), \
        f'<div class="msa">{whole}</div>{note}', \
        {p: b for p, b in pos_block.items() if blocks[b][0]}


# --------------------------------------------------------------------------- report
def build_ref_report(ctx: dict) -> str:
    alias = ctx.get("sample_alias") or ctx.get("sample_barcode") or "-"
    ref_name = ctx.get("reference_name") or "-"
    verdict = ctx.get("verdict") or ""
    check = dict(ctx.get("check") or {})
    if not check:
        # an old row rebuilt from its counts: say what is known, not a match
        check = {"verdict": verdict, "status": "", "identity": ctx.get("identity"),
                 "differences": [], "failures": [], "warnings": []}
    diffs = check.get("differences") or []
    diffs_view, whole_view, blocks = _alignment(ctx.get("msa"))
    # the head shows the Validation (1.3.5) for a check that has one; an old row its verdict
    from validation_engine.reference_validation import check_validation
    _v = check_validation(check, ref_name, ctx.get("intended")) if check.get("status") else None
    head_chip = _validation_chip(_v) if _v else _verdict_chip(verdict)

    secs, num = [], [0]

    def sec(title, body, hint="", anchor=""):
        num[0] += 1
        secs.append(_sec(f"{num[0]:02d}", title, body, hint, anchor))

    sec("In short", _in_short(ctx, check))
    if diffs:
        sec("What each difference does", _cards(diffs, blocks),
            "most serious first · positions on this plasmid, then the reference's")
    elif ctx.get("check") is None and (ctx.get("snps") or ctx.get("indel_bp")):
        n_old = (ctx.get("snps") or 0) + (1 if ctx.get("indel_bp") else 0)
        sec("What each difference does",
            f'<div class="note">{n_old:,} difference{"s" if n_old != 1 else ""} counted; this '
            "validation was run before each difference was kept, so run it again to see "
            "them.</div>")
    runner = ctx.get("runner")
    if runner:
        sec(f"Against {runner['name']}", _runner_table(runner, ref_name),
            "the runner-up reference: whose version this plasmid carries")
    if ctx.get("iupac"):
        sec("What the library positions became", _iupac_table(ctx["iupac"]),
            "ambiguous (IUPAC) bases in the reference")
    sec("The numbers", _stats(ctx, check), "circular-aware, on either strand")
    cands = ctx.get("candidates") or []
    if len(cands) > 1:
        sec("References compared", _candidates_table(cands),
            f"the closest of {len(cands)}")
    ins = ctx.get("insert")
    if ins and ins.get("check"):
        ic = ins["check"]
        idiffs = ic.get("differences") or []
        iv = check_validation(ic, ins.get("name") or "the insert") if ic.get("status") else None
        said = (f'<b>{escape(iv["label"])}</b>' + (f' ({escape(iv["reason"])})' if iv["reason"]
                                                    else "")) if iv else "-"
        body = (f'<p class="lead small">{escape(ins.get("name") or "The insert")} '
                f'({_n(ins.get("length"))} bp), checked as a region of the plasmid: '
                f'identity {_pct(ic.get("identity"))}, Validation {said}.'
                + (f' {escape(ic["summary"])}' if ic.get("summary") else "") + "</p>"
                + (_cards(idiffs, {}) if idiffs else ""))
        sec("The insert", body)
    if diffs_view or whole_view:
        body = (diffs_view or '<p class="note ok">No mismatched columns.</p>') + (
            f'<details class="whole"><summary>The whole alignment, base for base</summary>'
            f'{whole_view}</details>' if whole_view else "")
        sec("Alignment", body, "reference over this plasmid · only the stretches with a "
            "difference; the whole of it below", anchor="alignment")
    dls = ctx.get("downloads") or []
    if dls:
        sec("Downloads", '<div class="dls">' + "".join(
            f'<a class="dl" href="{escape(url)}">{escape(label)}</a>' for label, url in dls)
            + '</div><p class="note small">Links work in PlasValidate; a saved copy of this page '
              "keeps everything else.</p>")

    how = {"closest": f"the closest of {len(cands)} references" if len(cands) > 1 else "",
           "chosen": "the reference chosen for this sample"}.get(ctx.get("mode") or "", "")
    sub = [f"checked against <b>{escape(ref_name)}</b>"]
    if how:
        sub.append(escape(how))
    if ctx.get("set_name"):
        sub.append("set " + escape(ctx["set_name"]))
    if ctx.get("run_name"):
        sub.append("run " + escape(ctx["run_name"]))
    sub.append(f'<span class="mono">{escape(ctx.get("sample_barcode") or "")}</span>')
    if ctx.get("created_at"):
        sub.append(escape(ctx["created_at"]))
    version = escape(ctx.get("version") or "")
    body = "".join(secs)
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PlasValidate · Validation report · {escape(alias)}</title>
<style>
:root{{--ground:#F5F8F7;--panel:#fff;--ink:#12201E;--muted:#5C6E6B;--line:#DBE6E3;
--accent:#0B6E64;--accent-soft:#E4EEEC;--accent-ink:#0A544C;--pass:#1E8A5A;--pass-soft:#E7F3EC;
--warn:#B7791F;--warn-soft:#F7EEDD;--fail:#C0392B;--fail-soft:#F7E7E4;
--sans:system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
--mono:ui-monospace,"Cascadia Code",Consolas,monospace}}
*{{box-sizing:border-box}}html,body{{margin:0;background:var(--ground)}}
.rp{{color:var(--ink);font-family:var(--sans);line-height:1.5;padding:32px 20px 64px}}
.sheet{{max-width:1080px;margin:0 auto;background:var(--panel);border:1px solid var(--line);
border-radius:14px;overflow:hidden;box-shadow:0 1px 2px #0b201c0a,0 18px 44px -28px #0b201c26}}
.mono{{font-family:var(--mono)}}.r{{text-align:right}}.muted{{color:var(--muted)}}
.head{{padding:26px 34px 22px;border-bottom:1px solid var(--line);background:linear-gradient(180deg,#fbfdfc,#fff)}}
.brand{{display:flex;align-items:center;gap:10px;font-weight:600;font-size:13.5px;margin-bottom:18px}}
.brand .dot{{width:9px;height:9px;border-radius:3px;background:var(--accent);box-shadow:0 0 0 3px var(--accent-soft)}}
.brand small{{color:var(--muted);font-weight:450}}
.hmain{{display:flex;justify-content:space-between;align-items:flex-end;gap:24px;flex-wrap:wrap}}
.eyebrow{{font-size:11px;letter-spacing:.16em;text-transform:uppercase;color:var(--accent-ink);font-weight:600}}
h1{{font-size:26px;margin:8px 0 4px;font-weight:650;letter-spacing:-.01em}}
.sub{{margin:0;color:var(--muted);font-size:14px}}.sub .mono{{font-size:12.5px}}.sub b{{color:var(--ink)}}
.chip{{display:inline-flex;align-items:center;gap:9px;font-weight:650;font-size:16px;padding:10px 18px;
border-radius:11px;background:var(--pass-soft);color:var(--pass);border:1px solid #1e8a5a33}}
.chip.warn{{background:var(--warn-soft);color:var(--warn);border-color:#b7791f33}}
.chip.fail{{background:var(--fail-soft);color:var(--fail);border-color:#c0392b33}}
.chip.info{{background:#E6ECF4;color:#3D5A80;border-color:#3d5a8033}}.chip.na{{background:#EEF2F1;color:#646F6D;border-color:#d5dddb}}.chip .g{{font-size:15px}}
section{{padding:22px 34px;border-top:1px solid var(--line)}}
.sec-h{{display:flex;align-items:baseline;gap:12px;margin-bottom:16px}}
.sec-h h2{{font-size:15px;font-weight:640;margin:0}}.sec-h .hint{{margin-left:auto;font-size:11.5px;color:var(--muted)}}
.sec-h .n{{font-family:var(--mono);font-size:11px;color:var(--accent);background:var(--accent-soft);
border:1px solid var(--accent-soft);border-radius:6px;padding:2px 7px;font-weight:600}}
.lead{{font-size:15px;line-height:1.55;margin:0 0 12px;font-weight:500}}.lead.ok{{color:var(--pass)}}
.lead.small{{font-size:13.5px}}
.ctx{{font-size:12.5px;color:var(--muted);margin:10px 0 0}}.ctx b{{font-weight:650}}
.v-pass{{color:var(--pass)}}.v-warn{{color:var(--warn)}}.v-fail{{color:var(--fail)}}
.qcsteps{{list-style:none;margin:6px 0 0;padding:0;font-size:12.5px;color:var(--muted)}}.qcsteps li{{margin:2px 0}}.qcsteps b{{color:var(--ink);font-weight:600}}
.qcsteps .qd{{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:6px;background:#D5DDDB}}.qcsteps .qd.pass{{background:var(--pass)}}.qcsteps .qd.warn{{background:var(--warn)}}.qcsteps .qd.fail{{background:var(--fail)}}
.grid{{display:grid;grid-template-columns:repeat(4,1fr);gap:12px}}
@media(max-width:820px){{.grid{{grid-template-columns:1fr 1fr}}}}
.stat{{border:1px solid var(--line);border-radius:11px;padding:12px 14px;background:#fdfefe}}
.stat .lab{{font-size:10.5px;letter-spacing:.04em;text-transform:uppercase;color:var(--muted);margin-bottom:6px}}
.stat .big{{font-size:19px;font-weight:640;font-variant-numeric:tabular-nums;line-height:1.1}}
.stat .big small{{font-size:12px;font-weight:500;color:var(--muted)}}
.stat .big.ok{{color:var(--pass)}}.stat .big.bad{{color:var(--fail)}}.stat .big.warn{{color:var(--warn)}}
.stat .foot{{font-size:11.5px;color:var(--muted);margin-top:5px;min-height:14px}}
h3.grp{{font-size:12px;letter-spacing:.06em;text-transform:uppercase;color:var(--muted);margin:18px 0 8px;font-weight:650}}
h3.grp span{{font-family:var(--mono);color:var(--accent);margin-left:4px}}
.dc{{border:1px solid var(--line);border-radius:11px;padding:14px 16px;margin:0 0 12px;break-inside:avoid}}
.dc-h{{display:flex;flex-wrap:wrap;gap:10px;align-items:baseline;margin-bottom:6px}}
.dc-pos{{font-weight:650;font-size:14px}}.dc-pos small{{font-weight:450;color:var(--muted);margin-left:4px}}
.dc-kind{{font-size:13px;color:var(--ink)}}
.badge{{font-size:10.5px;font-weight:700;padding:2px 8px;border-radius:999px;text-transform:uppercase;letter-spacing:.04em}}
.ib{{background:var(--fail-soft);color:var(--fail)}}.ic{{background:var(--warn-soft);color:var(--warn)}}
.ir{{background:#EDE6F6;color:#6B3FA3}}.io{{background:var(--accent-soft);color:var(--accent-ink)}}
.is{{background:var(--pass-soft);color:var(--pass)}}.ig{{background:#EEF2F1;color:var(--muted)}}
.iart{{background:#FFF4D6;color:#8a5a00}}
.dc-c{{font-size:14px;font-weight:550;margin:2px 0 8px}}
.kv{{border-collapse:collapse;font-size:12.5px;margin:4px 0 8px}}
.kv th{{text-align:left;color:var(--muted);font-weight:500;padding:2px 14px 2px 0;white-space:nowrap}}
.kv td{{padding:2px 0}}
.dc-where,.dc-reads{{font-size:12.5px;margin:4px 0}}
pre.win{{font-family:var(--mono);font-size:11.5px;line-height:1.35;background:#fbfdfc;border:1px solid var(--line);
border-radius:8px;padding:8px 10px;overflow-x:auto;margin:8px 0 6px}}
.dc-go{{font-size:12px;color:var(--accent-ink);text-decoration:none;font-weight:600}}
.vt{{width:100%;border-collapse:collapse;font-size:12.5px}}
.vt th{{text-align:left;font-size:10.5px;letter-spacing:.05em;text-transform:uppercase;color:var(--muted);font-weight:600;padding:7px 9px;border-bottom:1px solid #C7D6D2}}
.vt th.r{{text-align:right}}.vt td{{padding:7px 9px;border-bottom:1px solid var(--line);font-variant-numeric:tabular-nums}}
.vt tr:last-child td{{border-bottom:none}}.vt .fname{{font-weight:550}}.vt tr.best{{background:var(--pass-soft)}}
.note{{font-size:12.5px;color:var(--muted);background:#fbfcfc;border:1px dashed var(--line);border-radius:11px;padding:10px 14px}}
.note.ok{{color:var(--pass);border-color:#1e8a5a44;background:var(--pass-soft)}}
.note.warn{{color:#8a5a00;border-color:#b7791f44;background:var(--warn-soft)}}
.note.small{{font-size:11.5px;border:none;background:none;padding:6px 0}}
.msa{{border:1px solid var(--line);border-radius:10px;padding:10px 12px;background:#fbfdfc;overflow-x:auto;font-family:var(--mono);font-size:11.5px;line-height:1.35}}
.blk{{margin:0 0 8px}}.msa-row{{display:flex;gap:12px;white-space:pre}}
.msa-lab{{color:var(--muted);flex-shrink:0;width:15ch;white-space:pre}}
.msa-seq{{white-space:pre;flex-shrink:0}}.msa-mid{{color:var(--accent)}}
.mm{{background:#C0392B33;color:#8f2318;font-weight:700}}.iu{{background:#7A4FB022;color:#5b3a86}}
.gapnote{{color:var(--muted);font-size:11px;margin:2px 0 8px;font-family:var(--sans)}}
details.whole{{margin-top:12px}}details.whole summary{{cursor:pointer;font-size:13px;font-weight:600;color:var(--accent-ink);margin-bottom:8px}}
.dls{{display:flex;flex-wrap:wrap;gap:10px}}
.dl{{display:inline-block;border:1px solid #0b6e6440;border-radius:9px;padding:8px 12px;font-size:13px;font-weight:600;color:var(--accent-ink);text-decoration:none}}
.dl:hover{{background:var(--accent-soft)}}
.why{{font-size:13px;line-height:1.55;background:var(--warn-soft);color:#8a5a00;border:1px solid #b7791f44;border-radius:11px;padding:12px 16px}}
.why.fail{{background:var(--fail-soft);color:#8f2318;border-color:#c0392b33}}.why ul{{margin:6px 0 0;padding-left:20px}}
.why.info{{background:#E6ECF4;color:#2C4363;border-color:#3d5a8033}}
.foot-note{{padding:20px 34px 28px;border-top:1px solid var(--line);background:#fafcfb;font-size:11.5px;color:var(--muted);line-height:1.6}}
.foot-note b{{color:var(--ink)}}
.ruo{{padding:6px 34px 14px;color:var(--muted);font-size:11px}}
@media print{{
  html,body{{background:#fff}}.rp{{padding:0}}.sheet{{box-shadow:none;border:none;max-width:none}}
  section{{break-inside:auto}}.dc,.blk,.vt tr,.stat{{break-inside:avoid}}
  thead{{display:table-header-group}}details.whole{{display:none}}.dc-go,.dls{{display:none}}
}}
</style></head><body><div class="rp"><div class="sheet">
<header class="head">
<div class="brand"><span class="dot"></span> PlasValidate <small>· Validation report</small></div>
<div class="hmain"><div>
<div class="eyebrow">What the differences from the reference do</div><h1>{escape(alias)}</h1>
<p class="sub">{" · ".join(sub)}</p>
</div>{head_chip}</div>
</header>
{body}
<div class="foot-note"><b>Methods.</b> The delivered plasmid was compared with the reference
circular-aware and on either strand (the reference doubled to absorb rotation), as the run's
own reference check does: substitutions, insertions and deletions placed on the plasmid and
left-aligned, an IUPAC code in the reference matching any base it stands for. The Validation is
MATCH when the plasmid is the reference base for base, DIFFERS when the reads back at least one
difference, PARTIAL when one covers only part of the other, NO MATCH when they don't align, are
under 95% identical, share only part of their sequence (each under 80% of the other), or the
sample is named for another reference than its closest; it is apart from the sample's QC. A
change of a base or a few where reads often go wrong, which fewer than 90% of reads carry, and a
long run's length the reads don't settle are noted, not counted. A reference under half the
plasmid's length, or marked as an insert and not within 5% of the plasmid's own length, is
checked as a region: the rest of the plasmid isn't. With several references the closest is
used: fewest differences, whole designs before inserts. The reads behind each difference come
from the run's own pileup of reads on the delivered plasmid; features are pLannotate's
annotation of it; the codon, amino acid and frame effects are read from the plasmid's own
gene. Nanopore reads miscount long homopolymers and can miscall a base in a methylation site,
so a difference marked read-error prone needs Sanger before acting on it.
{escape(lod_sentence())}
{("PlasValidate " + version + ".") if version else ""}</div>
<div class="ruo">For research use only.</div>
</div></div></body></html>"""

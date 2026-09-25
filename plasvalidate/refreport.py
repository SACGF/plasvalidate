"""Self-contained HTML report for one reference validation.

Renders the assembly-vs-reference comparison as a standalone, offline-friendly page in
the portal's petrol-teal style (no external assets, no JS): best-match summary, a
candidate ranking (every reference in the set scored), full-construct + insert QC,
variant tables, the insert-sequences table, and a base-for-base multiple-sequence
alignment. Baked by the worker (``jobs.run_reference_validation``) after the comparison
and persisted to ``settings.refval_dir/<id>.html``; a lighter version can be rebuilt
from a stored ``RefValidation`` row alone (legacy flat context).
"""

from __future__ import annotations

from html import escape


def _n(v) -> str:
    return "-" if v is None else f"{int(v):,}"


def _pct(v) -> str:
    return "-" if v is None else f"{float(v):.2f}%"


def _norm(detail, flat) -> dict:
    """Normalise a rich compare_detail dict OR a legacy flat ctx into one shape (identity
    in PERCENT). ``variants``/``msa`` are only present for rich detail."""
    if detail:
        return {"ident": detail["identity"] * 100, "asm": detail.get("our_len"),
                "ref": detail.get("ref_len"), "snp": detail["snps"], "indel": detail["indel_bp"],
                "unal": detail["unaligned_bp"], "redun": detail["redundancy_bp"],
                "variants": detail.get("variants") or [], "msa": detail.get("msa")}
    return {"ident": flat.get("identity"), "asm": flat.get("assembly_len"),
            "ref": flat.get("reference_len"), "snp": flat.get("snps"), "indel": flat.get("indel_bp"),
            "unal": flat.get("unaligned_bp"), "redun": flat.get("redundancy_bp"),
            "variants": [], "msa": None}


def _verdict_chip(verdict: str) -> str:
    v = (verdict or "").upper()
    cls = "pass" if v == "PASS" else ("warn" if v == "WARN" else "fail")
    glyph = {"PASS": "✓", "WARN": "!", "FAIL": "✕"}.get(v, "…")
    return f'<span class="chip {cls}"><span class="g">{glyph}</span>{escape(v or "PENDING")}</span>'


def _stat(label, big, foot="", ok=None) -> str:
    cls = "" if ok is None else (" ok" if ok else " bad")
    return (f'<div class="stat"><div class="lab">{escape(label)}</div>'
            f'<div class="big{cls}">{big}</div><div class="foot">{escape(foot)}</div></div>')


def _checklist(F, ref_len, len_tol_bp, insert=False) -> tuple[str, int, int]:
    ident_ok = F["ident"] is not None and F["ident"] >= 99.0
    snp_ok = (F["snp"] or 0) == 0
    indel_ok = (F["indel"] or 0) == 0
    rows = [
        ("Identity ≥ 99%", _pct(F["ident"]) + " over the aligned span", ident_ok),
        ("No substitutions", f"{_n(F['snp'])} mismatched base(s)", snp_ok),
        ("No insertions / deletions", f"{_n(F['indel'])} bp of indels", indel_ok),
    ]
    # Length concordance and full-length coverage compare the WHOLE assembly against the
    # reference, so they only make sense for the full construct. For an insert (a sub-region
    # of the assembly) the backbone is unaligned/redundant by construction, so both rows would
    # always fail; drop them to match the insert stat grid, which already omits them.
    if not insert:
        len_ok = F["redun"] is not None and F["redun"] <= len_tol_bp
        cov_ok = (F["unal"] or 0) == 0
        rows += [
            ("Length concordant", f"{_n(F['redun'])} bp difference (tol {len_tol_bp:,} bp)", len_ok),
            ("Full-length coverage", f"{_n(F['unal'])} bp unaligned", cov_ok),
        ]
    n_pass = sum(1 for _, _, ok in rows if ok)
    html = '<div class="checks">' + "".join(
        f'<div class="chk {"ok" if ok else "no"}"><span class="ci">{"✓" if ok else "✕"}</span>'
        f'<div><div class="ct">{escape(t)}</div><div class="cd">{escape(d)}</div></div></div>'
        for t, d, ok in rows) + '</div>'
    return html, n_pass, len(rows)


def _variants_table(variants, counted: int = 0) -> str:
    if not variants and counted:
        # a row rebuilt from counts alone: say what is known, not a match
        return (f'<div class="note">{counted:,} difference{"s" if counted != 1 else ""} '
                'counted; this validation was run before each difference was kept, so run it '
                'again to list them.</div>')
    if not variants:
        return '<div class="note ok">No variants - the assembly matches the reference base for base.</div>'
    rows = ""
    for v in variants[:400]:
        kind = v.get("kind", "")
        ref = v.get("ref", ""); alt = v.get("alt", "")
        ref = (ref[:14] + "…") if len(ref) > 15 else ref
        alt = (alt[:14] + "…") if len(alt) > 15 else alt
        rows += (f'<tr><td class="mono">{_n(v.get("pos"))}</td><td><span class="vk vk-{kind.lower()}">{escape(kind)}</span></td>'
                 f'<td class="mono">{escape(ref or "-")}</td><td class="mono">{escape(alt or "-")}</td>'
                 f'<td class="mono">{_n(v.get("len", 1))}</td></tr>')
    more = "" if len(variants) <= 400 else f'<div class="note">…and {len(variants) - 400:,} more.</div>'
    return ('<table class="vt"><thead><tr><th>Position</th><th>Type</th><th>Reference</th>'
            '<th>Assembly</th><th>Length</th></tr></thead><tbody>' + rows + '</tbody></table>' + more)


def _share(v) -> str:
    return "-" if v is None else f"{v * 100:.1f}%"


def _reasons_block(check: dict) -> str:
    """Why the verdict is what it is, in QC's own words (the command line's reasons)."""
    reasons = (check.get("failures") or []) + (check.get("warnings") or [])
    verdict = check.get("verdict") or ""
    if not reasons:
        return ('<div class="note ok">Identical to the reference across its full length.</div>'
                if verdict == "PASS" else "")
    cls = "why fail" if verdict == "FAIL" else "why"
    return (f'<div class="{cls}"><b>Why {escape(verdict)}:</b><ul>'
            + "".join(f"<li>{escape(r)}</li>" for r in reasons) + "</ul></div>")


def _differences_table(check: dict) -> str:
    """Each difference as the command line's report shows it: where it is on the plasmid,
    the change, the reads behind each version, the feature it falls in, and what the reads
    suggest."""
    diffs = check.get("differences") or []
    if not diffs:
        return ""
    rows = ""
    for d in diffs[:400]:
        reads = ("-" if d.get("plasmid_share") is None else
                 f'{_share(d["plasmid_share"])} as here<br>{_share(d.get("reference_share"))} '
                 "as the reference")
        where = (escape(d["feature"]) + (f' ({escape(d["frame"])})' if d.get("frame") else "")
                 if d.get("feature") else "-")
        rows += (f'<tr><td class="mono r">{_n(d.get("plasmid_pos"))}</td>'
                 f'<td>{escape(d.get("change") or "")}</td><td class="mono r">{reads}</td>'
                 f'<td>{where}</td><td>{escape(d.get("reading") or "")}</td></tr>')
    more = "" if len(diffs) <= 400 else f'<div class="note">…and {len(diffs) - 400:,} more.</div>'
    note = ("" if check.get("read_shares") else
            '<div class="note" style="margin-top:10px">The read support track was not kept for '
            "this sample, so the share of reads carrying each version is not shown.</div>")
    return ('<table class="vt"><thead><tr><th class="r">Base</th><th>Change</th>'
            '<th class="r">Reads</th><th>Where</th><th>What the reads suggest</th></tr></thead>'
            "<tbody>" + rows + "</tbody></table>" + more + note)


def _msa_block(msa, ref_label="Reference", qry_label="Assembly", max_cols=6000) -> str:
    """Base-for-base alignment in wrapped 80-column blocks (ref / match / assembly)."""
    if not msa or not msa.get("ref"):
        return '<div class="note">No alignment to display.</div>'
    ref, mid, qry = msa["ref"], msa.get("mid", ""), msa["qry"]
    truncated = len(ref) > max_cols
    if truncated:
        ref, mid, qry = ref[:max_cols], mid[:max_cols], qry[:max_cols]
    start = msa.get("ref_start", 1)
    W = 80
    out = []
    rpos = start
    for i in range(0, len(ref), W):
        rseg, mseg, qseg = ref[i:i + W], mid[i:i + W], qry[i:i + W]
        rbases = sum(1 for c in rseg if c != "-")
        out.append(
            f'<div class="msa-row"><span class="msa-lab">{escape(ref_label)[:3]:<3} {rpos:>6}</span>'
            f'<span class="msa-seq">{escape(rseg)}</span></div>'
            f'<div class="msa-row"><span class="msa-lab"></span><span class="msa-seq msa-mid">{escape(mseg)}</span></div>'
            f'<div class="msa-row"><span class="msa-lab">{escape(qry_label)[:3]:<3}</span>'
            f'<span class="msa-seq">{escape(qseg)}</span></div><div class="msa-gap"></div>')
        rpos += rbases
    note = ('<div class="note">Alignment truncated to the first '
            f'{max_cols:,} columns.</div>' if truncated else "")
    return '<div class="msa">' + "".join(out) + '</div>' + note


def _candidates_table(cands) -> str:
    if not cands:
        return ""
    rows = ""
    for c in cands:
        cls = ' class="best"' if c.get("is_best") else ""
        star = ' ★' if c.get("is_best") else ""
        rows += (f'<tr{cls}><td class="fname">{escape(c.get("name", "-"))}{star}</td>'
                 f'<td class="mono r">{_pct(c.get("identity"))}</td>'
                 f'<td class="mono r">{_n(c.get("snps"))}</td><td class="mono r">{_n(c.get("indel_bp"))}</td>'
                 f'<td class="mono r">{_n(c.get("unaligned_bp"))}</td><td class="mono r">{_n(c.get("redundancy_bp"))}</td></tr>')
    return ('<table class="vt"><thead><tr><th>Reference</th><th class="r">Identity</th><th class="r">SNP</th>'
            '<th class="r">Indel</th><th class="r">Unaligned</th><th class="r">Δlen</th></tr></thead><tbody>'
            + rows + '</tbody></table>')


def _inserts_table(inserts) -> str:
    if not inserts:
        return '<div class="note">No insert sequences in this reference set.</div>'
    rows = "".join(f'<tr><td class="fname">{escape(i.get("name", "-"))}</td>'
                   f'<td class="mono r">{_n(i.get("length"))} bp</td></tr>' for i in inserts)
    return ('<table class="vt"><thead><tr><th>Insert</th><th class="r">Length</th></tr></thead><tbody>'
            + rows + '</tbody></table>')


def _sec(num, title, body, hint="") -> str:
    h = f'<span class="hint">{escape(hint)}</span>' if hint else ""
    return (f'<section><div class="sec-h"><span class="n">{num}</span><h2>{escape(title)}</h2>{h}</div>{body}</section>')


def build_ref_report(ctx: dict) -> str:
    alias = ctx.get("sample_alias") or ctx.get("sample_barcode") or "-"
    ref_name = ctx.get("reference_name") or "-"
    set_name = ctx.get("set_name")
    verdict = ctx.get("verdict") or ""
    created = ctx.get("created_at") or ""
    F = _norm(ctx.get("full"), ctx)
    ref_len = F["ref"] or ctx.get("reference_len")
    len_tol = max(20, int((ref_len or 0) * 0.005))
    checks, n_pass, n_total = _checklist(F, ref_len, len_tol)
    delta = (F["asm"] - F["ref"]) if (F["asm"] is not None and F["ref"] is not None) else None
    delta_txt = "" if delta is None else f"{'+' if delta >= 0 else ''}{delta:,} bp vs reference"

    stats = (
        _stat("Best-match identity", _pct(F["ident"]), "≥ 99% target", F["ident"] is not None and F["ident"] >= 99.0)
        + _stat("Assembly length", _n(F["asm"]) + " <small>bp</small>", delta_txt,
                (delta is not None and abs(delta) <= len_tol))
        + _stat("Reference length", _n(F["ref"]) + " <small>bp</small>", "")
        + _stat("Substitutions", _n(F["snp"]), "SNPs", (F["snp"] or 0) == 0)
        + _stat("Insertions / deletions", _n(F["indel"]) + " <small>bp</small>", "", (F["indel"] or 0) == 0)
        + _stat("Length redundancy", _n(F["redun"]) + " <small>bp</small>", "extra vs reference",
                F["redun"] is not None and F["redun"] <= len_tol))

    cands = ctx.get("candidates") or []
    I = _norm(ctx.get("insert"), {}) if ctx.get("insert") else None
    inserts = ctx.get("inserts") or []
    insert_name = ctx.get("insert_name")

    secs = []
    n = 1
    def sec(title, body, hint=""):
        nonlocal n
        secs.append(_sec(f"{n:02d}", title, body, hint)); n += 1

    ident_sub = (f"identified as <b>{escape(ref_name)}</b>" if len(cands) > 1
                 else f"against <b>{escape(ref_name)}</b>")
    check = ctx.get("check")
    if check:
        # the verdict and its reasons, the same the command line gives for this reference
        sec("Verdict", _reasons_block(check), "the command line's reference rules")
    sec("Comparison metrics", '<div class="grid">' + stats + '</div>', "circular-aware alignment")
    if len(cands) > 1:
        sec("Reference set - candidate ranking", _candidates_table(cands),
            f"best of {len(cands)} references, by identity")
    sec("Full construct QC",
        f'<div class="qcline">{n_pass} / {n_total} checks passed</div>' + checks)
    if check:
        sec("Differences from the reference",
            _differences_table(check) or _variants_table([]),
            "each with the reads behind it")
    else:
        sec("Full construct variants",
            _variants_table(F["variants"], counted=(0 if F["variants"] else
                                                    (F["snp"] or 0) + (1 if F["indel"] else 0))))
    sec("Insert sequences", _inserts_table(inserts), "expected inserts in this set")
    if I is not None:
        i_tol = max(20, int((I["ref"] or 0) * 0.005))
        i_checks, i_pass, i_total = _checklist(I, I["ref"], i_tol, insert=True)
        i_stats = (_stat("Insert identity", _pct(I["ident"]), "", I["ident"] is not None and I["ident"] >= 99.0)
                   + _stat("Insert length", _n(I["ref"]) + " <small>bp</small>", "")
                   + _stat("Insert substitutions", _n(I["snp"]), "", (I["snp"] or 0) == 0)
                   + _stat("Insert indels", _n(I["indel"]) + " <small>bp</small>", "", (I["indel"] or 0) == 0))
        sec(f"Insert QC{(' - ' + insert_name) if insert_name else ''}",   # _sec escapes
            '<div class="grid">' + i_stats + f'</div><div class="qcline" style="margin-top:14px">{i_pass} / {i_total} checks passed</div>' + i_checks)
        sec("Insert variants", _variants_table(I["variants"]))
        sec("Insert alignment (MSA)", _msa_block(I["msa"], "Ref", "Asm"), "insert reference vs assembly, base for base")
    if F["msa"]:
        sec("Full construct alignment (MSA)", _msa_block(F["msa"], "Ref", "Asm"), "reference vs assembly, base for base")

    body = "".join(secs)
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Reference validation · {escape(alias)}</title>
<style>
:root{{--ground:#F5F8F7;--panel:#fff;--ink:#12201E;--muted:#5C6E6B;--line:#DBE6E3;
--accent:#0B6E64;--accent-soft:#E4EEEC;--accent-ink:#0A544C;--pass:#1E8A5A;--pass-soft:#E7F3EC;
--warn:#B7791F;--warn-soft:#F7EEDD;--fail:#C0392B;--fail-soft:#F7E7E4;
--sans:system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
--mono:ui-monospace,"Cascadia Code",Consolas,monospace}}
*{{box-sizing:border-box}}html,body{{margin:0;background:var(--ground)}}
.rp{{color:var(--ink);font-family:var(--sans);line-height:1.5;padding:32px 20px 64px}}
.sheet{{max-width:1040px;margin:0 auto;background:var(--panel);border:1px solid var(--line);
border-radius:14px;overflow:hidden;box-shadow:0 1px 2px #0b201c0a,0 18px 44px -28px #0b201c26}}
.mono{{font-family:var(--mono)}}.r{{text-align:right}}
.head{{padding:26px 34px 22px;border-bottom:1px solid var(--line);background:linear-gradient(180deg,#fbfdfc,#fff)}}
.brand{{display:flex;align-items:center;gap:10px;font-weight:600;font-size:13.5px;margin-bottom:18px}}
.brand .dot{{width:9px;height:9px;border-radius:3px;background:var(--accent);box-shadow:0 0 0 3px var(--accent-soft)}}
.brand small{{color:var(--muted);font-weight:450}}
.hmain{{display:flex;justify-content:space-between;align-items:flex-end;gap:24px;flex-wrap:wrap}}
.eyebrow{{font-size:11px;letter-spacing:.16em;text-transform:uppercase;color:var(--accent-ink);font-weight:600}}
h1{{font-size:26px;margin:8px 0 4px;font-weight:650;letter-spacing:-.01em}}
.sub{{margin:0;color:var(--muted);font-size:14px}}.sub .mono{{font-size:12.5px}}
.chip{{display:inline-flex;align-items:center;gap:9px;font-weight:650;font-size:16px;padding:10px 18px;
border-radius:11px;background:var(--pass-soft);color:var(--pass);border:1px solid #1e8a5a33}}
.chip.warn{{background:var(--warn-soft);color:var(--warn);border-color:#b7791f33}}
.chip.fail{{background:var(--fail-soft);color:var(--fail);border-color:#c0392b33}}.chip .g{{font-size:15px}}
section{{padding:22px 34px;border-top:1px solid var(--line)}}
.sec-h{{display:flex;align-items:baseline;gap:12px;margin-bottom:16px}}
.sec-h h2{{font-size:15px;font-weight:640;margin:0}}.sec-h .hint{{margin-left:auto;font-size:11.5px;color:var(--muted)}}
.sec-h .n{{font-family:var(--mono);font-size:11px;color:var(--accent);background:var(--accent-soft);
border:1px solid var(--accent-soft);border-radius:6px;padding:2px 7px;font-weight:600}}
.grid{{display:grid;grid-template-columns:repeat(3,1fr);gap:14px}}
@media(max-width:720px){{.grid{{grid-template-columns:1fr 1fr}}}}
.stat{{border:1px solid var(--line);border-radius:11px;padding:14px 16px;background:#fdfefe}}
.stat .lab{{font-size:11px;letter-spacing:.04em;text-transform:uppercase;color:var(--muted);margin-bottom:7px}}
.stat .big{{font-size:22px;font-weight:640;font-variant-numeric:tabular-nums;line-height:1}}
.stat .big small{{font-size:12px;font-weight:500;color:var(--muted)}}
.stat .big.ok{{color:var(--pass)}}.stat .big.bad{{color:var(--fail)}}
.stat .foot{{font-size:11.5px;color:var(--muted);margin-top:6px;min-height:14px}}
.qcline{{font-size:12px;color:var(--muted);margin-bottom:12px}}
.checks{{display:grid;grid-template-columns:1fr 1fr;gap:1px;background:var(--line);border:1px solid var(--line);border-radius:10px;overflow:hidden}}
@media(max-width:720px){{.checks{{grid-template-columns:1fr}}}}
.chk{{background:var(--panel);padding:11px 15px;display:flex;gap:11px;align-items:flex-start}}
.chk .ci{{flex-shrink:0;width:20px;height:20px;border-radius:50%;display:flex;align-items:center;justify-content:center;font-size:12px;font-weight:700;margin-top:1px}}
.chk.ok .ci{{background:var(--pass-soft);color:var(--pass)}}.chk.no .ci{{background:var(--fail-soft);color:var(--fail)}}
.chk .ct{{font-size:13px;font-weight:550}}.chk .cd{{font-size:11.5px;color:var(--muted)}}
.vt{{width:100%;border-collapse:collapse;font-size:12.5px}}
.vt th{{text-align:left;font-size:10.5px;letter-spacing:.05em;text-transform:uppercase;color:var(--muted);font-weight:600;padding:7px 9px;border-bottom:1px solid #C7D6D2}}
.vt th.r{{text-align:right}}.vt td{{padding:7px 9px;border-bottom:1px solid var(--line);font-variant-numeric:tabular-nums}}
.vt tr:last-child td{{border-bottom:none}}.vt .fname{{font-weight:550}}.vt tr.best{{background:var(--pass-soft)}}
.vk{{font-size:10.5px;font-weight:700;padding:2px 7px;border-radius:999px}}
.vk-snp{{background:var(--warn-soft);color:var(--warn)}}.vk-ins{{background:var(--accent-soft);color:var(--accent-ink)}}
.vk-del{{background:var(--fail-soft);color:var(--fail)}}
.note{{font-size:12.5px;color:var(--muted);background:#fbfcfc;border:1px dashed var(--line);border-radius:11px;padding:12px 14px}}
.note.ok{{color:var(--pass);border-color:#1e8a5a44;background:var(--pass-soft)}}
.msa{{border:1px solid var(--line);border-radius:10px;padding:12px 14px;background:#fbfdfc;overflow-x:auto;font-family:var(--mono);font-size:11.5px;line-height:1.35}}
.msa{{tab-size:1}}
.msa-row{{display:flex;gap:12px;white-space:pre}}
.msa-lab{{color:var(--muted);flex-shrink:0;flex-grow:0;width:11ch;white-space:pre;text-align:left}}
.msa-seq{{white-space:pre;flex-shrink:0}}
.msa-mid{{color:var(--accent)}}.msa-gap{{height:8px}}
.foot-note{{padding:20px 34px 28px;border-top:1px solid var(--line);background:#fafcfb;font-size:11.5px;color:var(--muted);line-height:1.6}}
.foot-note b{{color:var(--ink)}}
.why{{font-size:13px;line-height:1.55;background:var(--warn-soft);color:#8a5a00;border:1px solid #b7791f44;border-radius:11px;padding:12px 16px}}
.why.fail{{background:var(--fail-soft);color:#8f2318;border-color:#c0392b33}}.why ul{{margin:6px 0 0;padding-left:20px}}
.ruo{{padding:6px 34px 14px;color:var(--muted);font-size:11px}}
</style></head><body><div class="rp"><div class="sheet">
<header class="head">
<div class="brand"><span class="dot"></span> PlasValidate <small>· Reference validation</small></div>
<div class="hmain"><div>
<div class="eyebrow">Assembly vs expected construct</div><h1>{escape(alias)}</h1>
<p class="sub">{ident_sub}{(' · set ' + escape(set_name)) if set_name else ''} · <span class="mono">{escape(ctx.get('sample_barcode') or '')}</span>{(' · ' + escape(created)) if created else ''}</p>
</div>{_verdict_chip(verdict)}</div>
</header>
{body}
<div class="foot-note"><b>Methods.</b> The polished assembly was compared to each reference by
circular-aware pairwise alignment (minimap2 / mappy), doubling the reference to absorb rotation, then
counting substitutions and indels over the best alignment. The best-scoring reference is reported; when a
set has an insert reference, the assembly is additionally checked against it. This report is self-contained.</div>
<div class="ruo">For research use only.</div>
</div></div></body></html>"""

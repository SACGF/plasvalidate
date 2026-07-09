"""Self-contained HTML report for one reference validation.

Renders the pairwise comparison of a sample's final assembly against an expected
reference (identity, substitutions, indels, redundancy, coverage) as a standalone,
offline-friendly page in the portal's petrol-teal style — no external assets, no JS.

Built by the worker (``jobs.run_reference_validation``) right after the comparison,
where the sequences + full metric dict are in hand, and persisted to
``settings.refval_dir/<validation id>.html``. A lighter fallback can be rebuilt from
the stored ``RefValidation`` row alone (older validations without a baked file).
"""

from __future__ import annotations

from html import escape


def _n(v) -> str:
    return "—" if v is None else f"{int(v):,}"


def _pct(v) -> str:
    return "—" if v is None else f"{float(v):.2f}%"


def _verdict_chip(verdict: str) -> str:
    v = (verdict or "").upper()
    cls = "pass" if v == "PASS" else ("warn" if v == "WARN" else "fail")
    glyph = {"PASS": "✓", "WARN": "!", "FAIL": "✕"}.get(v, "…")
    label = v or "PENDING"
    return f'<span class="chip {cls}"><span class="g">{glyph}</span>{escape(label)}</span>'


def _check_row(label: str, detail: str, ok: bool) -> str:
    ic = ("✓", "ok") if ok else ("✕", "no")
    return (f'<div class="chk {ic[1]}"><span class="ci">{ic[0]}</span>'
            f'<div><div class="ct">{escape(label)}</div>'
            f'<div class="cd">{escape(detail)}</div></div></div>')


def _stat(label: str, big: str, foot: str = "", ok: bool | None = None) -> str:
    cls = "" if ok is None else (" ok" if ok else " bad")
    return (f'<div class="stat"><div class="lab">{escape(label)}</div>'
            f'<div class="big{cls}">{big}</div>'
            f'<div class="foot">{escape(foot)}</div></div>')


def build_ref_report(ctx: dict) -> str:
    """Render the validation report HTML from a context dict.

    Required keys: sample_alias, sample_barcode, reference_name, verdict, identity,
    assembly_len, reference_len, snps, indel_bp, redundancy_bp. Optional: unaligned_bp,
    aligned (bool), created_at.
    """
    alias = ctx.get("sample_alias") or ctx.get("sample_barcode") or "—"
    ref_name = ctx.get("reference_name") or "—"
    verdict = ctx.get("verdict") or ""
    ident = ctx.get("identity")
    asm_len = ctx.get("assembly_len")
    ref_len = ctx.get("reference_len")
    snps = ctx.get("snps")
    indel = ctx.get("indel_bp")
    unaligned = ctx.get("unaligned_bp")
    redun = ctx.get("redundancy_bp")
    aligned = ctx.get("aligned", True)
    created = ctx.get("created_at") or ""

    delta = (asm_len - ref_len) if (asm_len is not None and ref_len is not None) else None
    delta_txt = ("" if delta is None
                 else f"{'+' if delta >= 0 else ''}{delta:,} bp vs reference")
    # length concordance tolerance: 0.5% of the reference, min 20 bp
    len_tol = max(20, int((ref_len or 0) * 0.005))
    len_ok = redun is not None and redun <= len_tol
    ident_ok = ident is not None and ident >= 99.0
    clean_snp = (snps or 0) == 0
    clean_indel = (indel or 0) == 0
    covered = (unaligned or 0) == 0

    stats = "".join([
        _stat("Reference identity", _pct(ident),
              "≥ 99% target", ident_ok),
        _stat("Assembly length", _n(asm_len) + " <small>bp</small>", delta_txt,
              (delta is not None and abs(delta) <= len_tol)),
        _stat("Reference length", _n(ref_len) + " <small>bp</small>", ""),
        _stat("Substitutions", _n(snps), "SNPs", clean_snp),
        _stat("Insertions / deletions", _n(indel) + " <small>bp</small>", "", clean_indel),
        _stat("Length redundancy", _n(redun) + " <small>bp</small>",
              "extra length vs reference", len_ok),
    ])

    checks = "".join([
        _check_row("Aligned to reference",
                   "the assembly aligned to the expected construct" if aligned
                   else "no alignment to the reference was found", bool(aligned)),
        _check_row("Identity ≥ 99%", _pct(ident) + " base identity over the aligned span", ident_ok),
        _check_row("No substitutions", f"{_n(snps)} mismatched base(s)", clean_snp),
        _check_row("No insertions / deletions", f"{_n(indel)} bp of indels", clean_indel),
        _check_row("Length concordant with design",
                   f"{_n(redun)} bp difference (tolerance {len_tol:,} bp)", len_ok),
        _check_row("Full-length coverage",
                   f"{_n(unaligned)} bp of the assembly did not align" if unaligned is not None
                   else "coverage of the reference", covered),
    ])

    n_pass = sum([bool(aligned), ident_ok, clean_snp, clean_indel, len_ok, covered])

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
.sheet{{max-width:1000px;margin:0 auto;background:var(--panel);border:1px solid var(--line);
border-radius:14px;overflow:hidden;box-shadow:0 1px 2px #0b201c0a,0 18px 44px -28px #0b201c26}}
.head{{padding:26px 34px 22px;border-bottom:1px solid var(--line);background:linear-gradient(180deg,#fbfdfc,#fff)}}
.brand{{display:flex;align-items:center;gap:10px;font-weight:600;font-size:13.5px;margin-bottom:18px}}
.brand .dot{{width:9px;height:9px;border-radius:3px;background:var(--accent);box-shadow:0 0 0 3px var(--accent-soft)}}
.brand small{{color:var(--muted);font-weight:450}}
.hmain{{display:flex;justify-content:space-between;align-items:flex-end;gap:24px;flex-wrap:wrap}}
.eyebrow{{font-size:11px;letter-spacing:.16em;text-transform:uppercase;color:var(--accent-ink);font-weight:600}}
h1{{font-size:26px;margin:8px 0 4px;font-weight:650;letter-spacing:-.01em}}
.sub{{margin:0;color:var(--muted);font-size:14px}}
.sub .mono{{font-family:var(--mono);font-size:12.5px}}
.chip{{display:inline-flex;align-items:center;gap:9px;font-weight:650;font-size:16px;
padding:10px 18px;border-radius:11px;background:var(--pass-soft);color:var(--pass);border:1px solid #1e8a5a33}}
.chip.warn{{background:var(--warn-soft);color:var(--warn);border-color:#b7791f33}}
.chip.fail{{background:var(--fail-soft);color:var(--fail);border-color:#c0392b33}}
.chip .g{{font-size:15px}}
section{{padding:24px 34px;border-top:1px solid var(--line)}}
.sec-h{{display:flex;align-items:baseline;gap:12px;margin-bottom:16px}}
.sec-h h2{{font-size:15px;font-weight:640;margin:0}}
.sec-h .n{{font-family:var(--mono);font-size:11px;color:var(--accent);background:var(--accent-soft);
border:1px solid var(--accent-soft);border-radius:6px;padding:2px 7px;font-weight:600}}
.grid{{display:grid;grid-template-columns:repeat(3,1fr);gap:14px}}
@media(max-width:720px){{.grid{{grid-template-columns:1fr 1fr}}}}
.stat{{border:1px solid var(--line);border-radius:11px;padding:14px 16px;background:#fdfefe}}
.stat .lab{{font-size:11px;letter-spacing:.04em;text-transform:uppercase;color:var(--muted);margin-bottom:7px}}
.stat .big{{font-size:22px;font-weight:640;font-variant-numeric:tabular-nums;line-height:1}}
.stat .big small{{font-size:12px;font-weight:500;color:var(--muted)}}
.stat .big.ok{{color:var(--pass)}}.stat .big.bad{{color:var(--fail)}}
.stat .foot{{font-size:11.5px;color:var(--muted);margin-top:6px;font-variant-numeric:tabular-nums;min-height:14px}}
.checks{{display:grid;grid-template-columns:1fr 1fr;gap:1px;background:var(--line);
border:1px solid var(--line);border-radius:10px;overflow:hidden}}
@media(max-width:720px){{.checks{{grid-template-columns:1fr}}}}
.chk{{background:var(--panel);padding:12px 15px;display:flex;gap:11px;align-items:flex-start}}
.chk .ci{{flex-shrink:0;width:20px;height:20px;border-radius:50%;display:flex;align-items:center;
justify-content:center;font-size:12px;font-weight:700;margin-top:1px}}
.chk.ok .ci{{background:var(--pass-soft);color:var(--pass)}}
.chk.no .ci{{background:var(--fail-soft);color:var(--fail)}}
.chk .ct{{font-size:13px;font-weight:550}}.chk .cd{{font-size:11.5px;color:var(--muted);font-variant-numeric:tabular-nums}}
.note{{font-size:12.5px;color:var(--muted);line-height:1.6;background:#fbfcfc;border:1px dashed var(--line);
border-radius:11px;padding:14px 16px}}
.foot-note{{padding:20px 34px 28px;border-top:1px solid var(--line);background:#fafcfb;
font-size:11.5px;color:var(--muted);line-height:1.6}}
.foot-note b{{color:var(--ink)}}
</style></head><body><div class="rp"><div class="sheet">
<header class="head">
<div class="brand"><span class="dot"></span> PlasValidate <small>· Reference validation</small></div>
<div class="hmain"><div>
<div class="eyebrow">Assembly vs expected construct</div>
<h1>{escape(alias)}</h1>
<p class="sub">against reference <b>{escape(ref_name)}</b> · <span class="mono">{escape(ctx.get('sample_barcode') or '')}</span>{(' · ' + escape(created)) if created else ''}</p>
</div>{_verdict_chip(verdict)}</div>
</header>

<section><div class="sec-h"><span class="n">01</span><h2>Comparison metrics</h2></div>
<div class="grid">{stats}</div></section>

<section><div class="sec-h"><span class="n">02</span><h2>QC checklist</h2>
<span style="margin-left:auto;font-size:11.5px;color:var(--muted)">{n_pass} / 6 passed</span></div>
<div class="checks">{checks}</div></section>

<section><div class="sec-h"><span class="n">03</span><h2>Interpretation</h2></div>
<div class="note"><b>Identity</b> is base agreement over the aligned span (circular-aware, so a
different assembly start doesn't count against it). <b>Redundancy</b> is extra assembly length beyond
the reference — usually a leftover circular-overlap seam, not a real insertion. <b>Coverage</b> flags
any assembly bases that did not align to the reference at all (a genuine mismatch or contamination).
A clean pass is ≥ 99% identity with no substitutions, indels, or unaligned bases.</div></section>

<div class="foot-note"><b>Methods.</b> The polished assembly was compared to the expected reference by
circular-aware pairwise alignment (minimap2 / mappy), doubling the longer sequence to absorb the
rotation, then counting substitutions and indels over the best alignment. This report is
self-contained.</div>
</div></div></body></html>"""

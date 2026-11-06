"""Report rendering - reuse the engine's data-driven report generator.

``plasvalidate.report.generate_report`` turns a pipeline output dir into the report DATA
and renders the self-contained HTML (``report_template.html``). The portal reuses it
directly rather than duplicating that logic:

  * ``extract(dir, barcode, sheet)`` -> the DATA dict (fills as the job runs).
  * ``build_live_shell(url)``        -> HTML that polls ``url`` for live DATA.
  * ``build_static(data)``           -> HTML with the DATA baked in (final report).
"""

from __future__ import annotations

from pathlib import Path

from .report import generate_report as _gr


def extract(run_dir: Path, barcode: str, sample_sheet: Path | None = None) -> dict:
    return _gr.extract(run_dir, barcode, sample_sheet)


def build_live_shell(live_url: str) -> str:
    _gr.TEMPLATE = _gr._load_template()
    return _gr.build_html(None, live_url=live_url)


def build_static(data: dict) -> str:
    _gr.TEMPLATE = _gr._load_template()
    return _gr.build_html(data)


def js_literal(value) -> str:
    """*value* (a string, number, list or dict) as a JavaScript literal that is safe inside an
    inline ``<script>``: JSON, with ``< > &`` and the JS line terminators escaped. For values
    the portal writes into the scripts it builds itself; ``html.escape`` is the wrong
    encoding there."""
    return _gr._json_for_script(value)


def with_crosscheck(html: str, crosscheck: str | None) -> str:
    """Add a sample's run-level second-plasmid labels (``Sample.crosscheck`` JSON) to its
    baked report, which report.js draws. The check runs after the report was baked (it waits
    for the whole run), so it is added as the report is served, downloaded or exported."""
    if not crosscheck:
        return html
    import json
    label = json.loads(crosscheck)
    if not label.get("lines"):
        return html                                   # checked, nothing to say
    script = "<script>window.PV_CROSSCHECK=%s;</script>" % _gr._json_for_script(label)
    # at the end of the head, after <meta charset>: the browser must meet the charset before
    # any content, or a downloaded report can be read in the wrong encoding
    if "</head>" in html:
        return html.replace("</head>", script + "</head>", 1)
    return script + html


# report.js's pvHashGoto, for a report baked before it had one (#39): #pos=1234 opens the
# read support at base 1,234 once the report has drawn it.
HASH_GOTO_JS = (
    "<script>(function(){if(window.pvHashGoto)return;window.pvHashGoto=function(){"
    "var m=/(?:^#|&)pos=(\\d+)(?:,(\\d+))?/.exec(location.hash||'');if(!m)return;var t=0;"
    "(function go(){if(window.__sv&&window.svDraw&&window.pvGoto){window.pvGoto(parseInt(m[1],10)-1,"
    "parseInt(m[2]||'1',10));return;}if(++t<50)setTimeout(go,200);})();};"
    "window.addEventListener('hashchange',window.pvHashGoto);"
    "window.addEventListener('load',window.pvHashGoto);})();</script>")


def with_goto(html: str) -> str:
    """A served report that opens at ``#pos=`` (HASH_GOTO_JS), when its own script can't."""
    if "pvHashGoto" in html:
        return html
    if "</body>" in html:
        return html.replace("</body>", HASH_GOTO_JS + "</body>", 1)
    return html + HASH_GOTO_JS


def as_bundle(html: str) -> str:
    """Mark a report going into an export beside its deliverables: opened from the unpacked
    folder, it links to them (window.PV_BUNDLE)."""
    script = "<script>window.PV_BUNDLE=true;</script>"
    if "</head>" in html:
        return html.replace("</head>", script + "</head>", 1)
    return script + html


def with_validation(html: str, info: dict | None) -> str:
    """Tell a served report about the sample's reference validation report (report.js draws
    a quiet link beside the reference summary): ``{"state": "done" | "running", "url": ...}``,
    or ``{"state": "none", "make_url": ...}`` for a one-click one. Added as the report is
    served: the validation is made after the report was baked."""
    if not info:
        return html
    script = "<script>window.PV_VALIDATION=%s;</script>" % _gr._json_for_script(info)
    if "</head>" in html:
        return html.replace("</head>", script + "</head>", 1)
    return script + html


# deliverable ext -> the portal download-artifact key (see app.py _ARTIFACTS)
_ARTIFACT_KEY = {"FASTA": "fasta", "GBK": "gbk", "CSV": "csv", "HTML": "map", "VCF": "vcf",
                 "REF": "design", "TSV": "differences", "JSON": "provenance", "FASTQ": "fastq",
                 "SVG": "dotplot"}


def add_download_urls(data: dict, sample_id: int) -> dict:
    """Point each deliverable at its portal download endpoint so the report's
    Deliverables section renders clickable links. Mutates + returns *data*.
    """
    d = data.get("deliverables")
    if d and d.get("ready"):
        for f in d.get("files", []):
            # a file's own key first: the insert is a FASTA too, and by its ext alone it
            # would link to the final sequence
            key = f.get("key") or _ARTIFACT_KEY.get(f.get("ext"))
            if key:
                f["url"] = f"/samples/{sample_id}/download/{key}"
        for f in d.get("revcomp", []):
            if f.get("key"):
                f["url"] = f"/samples/{sample_id}/download/{f['key']}"
    # per-candidate-size reports (multi-size fan-out)
    for c in data.get("size_candidates", []):
        if c.get("size") is not None:
            c["url"] = f"/samples/{sample_id}/size/{c['size']}/report"
    # tandem-repeat re-run: set the monomer (unit) size and re-run
    t = data.get("tandem")
    if t and t.get("unit"):
        t["rerun_url"] = f"/samples/{sample_id}/rerun-size/{int(t['unit'])}"
    return data

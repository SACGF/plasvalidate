#!/usr/bin/env python3
"""Multi-sample live console for the plasmid pipeline. NOT part of the pipeline.

Point it at a ``fastq_pass`` directory (paste the path or drag the folder in). It
makes one row per sample (barcode -> alias, from the sample sheet) and runs the
**per-barcode pipeline** — ``validation_engine run-barcode`` — one sample per job through
a pool of N persistent workers (default 4), each isolated in ``jobs/<bc>/out``. So
N samples show as *running* and the rest as *pending*; click a row to watch that
sample's report fill live. You can drag in more folders after a run has started —
their new barcodes are appended to the queue.

    python scripts/live_server.py --port 8765 --sample-sheet <sheet.csv> [--workers 4]

Open the URL, drop or paste your fastq_pass path, and Run.
"""

from __future__ import annotations

import argparse
import json
import queue
import shutil
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlparse

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import generate_report as R  # noqa: E402
from validation_engine.samplesheet import load_sample_sheet  # noqa: E402

# Stage dir -> label, in order, for the "currently doing" hint on running rows.
# run-barcode writes these flat under jobs/<bc>/out, so the report reads them live.
STAGE_LABELS = [
    ("01_concat", "Concatenating"), ("03_trim", "Read QC"), ("04_predict", "Sizing"),
    ("05_subsample", "Subsampling"), ("06_assemble", "Assembling"),
    ("07_deconcat", "De-concatenating"), ("08_reconcile", "Reconciling"),
    ("09_polish", "Polishing"), ("11_annotate", "Annotating"),
]


class Console:
    def __init__(self):
        self.lock = threading.Lock()
        self.jobs: dict[str, dict] = {}          # barcode -> row dict
        self.q: queue.Queue = queue.Queue()
        self.workdir: Path | None = None
        self.sample_sheet: Path | None = None
        self.workers = 4
        self.workers_started = False
        self.started = False


ST = Console()


def _out_dir(bc: str) -> Path:
    return ST.workdir / "jobs" / bc / "out"


def _current_stage(bc: str) -> str:
    out = _out_dir(bc)
    label = "starting"
    for d, lab in STAGE_LABELS:
        p = out / d
        if p.is_dir() and any(p.iterdir()):
            label = lab
    return label


def _ensure_workers():
    if ST.workers_started:
        return
    ST.workers_started = True
    for _ in range(ST.workers):
        threading.Thread(target=_worker, daemon=True).start()


def _worker():
    while True:
        bc = ST.q.get()
        if bc is None:
            ST.q.task_done()
            return
        job = ST.jobs.get(bc)
        if not job:
            ST.q.task_done()
            continue
        with ST.lock:
            ST.jobs[bc]["status"] = "running"

        out = _out_dir(bc)
        out.mkdir(parents=True, exist_ok=True)
        # Per-barcode pipeline (isolated, flat output the report reads live).
        cmd = [sys.executable, "-m", "validation_engine", "run-barcode", bc,
               "-i", job["src_fp"], "-o", str(out)]
        if ST.sample_sheet:
            cmd += ["--sample-sheet", str(ST.sample_sheet)]
        with open(out.parent / "run.log", "w", encoding="utf-8") as log:
            rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode

        status, verdict, length = "done", "", None
        try:
            data = R.extract(out, bc, ST.sample_sheet)
            v = data.get("verdict") or {}
            verdict = v.get("status", "") if v.get("ready") else ""
            length = (data.get("assembly") or {}).get("length")
            if not verdict:
                verdict = "NO ASM"
        except Exception:
            status, verdict = "error", "ERROR"
        if rc != 0 and length is None:
            status, verdict = "error", "ERROR"
        with ST.lock:
            ST.jobs[bc].update(status=status, verdict=verdict, length=length)
        ST.q.task_done()


def _resolve_fastq_pass(p: Path) -> Path:
    """Accept a fastq_pass dir directly, or a run folder that contains one."""
    has_bc = any(d.is_dir() and d.name.startswith("barcode") for d in p.iterdir())
    if has_bc:
        return p
    cand = p / "fastq_pass"
    return cand if cand.is_dir() else p


def add_path(path: str) -> tuple[bool, int, str]:
    """Queue the new barcodes found under *path*. Starts the run or extends it.

    Returns (ok, added, message). ok is False only on a real error (bad path / no
    matching samples); adding zero new samples (all already queued) is not an error.
    """
    p = Path(path)
    if not p.is_dir():
        return False, 0, f"Not a directory: {path}"
    fp = _resolve_fastq_pass(p)

    entries = load_sample_sheet(ST.sample_sheet) if ST.sample_sheet else []
    alias = {e.barcode: e.alias for e in entries}
    approx = {e.barcode: e.approx_size for e in entries}

    present = {}
    for d in sorted(fp.iterdir()):
        if d.is_dir() and d.name.startswith("barcode") and any(d.glob("*.fastq*")):
            present[d.name] = d
    if not present:
        return False, 0, f"No barcodeNN folders with FASTQ found in {fp}"

    barcodes = [b for b in present if b in alias] if alias else list(present)
    if not barcodes:
        return False, 0, "None of the folders match the sample sheet."

    with ST.lock:
        if not ST.started:
            jroot = ST.workdir / "jobs"
            if jroot.exists():
                shutil.rmtree(jroot, ignore_errors=True)
            ST.started = True
        added = []
        for bc in barcodes:
            if bc in ST.jobs:
                continue
            ST.jobs[bc] = {
                "barcode": bc, "alias": alias.get(bc, bc), "expected": approx.get(bc),
                "status": "pending", "verdict": "", "length": None,
                "order": len(ST.jobs), "src_fp": str(fp),
            }
            added.append(bc)

    _ensure_workers()
    for bc in added:
        ST.q.put(bc)
    if added:
        return True, len(added), f"Queued {len(added)} sample(s)."
    return True, 0, "No new samples (all already queued)."


def _jobs_payload() -> bytes:
    with ST.lock:
        rows = sorted(ST.jobs.values(), key=lambda r: r["order"])
        rows = [dict(r) for r in rows]
    for r in rows:
        r["stage"] = _current_stage(r["barcode"]) if r["status"] == "running" else ""
        r.pop("src_fp", None)
    n = len(rows)
    summary = {
        "total": n,
        "running": sum(1 for r in rows if r["status"] == "running"),
        "pending": sum(1 for r in rows if r["status"] == "pending"),
        "done": sum(1 for r in rows if r["status"] in ("done", "error")),
        "workers": ST.workers,
        "started": ST.started,
    }
    return json.dumps({"rows": rows, "summary": summary}).encode("utf-8")


# --------------------------------------------------------------------------- #
# Shared drop-to-fill helper (best-effort path from an OS folder drag).
DROP_JS = """
function dropPath(e, input){
  e.preventDefault(); e.currentTarget.classList.remove('over');
  var dt=e.dataTransfer, path='';
  var uri=(dt.getData('text/uri-list')||dt.getData('text/plain')||'').split('\\n')[0].trim();
  if(uri.indexOf('file:')===0){
    path=decodeURIComponent(uri.replace(/^file:\\/\\/(localhost)?/,''));
    if(/^\\/[A-Za-z]:\\//.test(path)) path=path.slice(1);   // /D:/x -> D:/x
  } else { path=uri; }
  if(path){ input.value=path; input.focus(); }
  return path;
}
function dragOver(e){ e.preventDefault(); e.currentTarget.classList.add('over'); }
function dragLeave(e){ e.currentTarget.classList.remove('over'); }
"""

LANDING = """<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>PlasValidate console</title>
<style>{CSS}</style></head><body>
<div class="wrap"><div class="card">
  <div class="brand"><span class="dot"></span> PlasValidate · clone validation console</div>
  <h1>Run a sequencing batch</h1>
  <p>Drag a <code>fastq_pass</code> folder in, or paste its path. Each barcode in your sample sheet becomes a sample; they run {W} at a time.</p>
  <div class="drop" id="drop" ondragover="dragOver(event)" ondragleave="dragLeave(event)"
       ondrop="dropPath(event, document.getElementById('path'))">
    <div class="drop-ic">⬇</div>
    <div>Drop a <b>fastq_pass</b> folder here</div>
    <div class="drop-sub">or paste the path below</div>
  </div>
  <form id="f">
    <input id="path" placeholder="/mnt/d/.../fastq_pass" autocomplete="off" spellcheck="false">
    <button type="submit">Run batch →</button>
  </form>
  <div id="msg"></div>
</div></div>
<script>
{DROP_JS}
document.getElementById('f').addEventListener('submit',function(e){e.preventDefault();
  var p=document.getElementById('path').value.trim();if(!p)return;
  var msg=document.getElementById('msg');msg.className='';msg.textContent='Starting…';
  fetch('/run',{method:'POST',body:p}).then(function(r){return r.json();}).then(function(d){
    if(d.ok){location.href='/dashboard';}else{msg.textContent=d.error;msg.className='err';}
  }).catch(function(){msg.textContent='Failed to reach server.';msg.className='err';});
});
</script></body></html>"""

DASHBOARD = """<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>PlasValidate · batch</title>
<style>{CSS}</style></head><body>
<nav class="topnav">
  <a class="nav-brand" href="/dashboard"><span class="dot"></span> PlasValidate · batch console</a>
  <span class="nav-sp"></span>
  <a class="nav-link" href="/">Home</a>
</nav>
<div class="wrap wide"><div class="card wide">
  <div class="sumbar" id="sum"></div>
  <div class="drop mini" id="drop" ondragover="dragOver(event)" ondragleave="dragLeave(event)"
       ondrop="dropPath(event, document.getElementById('addpath'))">
    <span class="drop-ic">＋</span>
    <span>Drag a <b>fastq_pass</b> folder here to add more samples</span>
  </div>
  <form id="addf" class="addf">
    <input id="addpath" placeholder="add another fastq_pass path…" autocomplete="off" spellcheck="false">
    <button type="submit">Add</button>
  </form>
  <div id="amsg" class="amsg"></div>
  <table class="tbl"><thead><tr><th>Sample</th><th>Barcode</th><th style="text-align:right">Length</th><th>Status</th></tr></thead>
  <tbody id="rows"></tbody></table>
  <div class="hint">Click a running or completed sample to open its live report.</div>
</div></div>
<script>
{DROP_JS}
function pill(r){
  if(r.status==='pending')return '<span class="pl pend">Pending</span>';
  if(r.status==='running')return '<span class="pl run"><span class="sp"></span>'+(r.stage||'Running')+'</span>';
  if(r.status==='error')return '<span class="pl fail">Error</span>';
  var v=r.verdict||'DONE',c=v==='PASS'?'pass':(v==='WARN'?'warn':(v==='FAIL'?'fail':'pend'));
  return '<span class="pl '+c+'">'+v+'</span>';
}
function render(d){
  var tb=document.getElementById('rows');
  tb.innerHTML=d.rows.map(function(r){
    var click=(r.status==='running'||r.status==='done')?' class="on" onclick="window.open(\\'/report?barcode='+r.barcode+'\\',\\'_blank\\')"':'';
    return '<tr'+click+'><td class="al">'+r.alias+'</td><td class="bc">'+r.barcode+'</td>'+
      '<td class="ln">'+(r.length?r.length.toLocaleString()+' bp':'—')+'</td><td>'+pill(r)+'</td></tr>';
  }).join('');
  var s=d.summary;
  document.getElementById('sum').innerHTML='<b>'+s.total+'</b> samples · <span class="run">'+s.running+' running</span> ('+s.workers+' at a time) · '+s.pending+' pending · '+s.done+' done';
}
function poll(){fetch('/jobs',{cache:'no-store'}).then(function(r){return r.json();}).then(function(d){render(d);setTimeout(poll,1500);}).catch(function(){setTimeout(poll,2500);});}
document.getElementById('addf').addEventListener('submit',function(e){e.preventDefault();
  var p=document.getElementById('addpath').value.trim();if(!p)return;
  var m=document.getElementById('amsg');m.className='amsg';m.textContent='Adding…';
  fetch('/add',{method:'POST',body:p}).then(function(r){return r.json();}).then(function(d){
    m.textContent=d.ok?d.error:('⚠ '+d.error);m.className='amsg'+(d.ok?' ok':' err');
    if(d.ok&&d.added>0)document.getElementById('addpath').value='';
  }).catch(function(){m.textContent='Failed to reach server.';m.className='amsg err';});
});
poll();
</script></body></html>"""

# Injected at the very top of the served report so it can navigate back.
NAV_REPORT = (
    '<div style="position:sticky;top:0;z-index:99;display:flex;align-items:center;'
    'gap:14px;padding:10px 18px;background:#0B6E64;color:#fff;'
    'font:600 13px system-ui,-apple-system,Segoe UI,Roboto,sans-serif">'
    '<a href="/dashboard" style="color:#fff;text-decoration:none;display:inline-flex;'
    'align-items:center;gap:7px">&larr; Back to dashboard</a>'
    '<span style="opacity:.85;font-weight:500">view all jobs</span></div>'
)

CSS = """
:root{--accent:#0B6E64;--soft:#E4EEEC;--ink:#12201E;--muted:#5C6E6B;--line:#DBE6E3;
--pass:#1E8A5A;--pass-soft:#E7F3EC;--warn:#B7791F;--warn-soft:#F7EEDD;--fail:#C0392B;--fail-soft:#F7E7E4}
*{box-sizing:border-box}body{margin:0;background:#F5F8F7;color:var(--ink);
font-family:system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;line-height:1.5}
.topnav{position:sticky;top:0;z-index:20;display:flex;align-items:center;gap:14px;
padding:11px 20px;background:#0B6E64;color:#fff;box-shadow:0 1px 8px #0b201c1f}
.nav-brand{display:inline-flex;align-items:center;gap:9px;color:#fff;text-decoration:none;font-weight:600;font-size:14px}
.nav-brand .dot{width:9px;height:9px;border-radius:3px;background:#fff;box-shadow:0 0 0 3px #ffffff33}
.nav-sp{flex:1}.nav-link{color:#fff;text-decoration:none;font-size:13px;opacity:.9}.nav-link:hover{opacity:1;text-decoration:underline}
.wrap{min-height:100vh;display:flex;align-items:center;justify-content:center;padding:32px}
.wrap.wide{align-items:flex-start;padding:28px 32px}
.card{background:#fff;border:1px solid var(--line);border-radius:16px;padding:34px;max-width:560px;width:100%;
box-shadow:0 1px 2px #0b201c0a,0 18px 44px -28px #0b201c26}
.card.wide{max-width:860px}
.brand{display:inline-flex;align-items:center;gap:9px;font-weight:600;font-size:13.5px;margin-bottom:22px}
.brand .dot{width:9px;height:9px;border-radius:3px;background:var(--accent);box-shadow:0 0 0 3px var(--soft)}
h1{font-size:23px;margin:0 0 8px;letter-spacing:-.01em}p{color:var(--muted);margin:0 0 22px;font-size:14px}
code{font-family:ui-monospace,Consolas,monospace;font-size:12.5px;background:#F1F5F4;padding:1px 5px;border-radius:5px}
.drop{border:2px dashed #BFD3CE;border-radius:12px;padding:26px 18px;text-align:center;color:var(--muted);
font-size:14px;margin-bottom:16px;transition:.12s;cursor:default;background:#FAFCFB}
.drop.over{border-color:var(--accent);background:var(--soft);color:var(--ink)}
.drop-ic{font-size:26px;line-height:1;margin-bottom:8px;color:var(--accent)}
.drop-sub{font-size:12px;margin-top:3px;opacity:.8}
.drop.mini{display:flex;align-items:center;justify-content:center;gap:10px;padding:14px 16px;margin-bottom:12px;font-size:13px}
.drop.mini .drop-ic{font-size:18px;margin:0}
form{display:flex;gap:10px}
#path,#addpath{flex:1;padding:11px 13px;border:1px solid var(--line);border-radius:9px;font-family:ui-monospace,Consolas,monospace;font-size:13px}
#path:focus,#addpath:focus{outline:2px solid var(--soft);border-color:var(--accent)}
.addf{margin-bottom:8px}
button{padding:11px 18px;border:none;border-radius:9px;background:var(--accent);color:#fff;font-weight:600;font-size:14px;cursor:pointer}
button:hover{background:#0a5c53}
#msg{margin-top:14px;font-size:13px;color:var(--muted)}#msg.err{color:var(--fail)}
.amsg{min-height:18px;font-size:12.5px;margin-bottom:12px;color:var(--muted)}.amsg.ok{color:var(--pass)}.amsg.err{color:var(--fail)}
.sumbar{font-size:13.5px;color:var(--muted);margin-bottom:16px}.sumbar b{color:var(--ink)}.sumbar .run{color:var(--accent);font-weight:600}
.tbl{width:100%;border-collapse:collapse;font-size:13.5px}
.tbl th{text-align:left;font-size:10.5px;letter-spacing:.05em;text-transform:uppercase;color:var(--muted);font-weight:600;padding:9px 10px;border-bottom:1px solid #C7D6D2}
.tbl td{padding:11px 10px;border-bottom:1px solid var(--line);font-variant-numeric:tabular-nums}
.tbl tr:last-child td{border-bottom:none}
.tbl tr.on{cursor:pointer}.tbl tr.on:hover td{background:var(--soft)}
.al{font-weight:550}.bc{color:var(--muted);font-family:ui-monospace,Consolas,monospace;font-size:12.5px}.ln{text-align:right}
.pl{display:inline-flex;align-items:center;gap:7px;font-size:11.5px;font-weight:600;padding:3px 10px;border-radius:999px}
.pl.pend{background:#EEF2F1;color:#7C8A87}.pl.run{background:var(--soft);color:var(--accent)}
.pl.pass{background:var(--pass-soft);color:var(--pass)}.pl.warn{background:var(--warn-soft);color:var(--warn)}.pl.fail{background:var(--fail-soft);color:var(--fail)}
.sp{width:11px;height:11px;border:2px solid #0b6e6440;border-top-color:var(--accent);border-radius:50%;animation:spin .8s linear infinite}
@keyframes spin{to{transform:rotate(360deg)}}@media(prefers-reduced-motion:reduce){.sp{animation:none}}
.hint{margin-top:16px;font-size:12px;color:var(--muted)}
"""


def _page(tpl: str) -> str:
    return tpl.replace("{CSS}", CSS).replace("{DROP_JS}", DROP_JS).replace("{W}", str(ST.workers))


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def _send(self, code, body, ctype="text/html; charset=utf-8"):
        if isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        u = urlparse(self.path)
        q = parse_qs(u.query)
        if u.path == "/":
            self._send(200, _page(LANDING))
        elif u.path == "/dashboard":
            self._send(200, _page(DASHBOARD))
        elif u.path == "/jobs":
            self._send(200, _jobs_payload(), "application/json")
        elif u.path == "/report":
            bc = (q.get("barcode") or [""])[0]
            html = R.build_html(None, live_url="/data?barcode=" + bc)
            html = html.replace("<body>", "<body>" + NAV_REPORT, 1)  # nav back to dashboard
            self._send(200, html)
        elif u.path == "/data":
            bc = (q.get("barcode") or [""])[0]
            try:
                data = R.extract(_out_dir(bc), bc, ST.sample_sheet)
            except Exception:
                data = {"sample": {"barcode": bc}, "progress": [], "_done": False}
            self._send(200, json.dumps(data).encode("utf-8"), "application/json")
        else:
            self._send(404, "not found", "text/plain")

    def do_POST(self):
        u = urlparse(self.path)
        if u.path in ("/run", "/add"):
            length = int(self.headers.get("Content-Length", 0))
            path = unquote(self.rfile.read(length).decode("utf-8")).strip()
            ok, added, msg = add_path(path)
            self._send(200, json.dumps({"ok": ok, "added": added, "error": msg}).encode("utf-8"),
                       "application/json")
        else:
            self._send(404, "not found", "text/plain")


def main() -> int:
    ap = argparse.ArgumentParser(description="Multi-sample live console for the pipeline.")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--sample-sheet", type=Path, default=None)
    ap.add_argument("--workdir", type=Path, default=Path("data") / "console")
    ap.add_argument("--workers", type=int, default=4, help="samples to run at once (default 4)")
    args = ap.parse_args()

    R.TEMPLATE = R._load_template()
    ST.sample_sheet = args.sample_sheet
    ST.workers = args.workers
    ST.workdir = args.workdir
    ST.workdir.mkdir(parents=True, exist_ok=True)

    httpd = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    httpd.daemon_threads = True
    print(f"\n  Console:  http://localhost:{args.port}/")
    print(f"  Workers: {args.workers}   workdir: {ST.workdir}\n")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\n  Stopping.")
        httpd.shutdown()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

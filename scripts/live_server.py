#!/usr/bin/env python3
"""Multi-sample live console for the plasmid pipeline. NOT part of the pipeline.

Point it at a ``fastq_pass`` directory. It makes one row per sample (barcode ->
alias, from the sample sheet), runs the pipeline **one sample per job** through a
pool of N workers (default 4) — so N samples show as *running* and the rest as
*pending* — and lets you click a row to watch that sample's report fill live.

    python scripts/live_server.py --port 8765 --sample-sheet <sheet.csv> [--workers 4]

Open the URL, paste your fastq_pass path, and Run.
"""

from __future__ import annotations

import argparse
import json
import os
import queue
import shutil
import subprocess
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlparse

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import generate_report as R  # noqa: E402
from fastplasmid.samplesheet import load_sample_sheet  # noqa: E402

# Stage dir -> label, in order, for the "currently doing" hint on running rows.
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


def _prepare_input(bc: str, src_barcode_dir: Path) -> Path:
    """Isolate one barcode: jobs/<bc>/input/fastq_pass/<bc> -> the real reads."""
    inp = ST.workdir / "jobs" / bc / "input"
    fp = inp / "fastq_pass"
    fp.mkdir(parents=True, exist_ok=True)
    link = fp / bc
    if not link.exists():
        try:
            os.symlink(src_barcode_dir, link, target_is_directory=True)
        except OSError:
            shutil.copytree(src_barcode_dir, link)
    return inp


def _worker():
    while True:
        item = ST.q.get()
        if item is None:
            ST.q.task_done()
            return
        bc, src = item
        with ST.lock:
            ST.jobs[bc]["status"] = "running"
        inp = _prepare_input(bc, src)
        out = _out_dir(bc)
        out.mkdir(parents=True, exist_ok=True)
        (out / "_start.json").write_text(json.dumps({"t": time.time()}), encoding="utf-8")
        cmd = [sys.executable, "-m", "fastplasmid", "-p", "1",
               "auto", str(inp), "-o", str(out), "--no-progress"]
        if ST.sample_sheet:
            cmd += ["--sample-sheet", str(ST.sample_sheet)]
        log = open(out.parent / "auto.log", "w", encoding="utf-8")
        try:
            rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
        finally:
            log.close()
        # derive verdict + length from the finished run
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
        if rc != 0 and not verdict:
            status, verdict = "error", "ERROR"
        with ST.lock:
            ST.jobs[bc].update(status=status, verdict=verdict, length=length)
        ST.q.task_done()


def start_run(fastq_pass: Path) -> tuple[bool, str]:
    if ST.started:
        return False, "A run is already in progress."
    fastq_pass = Path(fastq_pass)
    if not fastq_pass.is_dir():
        return False, f"Not a directory: {fastq_pass}"

    # sample sheet -> alias / expected size
    entries = load_sample_sheet(ST.sample_sheet) if ST.sample_sheet else []
    alias = {e.barcode: e.alias for e in entries}
    approx = {e.barcode: e.approx_size for e in entries}

    # barcodes present on disk with reads
    present = {}
    for d in sorted(fastq_pass.iterdir()):
        if d.is_dir() and d.name.startswith("barcode") and any(d.glob("*.fastq*")):
            present[d.name] = d
    if not present:
        return False, f"No barcodeNN folders with FASTQ found in {fastq_pass}"

    # one row per alias: restrict to sample-sheet barcodes if we have a sheet
    barcodes = [b for b in present if b in alias] if alias else list(present)
    if not barcodes:
        return False, "None of the folders match the sample sheet."

    # fresh jobs dir
    jroot = ST.workdir / "jobs"
    if jroot.exists():
        shutil.rmtree(jroot, ignore_errors=True)

    ST.started = True
    for i, bc in enumerate(barcodes):
        ST.jobs[bc] = {"barcode": bc, "alias": alias.get(bc, bc),
                       "expected": approx.get(bc), "status": "pending",
                       "verdict": "", "length": None, "order": i}
        ST.q.put((bc, present[bc]))
    for _ in range(ST.workers):
        ST.q.put(None)
        threading.Thread(target=_worker, daemon=True).start()
    return True, f"Queued {len(barcodes)} sample(s)."


def _jobs_payload() -> bytes:
    with ST.lock:
        rows = sorted(ST.jobs.values(), key=lambda r: r["order"])
        rows = [dict(r) for r in rows]
    for r in rows:
        r["stage"] = _current_stage(r["barcode"]) if r["status"] == "running" else ""
    n = len(rows)
    summary = {
        "total": n,
        "running": sum(1 for r in rows if r["status"] == "running"),
        "pending": sum(1 for r in rows if r["status"] == "pending"),
        "done": sum(1 for r in rows if r["status"] in ("done", "error")),
        "workers": ST.workers,
    }
    return json.dumps({"rows": rows, "summary": summary}).encode("utf-8")


# --------------------------------------------------------------------------- #
LANDING = """<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>fastplasmid console</title>
<style>{CSS}</style></head><body>
<div class="wrap"><div class="card">
  <div class="brand"><span class="dot"></span> fastplasmid · clone validation console</div>
  <h1>Run a sequencing batch</h1>
  <p>Paste the path to a <code>fastq_pass</code> directory on this machine. Each barcode in your sample sheet becomes a sample; they run 4 at a time.</p>
  <form id="f">
    <input id="path" placeholder="/mnt/d/.../fastq_pass" autocomplete="off" spellcheck="false">
    <button type="submit">Run batch →</button>
  </form>
  <div id="msg"></div>
</div></div>
<script>
document.getElementById('f').addEventListener('submit',function(e){e.preventDefault();
  var p=document.getElementById('path').value.trim();if(!p)return;
  var msg=document.getElementById('msg');msg.textContent='Starting…';
  fetch('/run',{method:'POST',body:p}).then(function(r){return r.json();}).then(function(d){
    if(d.ok){location.href='/dashboard';}else{msg.textContent=d.error;msg.className='err';}
  }).catch(function(){msg.textContent='Failed to reach server.';msg.className='err';});
});
</script></body></html>"""

DASHBOARD = """<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>fastplasmid · batch</title>
<style>{CSS}</style></head><body>
<div class="wrap wide"><div class="card wide">
  <div class="brand"><span class="dot"></span> fastplasmid · batch console</div>
  <div class="sumbar" id="sum"></div>
  <table class="tbl"><thead><tr><th>Sample</th><th>Barcode</th><th style="text-align:right">Length</th><th>Status</th></tr></thead>
  <tbody id="rows"></tbody></table>
  <div class="hint">Click a running or completed sample to open its live report.</div>
</div></div>
<script>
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
poll();
</script></body></html>"""

CSS = """
:root{--accent:#0B6E64;--soft:#E4EEEC;--ink:#12201E;--muted:#5C6E6B;--line:#DBE6E3;
--pass:#1E8A5A;--pass-soft:#E7F3EC;--warn:#B7791F;--warn-soft:#F7EEDD;--fail:#C0392B;--fail-soft:#F7E7E4}
*{box-sizing:border-box}body{margin:0;background:#F5F8F7;color:var(--ink);
font-family:system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;line-height:1.5}
.wrap{min-height:100vh;display:flex;align-items:center;justify-content:center;padding:32px}
.wrap.wide{align-items:flex-start;padding-top:48px}
.card{background:#fff;border:1px solid var(--line);border-radius:16px;padding:34px;max-width:560px;width:100%;
box-shadow:0 1px 2px #0b201c0a,0 18px 44px -28px #0b201c26}
.card.wide{max-width:820px}
.brand{display:inline-flex;align-items:center;gap:9px;font-weight:600;font-size:13.5px;margin-bottom:22px}
.brand .dot{width:9px;height:9px;border-radius:3px;background:var(--accent);box-shadow:0 0 0 3px var(--soft)}
h1{font-size:23px;margin:0 0 8px;letter-spacing:-.01em}p{color:var(--muted);margin:0 0 22px;font-size:14px}
code{font-family:ui-monospace,Consolas,monospace;font-size:12.5px;background:#F1F5F4;padding:1px 5px;border-radius:5px}
form{display:flex;gap:10px}
#path{flex:1;padding:11px 13px;border:1px solid var(--line);border-radius:9px;font-family:ui-monospace,Consolas,monospace;font-size:13px}
#path:focus{outline:2px solid var(--soft);border-color:var(--accent)}
button{padding:11px 18px;border:none;border-radius:9px;background:var(--accent);color:#fff;font-weight:600;font-size:14px;cursor:pointer}
button:hover{background:#0a5c53}
#msg{margin-top:14px;font-size:13px;color:var(--muted)}#msg.err{color:var(--fail)}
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
            self._send(200, LANDING.replace("{CSS}", CSS))
        elif u.path == "/dashboard":
            self._send(200, DASHBOARD.replace("{CSS}", CSS))
        elif u.path == "/jobs":
            self._send(200, _jobs_payload(), "application/json")
        elif u.path == "/report":
            bc = (q.get("barcode") or [""])[0]
            self._send(200, R.build_html(None, live_url="/data?barcode=" + bc))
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
        if u.path == "/run":
            length = int(self.headers.get("Content-Length", 0))
            path = unquote(self.rfile.read(length).decode("utf-8")).strip()
            ok, msg = start_run(Path(path))
            self._send(200, json.dumps({"ok": ok, "error": msg}).encode("utf-8"), "application/json")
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

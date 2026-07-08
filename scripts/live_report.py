#!/usr/bin/env python3
"""Trigger the pipeline on one barcode and host its report live.

Runs ``validation_engine auto`` on the given input, serves a self-updating HTML report
over HTTP, and re-extracts the report data every couple of seconds — so each
section fills in as its pipeline stage produces output. Not part of the pipeline.

    python scripts/live_report.py --input data/barcode33_isolate_654a9c21 \
        --barcode barcode33 --sample-sheet <sheet.csv> --port 8765

Open the printed URL in a browser; leave it running until you Ctrl+C.
"""

from __future__ import annotations

import argparse
import functools
import http.server
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import generate_report as R  # noqa: E402


def _write_json(path: Path, data: dict) -> None:
    import json
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data), encoding="utf-8")
    os.replace(tmp, path)


def _serve(workdir: Path, port: int) -> http.server.ThreadingHTTPServer:
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(workdir))
    handler.log_message = lambda *a, **k: None  # quiet
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", port), handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    return httpd


def main() -> int:
    ap = argparse.ArgumentParser(description="Run the pipeline on a barcode and host a live report.")
    ap.add_argument("--input", required=True, type=Path, help="run folder / fastq_pass to feed 'auto' (should contain the barcode)")
    ap.add_argument("--barcode", required=True, help="barcode to report on, e.g. barcode33")
    ap.add_argument("--sample-sheet", type=Path, default=None)
    ap.add_argument("--workdir", type=Path, default=None, help="pipeline output dir (default: data/live_<barcode>)")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("-p", "--processes", type=int, default=4)
    ap.add_argument("--poll", type=float, default=2.0, help="seconds between report refreshes")
    args = ap.parse_args()

    workdir = args.workdir or (Path("data") / f"live_{args.barcode}")
    workdir.mkdir(parents=True, exist_ok=True)
    data_path = workdir / "report_data.json"

    # 1. write the live HTML shell (it polls report_data.json) + an initial pending state.
    R.TEMPLATE = R._load_template()
    (workdir / "index.html").write_text(R.build_html(None, live_url="report_data.json"), encoding="utf-8")
    _write_json(data_path, {"sample": {"barcode": args.barcode, "run": workdir.name},
                            "progress": [], "_done": False})

    # 2. start the web server.
    httpd = _serve(workdir, args.port)
    url = f"http://localhost:{args.port}/"
    print(f"\n  Live report:  {url}")
    print(f"  Pipeline out: {workdir}\n")

    # 3. launch the pipeline for this one barcode (per-barcode API, flat output
    #    so the report reads it live; run-barcode writes stage dirs into -o).
    cmd = [sys.executable, "-m", "validation_engine", "run-barcode", args.barcode,
           "-i", str(args.input), "-o", str(workdir)]
    if args.sample_sheet:
        cmd += ["--sample-sheet", str(args.sample_sheet)]
    print("  $ " + " ".join(cmd) + "\n")
    (workdir / "_start.json").write_text('{"t": %f}' % time.time(), encoding="utf-8")
    proc = subprocess.Popen(cmd)

    # 4. poll: re-extract the report data until the pipeline exits.
    try:
        while proc.poll() is None:
            try:
                _write_json(data_path, R.extract(workdir, args.barcode, args.sample_sheet))
            except Exception as exc:  # keep serving the last good state on a transient read
                print(f"  (refresh skipped: {exc})")
            time.sleep(args.poll)

        # final refresh, marked complete.
        data = R.extract(workdir, args.barcode, args.sample_sheet)
        data["_done"] = True
        _write_json(data_path, data)

        status = (data.get("verdict") or {}).get("status", "done")
        print(f"\n  Pipeline finished (exit {proc.returncode}) — verdict: {status}")
        print(f"  Report still live at {url}  (Ctrl+C to stop)\n")
        threading.Event().wait()  # keep serving until Ctrl+C
    except KeyboardInterrupt:
        print("\n  Stopping.")
        if proc.poll() is None:
            proc.terminate()
        httpd.shutdown()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

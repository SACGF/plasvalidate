#!/usr/bin/env python3
"""Submit a run through the PlasValidate API, wait for it, and save a sample's VCF.

    PV_TOKEN=pv_... python scripts/api_example.py --url https://plasvalidate.example.org
    PV_TOKEN=pv_... python scripts/api_example.py --url http://127.0.0.1:8000 \\
        --reads path/to/fastq_pass --design path/to/design.fasta --out results/

By default it uploads the example reads bundled with PlasValidate
(plasvalidate/example_data/fastq_pass) with their design (example_data/demo/demo_design.fasta).
The token needs the "Read results and submit runs" access (made on the Account page; the
server's PLASVALIDATE_API must be on). Only Python's standard library is used. docs/api.md
describes the API.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.request
import uuid
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
READS = REPO / "plasvalidate" / "example_data" / "fastq_pass"
DESIGN = REPO / "plasvalidate" / "example_data" / "demo" / "demo_design.fasta"
READ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".bam")


class Api:
    def __init__(self, url: str, token: str):
        self.base = url.rstrip("/") + "/api/v1"
        self.token = token

    def call(self, method: str, path: str, *, body: bytes | None = None,
             ctype: str | None = None):
        req = urllib.request.Request(self.base + path, data=body, method=method)
        req.add_header("Authorization", f"Bearer {self.token}")
        if ctype:
            req.add_header("Content-Type", ctype)
        for attempt in range(5):
            try:
                with urllib.request.urlopen(req, timeout=600) as resp:
                    data = resp.read()
                    kind = resp.headers.get("Content-Type", "")
                    return json.loads(data) if "json" in kind else data
            except urllib.error.HTTPError as exc:
                if exc.code == 429 and attempt < 4:          # a rate limit: wait as asked
                    time.sleep(int(exc.headers.get("Retry-After", "5")))
                    continue
                detail = exc.read().decode("utf-8", "replace")
                sys.exit(f"{method} {path}: HTTP {exc.code}: {detail}")
        sys.exit(f"{method} {path}: still rate-limited")

    def json(self, method: str, path: str, payload: dict | None = None):
        body = json.dumps(payload or {}).encode() if method != "GET" else None
        return self.call(method, path, body=body, ctype="application/json" if body else None)

    def upload(self, path: str, file: Path, fields: dict | None = None):
        """One file, multipart, as the browser sends it."""
        boundary = uuid.uuid4().hex
        parts = []
        for k, v in (fields or {}).items():
            parts.append(f'--{boundary}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n'
                         f"{v}\r\n".encode())
        parts.append(f'--{boundary}\r\nContent-Disposition: form-data; name="file"; '
                     f'filename="{file.name}"\r\nContent-Type: application/octet-stream\r\n\r\n'
                     .encode())
        parts.append(file.read_bytes())
        parts.append(f"\r\n--{boundary}--\r\n".encode())
        return self.call("POST", path, body=b"".join(parts),
                         ctype=f"multipart/form-data; boundary={boundary}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--url", required=True, help="the portal's address")
    ap.add_argument("--reads", type=Path, default=READS, help="a fastq_pass folder")
    ap.add_argument("--design", type=Path, default=DESIGN, help="a design to check against")
    ap.add_argument("--name", default="API example run")
    ap.add_argument("--out", type=Path, default=Path("."), help="where to save the VCF")
    ap.add_argument("--poll", type=float, default=15, help="seconds between status checks")
    args = ap.parse_args()
    token = os.environ.get("PV_TOKEN", "")
    if not token.startswith("pv_"):
        sys.exit("set PV_TOKEN to an API token (pv_...); make one on your Account page")
    api = Api(args.url, token)

    me = api.json("GET", "/me")
    print(f"signed in as {me['email']} ({', '.join(me['scopes'])})")
    upload = api.json("POST", "/runs", {"name": args.name})["upload_id"]
    files = sorted(p for p in args.reads.rglob("*") if p.is_file()
                   and p.name.lower().endswith(READ_SUFFIXES))
    if not files:
        sys.exit(f"no reads under {args.reads}")
    for f in files:
        rel = f"fastq_pass/{f.relative_to(args.reads).as_posix()}"
        r = api.upload(f"/uploads/{upload}/files", f, {"relpath": rel})
        print(f"  {rel}: {r.get('bytes', 'skipped')}")
    if args.design and args.design.is_file():
        api.upload(f"/uploads/{upload}/references", args.design)
        print(f"  design {args.design.name}")
    run = api.json("POST", f"/uploads/{upload}/submit", {"crosscheck": True})
    rid = run["run_id"]
    print(f"run {rid} submitted: {run['queued']} sample(s) queued")

    while True:
        state = api.json("GET", f"/runs/{rid}")
        c = state["counts"]
        print(f"  {state['status']}: {c['done']} done, {c['running']} running, "
              f"{c['queued'] + c['pending']} waiting, {c['error']} failed")
        if state["status"] == "finished":
            break
        time.sleep(args.poll)

    args.out.mkdir(parents=True, exist_ok=True)
    for s in state["samples"]:
        sample = api.json("GET", f"/samples/{s['id']}")
        print(f"{sample['alias']}: {sample['verdict']}"
              + (f" ({'; '.join(sample['reasons'])})" if sample["reasons"] else ""))
        if "vcf" in sample["files"]:
            data = api.call("GET", f"/samples/{s['id']}/files/vcf")
            dest = args.out / f"{sample['alias']}.variants.vcf"
            dest.write_bytes(data if isinstance(data, bytes) else json.dumps(data).encode())
            print(f"  saved {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

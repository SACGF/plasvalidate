#!/usr/bin/env python3
"""Rebuild the /demo example report and its deliverables from the bundled example reads.

Runs the bundled example barcode through the same path a portal job takes (the portal's
pipeline config, then ``pipeline.run_barcode`` on a scratch subtree), then writes:

  plasvalidate/example_data/demo_report.html   the baked report served at /demo/report
  plasvalidate/example_data/demo/barcode01.*   the four files /demo/download/<kind> serves

    python scripts/build_demo_report.py [--threads N] [--work DIR] [--set KEY=VALUE ...]

``--set`` overrides a pipeline setting the same way a configuration would (for example
``--set assembler=miniasm``). Needs the full tool environment a portal worker uses, and
runs this checkout's code whatever is installed.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import tempfile
import time
from dataclasses import fields
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
BARCODE = "barcode01"
EXAMPLE = REPO / "plasvalidate" / "example_data"
DEMO_KINDS = {"FASTA": "fasta", "GBK": "gbk", "HTML": "map", "CSV": "csv"}   # app._DEMO_FILES
DEMO_FILES = (f"{BARCODE}.final.fasta", f"{BARCODE}.annotations.gbk",
              f"{BARCODE}.plasmid_map.html", f"{BARCODE}.annotations.csv")


def point_deliverables_at_demo(data: dict) -> dict:
    """Link each deliverable to its public /demo/download route (the portal's own routes are
    owner-gated). A deliverable the demo does not serve is dropped rather than linked to a
    404. Mutates and returns *data*."""
    d = data.get("deliverables") or {}
    if d.get("ready"):
        kept = []
        for f in d.get("files", []):
            kind = DEMO_KINDS.get(f.get("ext"))
            if kind:
                f["url"] = f"/demo/download/{kind}"
                kept.append(f)
        d["files"] = kept
    return data


def _coerce(value: str, current):
    if isinstance(current, bool):
        return value.lower() in ("1", "true", "yes", "on")
    if isinstance(current, int):
        return int(value)
    if isinstance(current, float):
        return float(value)
    return value


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--work", type=Path, default=None,
                    help="keep the pipeline run here (default: a temporary directory)")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                    help="override a pipeline setting, e.g. assembler=miniasm")
    args = ap.parse_args(argv)

    sys.path.insert(0, str(REPO))                      # this checkout, not an installed copy
    # the pipeline's tools live beside this interpreter in its environment; find them even
    # when the environment was not activated
    os.environ["PATH"] = f"{Path(sys.executable).parent}{os.pathsep}{os.environ.get('PATH', '')}"
    from plasvalidate import configs, reporting
    from validation_engine import export as export_mod
    from validation_engine import pipeline

    config = configs.merge_pipeline_config(None, threads=args.threads)
    names = {f.name for f in fields(config)}
    for item in args.set:
        key, _, value = item.partition("=")
        if key not in names:
            ap.error(f"unknown pipeline setting {key!r}")
        setattr(config, key, _coerce(value, getattr(config, key)))
    # the portal's worker settings (jobs.run_sample_job): scratch is disposable
    config.compress = False
    config.free_consumed_reads = True

    work = args.work or Path(tempfile.mkdtemp(prefix="pv-demo-"))
    subtree = work / "barcodes" / BARCODE
    if subtree.exists():
        shutil.rmtree(subtree)
    subtree.mkdir(parents=True)
    (subtree / "_start.json").write_text(json.dumps({"t": time.time()}), encoding="utf-8")

    raw_dir = EXAMPLE / "fastq_pass" / BARCODE
    print(f"running {BARCODE} from {raw_dir} in {subtree} ...", flush=True)
    result = pipeline.run_barcode(BARCODE, raw_dir, subtree, config)
    if result.status != "ok" or not result.produced:
        print(f"pipeline did not produce an assembly: {result.status} {result.error}",
              file=sys.stderr)
        return 1

    data = point_deliverables_at_demo(reporting.extract(subtree, BARCODE, None))
    (EXAMPLE / "demo_report.html").write_text(reporting.build_static(data), encoding="utf-8")

    deliv = work / "deliverables"
    deliv.mkdir(exist_ok=True)
    export_mod.export_barcode(subtree, BARCODE, BARCODE, deliv)
    demo_dir = EXAMPLE / "demo"
    demo_dir.mkdir(exist_ok=True)
    for name in DEMO_FILES:
        shutil.copyfile(deliv / name, demo_dir / name)

    v = data.get("verdict") or {}
    print(f"{BARCODE}: {v.get('status')} · {result.length:,} bp · {data.get('assembler')}")
    print(f"wrote {EXAMPLE / 'demo_report.html'} and {len(DEMO_FILES)} files in {demo_dir}")
    if not args.work:
        shutil.rmtree(work, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

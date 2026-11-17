#!/usr/bin/env python
"""The portal's per-sample report step on a finished ``auto`` run, timed, for a like-for-like
comparison with EPI2ME, whose run includes its report.

For each barcode this does what the portal does when a sample's job ends
(``plasvalidate.jobs._flush_deliverables``): export (final FASTA, GenBank, map, provenance),
the kept read support, the second plasmid, then the report's data and its self-contained
HTML. Barcodes run in a pool of N processes, as the portal's workers. The deliverables go to
OUT/run1/<barcode>/ and the timings to OUT/report_phase.json.

    python scripts/benchmark/report_phase.py RUN_DIR OUT_DIR [N]

RUN_DIR is an ``auto`` run folder (each barcode's own run is in RUN_DIR/barcodes/<bc>).
run_benchmark.py --reports N runs this after each flow cell and counts it in the wall time.
"""

from __future__ import annotations

import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path
from types import SimpleNamespace

_OUT: Path | None = None


def one(args: tuple[str, str]) -> dict:
    run, bc = Path(args[0]), args[1]
    from plasvalidate import jobs
    jobs.settings.user_deliverables_dir = lambda owner: _OUT        # OUT/run1/<bc>
    sample = SimpleNamespace(run=SimpleNamespace(owner_id=0), run_id=1, id=1,
                             barcode=bc, alias=bc)
    sub = run / "barcodes" / bc
    t0, c0 = time.monotonic(), time.process_time()
    deliv = jobs._flush_deliverables(sub if sub.is_dir() else run, sample, None)
    html = deliv / "report.html"
    return {"barcode": bc, "total_s": round(time.monotonic() - t0, 3),
            "cpu_s": round(time.process_time() - c0, 3),
            "report_bytes": html.stat().st_size if html.exists() else 0}


def _init(out: str) -> None:
    global _OUT
    _OUT = Path(out)


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    run, out = Path(argv[0]).resolve(), Path(argv[1]).resolve()
    n = int(argv[2]) if len(argv) > 2 else 12
    out.mkdir(parents=True, exist_ok=True)
    bcs = sorted(p.name for p in (run / "barcodes").iterdir() if p.is_dir())
    t = time.monotonic()
    with Pool(n, initializer=_init, initargs=(str(out),)) as pool:
        rows = pool.map(one, [(str(run), bc) for bc in bcs], chunksize=1)
    wall = time.monotonic() - t
    written = sum(1 for r in rows if r["report_bytes"])
    (out / "report_phase.json").write_text(
        json.dumps({"run": str(run), "processes": n, "wall_s": round(wall, 3), "rows": rows},
                   indent=1), encoding="utf-8")
    print(f"report phase: {len(rows)} samples, {written} reports, in {wall:.1f} s wall")
    return 0 if written == len(rows) else 1


if __name__ == "__main__":
    sys.exit(main())

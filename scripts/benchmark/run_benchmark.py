#!/usr/bin/env python
"""Run the PlasValidate benchmark on the ONT plasmid_2025.04 dataset and score it.

For each flow cell and preset this runs `validation_engine auto` on the flow cell's reads,
compares the result with EPI2ME's published outputs (`validation_engine benchmark`), scores
both against the design references (score_design.py, the strict circular exact-match scorer)
and writes everything under OUT:

  out_<FC>_<preset>/          the auto run
  log_<FC>_<preset>.log       its full log
  benchmark_<FC>_<preset>.tsv PlasValidate vs EPI2ME, per sample
  design_<FC>_<preset>.txt    PlasValidate and EPI2ME vs design, per sample
  run.log                     one line per step, with wall time
  summary.tsv                 correct-vs-design totals per preset
  reports_<FC>_<preset>/      with --reports: the portal's per-sample deliverables and HTML
                              reports, timed (report_phase.py) and counted in the wall time

--annotate-cache-root DIR gives every flow cell its own empty annotation cache
(DIR/<FC>_<preset>), so no flow cell reuses the annotations an earlier one made: every
sample is annotated afresh. (--annotate-cache-dir after -- is one cache for all four.)

The run uses the code in this checkout: the engine runs in the repo root, which is also first
on PYTHONPATH (`python -m` puts the working folder first, so started from inside another
checkout it ran that checkout's code). The log names the engine folder and commit the runs
load, and the script stops if that isn't this checkout's.
See scripts/benchmark/README.md for the exact settings behind the published numbers.

usage:
  python scripts/benchmark/run_benchmark.py --data ONT_DATA --out OUT
         [--flow-cell FBC24981 ...] [--preset default] [--preset thorough_legacy]
         [--assembler NAME] [--fallback-assembler NAME] [--workers 12] [--threads 1]
         [--flye-max-gb 16] [--basecalls sup] [--keep-intermediates] [--dry-run]
         [--reports 12] [--annotate-cache-root DIR] [-- EXTRA AUTO ARGS]

ONT_DATA is the dataset root: basecalls/<model>/<flow cell>/ holds the reads,
analysis/inputs/{sample_sheet.csv,references/full_reference/} the sheet and designs, and
analysis/outputs/outputs/<model>/<flow cell>/ EPI2ME's outputs.
"""

from __future__ import annotations

import argparse
import os
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
FLOW_CELLS = ["FBC24981", "FBC27737", "FBC27807", "FBC27848"]
# "default" is the engine's defaults, the one configuration PlasValidate ships. The legacy
# presets reproduce earlier published settings so a run can be set beside those numbers:
# "thorough_legacy" is the default as published up to 1.0, when it assembled only from 0.8 of
# the target coverage (48x) rather than 0.4 (24x), and "fast_legacy" the old 3-subsample fast.
# "fast" is the engine's own Fast preset (1.3.1, validation_engine.config.PRESETS).
PRESETS = {
    "default": [],
    "fast": ["--preset", "fast"],
    "thorough_legacy": ["--min-coverage-frac", "0.8"],
    "fast_legacy": ["--subsamples", "3", "--max-subsamples", "3", "--min-coverage-frac", "0.8"],
}
# Bulky intermediates removed after scoring (reads copies, Medaka's BAM and probabilities);
# the results, summaries and timings stay.
PRUNE_GLOBS = ["barcodes/*/01_concat/*.fastq*", "barcodes/*/03_trim/*.fastq*",
               "barcodes/*/*/calls_to_draft.bam*", "barcodes/*/*/*/calls_to_draft.bam*",
               "barcodes/*/*/consensus_probs.hdf", "barcodes/*/*/*/consensus_probs.hdf",
               # a second plasmid's own run (16_second/barcodes/<bc>_2, 1.2 #42)
               "barcodes/*/16_second/barcodes/*/01_concat/*.fastq*",
               "barcodes/*/16_second/barcodes/*/03_trim/*.fastq*",
               "barcodes/*/16_second/barcodes/*/*/calls_to_draft.bam*",
               "barcodes/*/16_second/barcodes/*/*/*/calls_to_draft.bam*",
               "barcodes/*/16_second/barcodes/*/*/consensus_probs.hdf",
               "barcodes/*/16_second/barcodes/*/*/*/consensus_probs.hdf"]


def paths(data: Path, model: str, fc: str) -> dict[str, Path]:
    inputs = data / "analysis" / "inputs"
    return {
        "reads": data / "basecalls" / model / fc,
        "epi2me": data / "analysis" / "outputs" / "outputs" / model / fc,
        "sheet": inputs / "sample_sheet.csv",
        "refs": inputs / "references" / "full_reference",
    }


def auto_command(py: str, reads: Path, out: Path, preset: str, a) -> list[str]:
    cmd = [py, "-m", "validation_engine", "-p", str(a.workers), "auto", str(reads),
           "-o", str(out), "--threads", str(a.threads), "--no-progress",
           "--flye-max-gb", str(a.flye_max_gb), *PRESETS[preset]]
    if a.assembler:
        cmd += ["--assembler", a.assembler]
    if a.fallback_assembler:
        cmd += ["--fallback-assembler", a.fallback_assembler]
    return cmd + list(a.extra)


def benchmark_command(py: str, run: Path, p: dict, tsv: Path) -> list[str]:
    return [py, "-m", "validation_engine", "benchmark", "--run", str(run),
            "--epi2me", str(p["epi2me"]), "--sample-sheet", str(p["sheet"]),
            "-o", str(tsv), "--no-progress"]


def _children_cpu() -> float:
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def _commit(repo: Path = REPO) -> str:
    """The checkout's short commit, with "+changes" when its tracked files differ from it."""
    if not (repo / ".git").exists():
        return "unknown"
    r = subprocess.run(["git", "-C", str(repo), "rev-parse", "--short", "HEAD"],
                       capture_output=True, text=True)
    if not r.stdout.strip():
        return "unknown"
    changed = subprocess.run(["git", "-C", str(repo), "status", "--porcelain", "--untracked-files=no"],
                             capture_output=True, text=True).stdout.strip()
    return r.stdout.strip() + ("+changes" if changed else "")


def engine_loaded(py: str, env: dict) -> Path:
    """The validation_engine folder the runs load, asked the way they run (in the repo root,
    with their environment)."""
    r = subprocess.run([py, "-c", "import validation_engine; print(validation_engine.__file__)"],
                       cwd=REPO, env=env, capture_output=True, text=True, check=True)
    return Path(r.stdout.strip()).resolve().parent


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", type=Path, required=True, help="plasmid_2025.04 dataset root")
    ap.add_argument("--out", type=Path, required=True, help="where runs and scores go")
    ap.add_argument("--flow-cell", action="append", dest="flow_cells",
                    help=f"repeatable (default: all four: {' '.join(FLOW_CELLS)})")
    ap.add_argument("--preset", action="append", choices=list(PRESETS), dest="presets",
                    help="repeatable (default: default)")
    ap.add_argument("--assembler", help="passed to auto (default: the engine's default)")
    ap.add_argument("--fallback-assembler", help="passed to auto")
    ap.add_argument("--workers", type=int, default=12, help="auto -p (default: %(default)s)")
    ap.add_argument("--threads", type=int, default=1, help="auto --threads (default: %(default)s)")
    ap.add_argument("--flye-max-gb", type=float, default=16, help="default: %(default)s")
    ap.add_argument("--basecalls", default="sup", help="basecalling model dir (default: sup)")
    ap.add_argument("--keep-intermediates", action="store_true",
                    help="don't prune read copies and Medaka BAMs after scoring")
    ap.add_argument("--dry-run", action="store_true", help="print the commands, run nothing")
    ap.add_argument("--reports", type=int, default=0, metavar="N",
                    help="after each flow cell, build the portal's per-sample deliverables and "
                         "HTML reports in N processes (report_phase.py), counted in its wall time")
    ap.add_argument("--annotate-cache-root", type=Path, default=None, metavar="DIR",
                    help="an empty annotation cache per flow cell, DIR/<FC>_<preset> (emptied "
                         "first), so every sample is annotated afresh")
    ap.add_argument("extra", nargs="*", help="after --: extra arguments for auto")
    a = ap.parse_args(argv)
    a.data, a.out = a.data.resolve(), a.out.resolve()   # the engine runs in the repo root

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import score_design                                  # the scorer beside this script

    py = sys.executable
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(
        filter(None, [str(REPO), os.environ.get("PYTHONPATH")])))
    fcs = a.flow_cells or FLOW_CELLS
    presets = a.presets or ["default"]
    if not a.dry_run:
        a.out.mkdir(parents=True, exist_ok=True)
    log = a.out / "run.log"

    def note(msg: str) -> None:
        line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
        print(line, flush=True)
        if not a.dry_run:
            with open(log, "a", encoding="utf-8") as fh:
                fh.write(line + "\n")

    engine = engine_loaded(py, env)
    if engine != REPO / "validation_engine":
        print(f"the engine loads from {engine}, not this checkout ({REPO}): stopping",
              file=sys.stderr)
        return 2
    note(f"START benchmark on {_commit()} (engine {engine}, assembler={a.assembler or 'default'}, "
         f"workers={a.workers}, threads={a.threads})")
    totals: dict[str, list[int]] = {}
    for fc in fcs:
        p = paths(a.data, a.basecalls, fc)
        for preset in presets:
            run = a.out / f"out_{fc}_{preset}"
            auto = auto_command(py, p["reads"], run, preset, a)
            cache = None
            if a.annotate_cache_root:
                cache = a.annotate_cache_root.resolve() / f"{fc}_{preset}"
                auto += ["--annotate-cache-dir", str(cache)]
            reports = a.out / f"reports_{fc}_{preset}"
            report_cmd = [py, str(Path(__file__).resolve().parent / "report_phase.py"),
                          str(run), str(reports), str(a.reports)]
            bench = benchmark_command(py, run, p, a.out / f"benchmark_{fc}_{preset}.tsv")
            if a.dry_run:
                print(" ".join(auto))
                if a.reports:
                    print(" ".join(report_cmd))
                print(" ".join(bench))
                continue
            shutil.rmtree(run, ignore_errors=True)
            shutil.rmtree(reports, ignore_errors=True)
            if cache is not None:
                shutil.rmtree(cache, ignore_errors=True)
                cache.mkdir(parents=True)
            with open(a.out / f"log_{fc}_{preset}.log", "a", encoding="utf-8") as lf:
                note(f"{fc}/{preset} START" + (f" (empty annotation cache {cache})" if cache else ""))
                t0, c0 = time.time(), _children_cpu()
                rc = subprocess.run(auto, cwd=REPO, env=env, stdout=lf,
                                    stderr=subprocess.STDOUT).returncode
                wall, cpu = time.time() - t0, _children_cpu() - c0
                if a.reports:
                    # the portal builds each sample's report when its job ends; here they are
                    # built after the whole flow cell, which is slightly pessimistic
                    rrc = subprocess.run(report_cmd, cwd=REPO, env=env, stdout=lf,
                                         stderr=subprocess.STDOUT).returncode
                    rwall, rcpu = time.time() - t0 - wall, _children_cpu() - c0 - cpu
                    note(f"{fc}/{preset} done rc={rc} in {wall + rwall:.0f} s wall, "
                         f"{cpu + rcpu:.0f} s CPU (pipeline {wall:.0f} s wall, {cpu:.0f} s CPU; "
                         f"reports rc={rrc} {rwall:.0f} s wall, {rcpu:.0f} s CPU)")
                else:
                    note(f"{fc}/{preset} done rc={rc} in {wall:.0f} s wall, {cpu:.0f} s CPU")
                subprocess.run(bench, cwd=REPO, env=env, stdout=lf, stderr=subprocess.STDOUT)
            text = score_design.score(run, p["epi2me"], p["sheet"], p["refs"], label=a.basecalls)
            (a.out / f"design_{fc}_{preset}.txt").write_text(text, encoding="utf-8")
            ours = next(ln for ln in text.splitlines() if ln.startswith("PlasValidate CORRECT"))
            epi = next(ln for ln in text.splitlines() if ln.startswith("EPI2ME CORRECT"))
            num = lambda ln: [int(x) for x in ln.split(":")[1].strip().split("/")]   # noqa: E731
            t = totals.setdefault(preset, [0, 0, 0])
            t[0] += num(ours)[0]
            t[1] += num(epi)[0]
            t[2] += num(ours)[1]
            note(f"{fc}/{preset} SCORED -> {ours} | {epi}")
            if not a.keep_intermediates:
                for pattern in PRUNE_GLOBS:
                    for f in run.glob(pattern):
                        f.unlink(missing_ok=True)
    if not a.dry_run and totals:
        with open(a.out / "summary.tsv", "w", encoding="utf-8") as fh:
            fh.write("preset\tplasvalidate_correct\tepi2me_correct\tsamples\n")
            for preset, (ours, epi, n) in totals.items():
                fh.write(f"{preset}\t{ours}\t{epi}\t{n}\n")
                note(f"TOTAL {preset}: PlasValidate {ours}/{n}, EPI2ME {epi}/{n}")
    note("ALL DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())

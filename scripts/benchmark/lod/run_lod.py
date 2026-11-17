#!/usr/bin/env python
"""Run the limits-of-detection grid: mixtures of real reads (mix.py) through the engine.

Each run builds one sample (mix.build), runs the engine on it end to end and appends one JSON
line to ``<out>/results.jsonl`` (or ``--results``): the run's settings, what was admixed, the
verdict and reasons, which checks flagged it (and which at FAIL level), whether the delivered
sequence is clone A or the edited version, and the engine it ran on. The file is resumable:
ids already in it are skipped.

The engine is the ``validation_engine`` under ``--engine-root`` (default: this checkout), put
first on ``sys.path``, run in-process (``pipeline.run_barcode`` and ``qc.run``, which skips the
run-level cross-check), or with ``--via-cli`` as ``python -m validation_engine -p 1 auto``.
Medaka runs on the CPU (``CUDA_VISIBLE_DEVICES`` is emptied) unless ``--allow-gpu``: twelve
Medakas on an 8 GB GPU ran out of its memory, and the CPU gives the same sequences.

    python scripts/benchmark/lod/run_lod.py release --data ONT_DATA --out OUT \
        [--engine-root DIR] [--scratch DIR] [-j 12] [--seeds 0-4]
    modes: pilot (48 runs, for timing), release (the 4,410 runs behind Table 3),
           extension (snp and mixed3 at 0.5-5%, 720 runs), cli-check (60 release runs
           through the command line; give --via-cli and a separate --results),
           second-version (the release runs of the five edited kinds at 15% and up: 2,700)

Every run also records the second version the engine built (1.3.4): whether
``<barcode>.second_version.fasta`` was written (the file export names
``<alias>.second_version.fasta``), its status and share, and whether it is exactly, round the
circle, the other version: the planted edit when the delivered sequence is the design, the
design when it is the edit (None when the delivered sequence is neither). ``--limit N`` runs only
the first N still to run, for a smoke test.
"""

from __future__ import annotations

import argparse
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import mix  # noqa: E402

_CTX: dict = {}


def classify(reasons: str) -> dict:
    """Which checks a run's reasons name (WARN or FAIL). The first four are the F3 harness's
    own, unchanged, so old results score the same; ``minority_clone`` is the co-segregation
    check (1.2 #8)."""
    r = reasons.lower()
    return {"second_plasmid": ("not a single plasmid" in r or "possible second plasmid" in r),
            "second_version": ("possible second version" in r or "most reads disagree" in r),
            "mixed_clone": "mixed clone" in r,
            "structural": "structural variant" in r,
            "minority_clone": "possible minority clone" in r}


def classify_fail(failures: list[str]) -> dict:
    """The same checks, counted only when they FAIL the sample."""
    r = "; ".join(failures).lower()
    return {"second_plasmid_fail": "not a single plasmid" in r,
            "second_version_fail": "most reads disagree" in r,
            "mixed_clone_fail": "mixed clone:" in r,
            "structural_fail": "structural variant" in r,
            "minority_clone_fail": "possible minority clone" in r}


def parse_seeds(text: str) -> list[int]:
    out: set[int] = set()
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out.update(range(int(a), int(b) + 1))
        else:
            out.add(int(part))
    return sorted(out)


def jobs_for(mode: str, seeds: list[int]) -> list[dict]:
    if mode == "pilot":
        return mix.release_jobs(seeds)[:48]
    if mode == "release":
        return mix.release_jobs(seeds)
    if mode == "extension":
        return mix.extension_jobs(seeds)
    if mode == "cli-check":
        return random.Random(60).sample(mix.release_jobs(seeds), 60)
    if mode == "second-version":
        return [j for j in mix.release_jobs(seeds) if j["kind"] in mix.EDITED
                and j["frac"] >= 0.15]
    raise ValueError(mode)


def second_version(folders: list[Path], final: str, design: str, variant: str | None) -> dict:
    """What the engine built as the second version (steps/second_version.py), from the first
    of *folders* (a ``16_second``) that has its summary: the file's existence, the status and
    share, and whether it is exactly the other version (see the module docstring)."""
    from validation_engine import benchmark as B
    from validation_engine.steps import second_version as V
    out = {"second_version_file": False, "second_version_status": "",
           "second_version_share": None, "second_version_exact": None}
    for folder in folders:
        row = V.read_summary(folder / V.SUMMARY_FILENAME).get("barcode01")
        if row is None:
            continue
        out["second_version_status"] = row.get("status", "")
        share = row.get("share", "")
        out["second_version_share"] = float(share) if share else None
        fa = folder / f"barcode01{V.FASTA_SUFFIX}"
        out["second_version_file"] = fa.is_file()
        other = (variant if final and B.exact_match(final, design) else
                 design if final and variant and B.exact_match(final, variant) else None)
        if fa.is_file() and other is not None:
            out["second_version_exact"] = B.exact_match((B._longest_seq(fa) or "").upper(),
                                                        other)
        break
    return out


def engine_info(root: Path) -> dict:
    def git(*args):
        r = subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True)
        return r.stdout.strip() if r.returncode == 0 else ""
    import validation_engine
    commit = git("rev-parse", "HEAD")
    status = git("status", "--porcelain", "--untracked-files=no")
    cuda = os.environ.get("CUDA_VISIBLE_DEVICES")
    return {"engine": commit[:7] or "unknown", "engine_commit": commit or "unknown",
            "engine_dirty": bool(status), "engine_version": validation_engine.__version__,
            "medaka_backend": "cpu" if cuda == "" else "gpu if available"}


def _init(ctx: dict) -> None:
    _CTX.update(ctx)
    sys.path.insert(0, ctx["engine_root"])
    mix.configure(Path(ctx["data"]))


def _final_in_process(sub: Path) -> str:
    for d in ("10b_polish", "10_reorient", "09_polish"):
        f = sub / d / "barcode01.fasta"
        if f.exists():
            return "".join(ln.strip() for ln in open(f) if not ln.startswith(">")).upper()
    return ""


def _run_cli(work: Path) -> tuple[str, str, list[str] | None, str]:
    """(verdict, reasons, failures or None, final sequence) from the command line."""
    from validation_engine import benchmark as B
    run = work / "run"
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(
        filter(None, [_CTX["engine_root"], os.environ.get("PYTHONPATH")])))
    subprocess.run([sys.executable, "-m", "validation_engine", "-p", "1", "auto",
                    str(work / "raw"), "-o", str(run), "--threads", "1", "--no-progress"],
                   env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
    verdict, reasons = "none", ""
    tsv = run / "qc_summary.tsv"
    if tsv.is_file():
        import csv
        with open(tsv, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["barcode"] == "barcode01":
                    verdict, reasons = row["verdict"], row["reasons"]
    f = B._find_our_final(run, "barcode01")
    final = (B._longest_seq(f) or "").upper() if f else ""
    return verdict, reasons, None, final


def one(p: dict) -> dict:
    from validation_engine import benchmark as B
    rid = mix.run_id(p)
    work = Path(_CTX["scratch"]) / rid
    shutil.rmtree(work, ignore_errors=True)
    t0 = time.perf_counter()
    try:
        reads, adm = mix.build(p)
        raw = work / "raw" / "barcode01"
        raw.mkdir(parents=True)
        with open(raw / "reads.fastq", "w") as fh:
            for name, s, q in reads:
                fh.write(f"@{name}\n{s}\n+\n{q}\n")
        if _CTX["via_cli"]:
            verdict, reasons, failures, final = _run_cli(work)
        else:
            from validation_engine import pipeline, qc
            from validation_engine.config import PipelineConfig
            sub = work / "sub"
            pipeline.run_barcode("barcode01", raw, sub, PipelineConfig(threads=1))
            recs = qc.run(sub)
            rec = recs[0] if recs else None
            final = _final_in_process(sub)
            verdict = rec.verdict if rec else "none"
            reasons = "; ".join(rec.reasons) if rec else ""
            failures = list(rec.failures) if rec else []
        des = mix.design(p["clone"])
        var = mix.variant(p["clone"], p["kind"]) if p["kind"] in mix.EDITED else None
        out = dict(p, id=rid, **adm, engine=_CTX["engine"], verdict=verdict, reasons=reasons,
                   length=len(final), exact_A=bool(final) and B.exact_match(final, des),
                   exact_variant=bool(final and var) and B.exact_match(final, var),
                   secs=round(time.perf_counter() - t0, 1), **classify(reasons))
        out.update(second_version([work / "sub" / "16_second", work / "run" / "16_second"],
                                  final, des, var))
        if failures is not None:
            out.update(classify_fail(failures), n_failures=len(failures))
        out.update({k: _CTX[k] for k in ("engine_commit", "engine_dirty", "engine_version",
                                         "medaka_backend")},
                   route="cli" if _CTX["via_cli"] else "in-process")
    except Exception as exc:
        out = dict(p, id=rid, engine=_CTX["engine"], error=f"{type(exc).__name__}: {exc}",
                   trace=traceback.format_exc()[-800:],
                   secs=round(time.perf_counter() - t0, 1))
    finally:
        if not _CTX["keep"]:
            shutil.rmtree(work, ignore_errors=True)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("mode", choices=("pilot", "release", "extension", "cli-check",
                                     "second-version"))
    ap.add_argument("--data", type=Path, required=True, help="plasmid_2025.04 dataset root")
    ap.add_argument("--out", type=Path, required=True, help="results and progress go here")
    ap.add_argument("--results", type=Path, help="JSONL to append to (default: OUT/results.jsonl)")
    ap.add_argument("--scratch", type=Path, default=Path(tempfile.gettempdir()),
                    help="per-run working folders (default: %(default)s)")
    ap.add_argument("--engine-root", type=Path, default=REPO,
                    help="the checkout whose validation_engine runs (default: this one)")
    ap.add_argument("-j", "--jobs", type=int, default=12, help="processes (default: 12)")
    ap.add_argument("--seeds", default="0-4", help="seeds, e.g. 0-4 or 0-9 (default: %(default)s)")
    ap.add_argument("--via-cli", action="store_true",
                    help="run python -m validation_engine -p 1 auto, not in-process")
    ap.add_argument("--allow-gpu", action="store_true", help="don't empty CUDA_VISIBLE_DEVICES")
    ap.add_argument("--keep", action="store_true", help="keep each run's working folder")
    ap.add_argument("--limit", type=int, help="run only the first N still to run (a smoke test)")
    a = ap.parse_args(argv)
    if not a.allow_gpu:
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
    root = a.engine_root.resolve()
    if not (root / "validation_engine" / "__init__.py").is_file():
        ap.error(f"no validation_engine under {root}")
    sys.path.insert(0, str(root))
    mix.configure(a.data)
    a.out.mkdir(parents=True, exist_ok=True)
    results = a.results or a.out / "results.jsonl"
    scratch = a.scratch / f"lod_{os.getpid()}"
    scratch.mkdir(parents=True, exist_ok=True)
    ctx = dict(engine_info(root), engine_root=str(root), data=str(a.data),
               scratch=str(scratch), via_cli=a.via_cli, keep=a.keep)
    jobs = jobs_for(a.mode, parse_seeds(a.seeds))
    done = set()
    if results.exists():
        with open(results) as fh:
            done = {json.loads(ln)["id"] for ln in fh if ln.strip()}
    todo = [j for j in jobs if mix.run_id(j) not in done]
    n_done = len(jobs) - len(todo)
    if a.limit is not None:
        todo = todo[:a.limit]
    progress = a.out / "progress.log"
    with open(progress, "a") as pl:
        pl.write(f"[{time.strftime('%F %T')}] {a.mode}: {len(todo)} to run ({n_done}"
                 f" done) on {a.jobs} processes, engine {ctx['engine']} "
                 f"({ctx['engine_version']}{', dirty' if ctx['engine_dirty'] else ''}), "
                 f"Medaka {ctx['medaka_backend']}, {'cli' if a.via_cli else 'in-process'}\n")
    t0 = time.time()
    with Pool(a.jobs, initializer=_init, initargs=(ctx,), maxtasksperchild=20) as pool_, \
            open(results, "a") as fh:
        for i, r in enumerate(pool_.imap_unordered(one, todo), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            if i % 20 == 0 or i == len(todo) or a.mode == "pilot":
                el = time.time() - t0
                with open(progress, "a") as pl:
                    pl.write(f"[{time.strftime('%H:%M:%S')}] {a.mode} {i}/{len(todo)} elapsed "
                             f"{el / 60:.0f} min, eta {el / i * (len(todo) - i) / 60:.0f} min"
                             f"{' ERROR ' + r['id'] if r.get('error') else ''}\n")
    shutil.rmtree(scratch, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

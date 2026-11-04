#!/usr/bin/env python3
"""PlasValidate's self-test: run the bundled sample and check the result is the known one.

Inside the image it is ``plasvalidate-selftest`` (``docker run --rm --network none IMAGE
selftest``); on a host with the conda environment it runs the same way from the checkout:

    python packaging/docker/selftest.py [--portal] [--threads 2] [--keep] [--workdir DIR]

It stages the bundled reads (``plasvalidate/example_data/sample/barcode01.sample.fastq.gz``,
the regression panel's ``example`` sample) as ``barcode01/`` in a temporary folder, runs

    validation-engine -p 1 auto <in> -o <out> --threads 2 --no-progress --offline

and checks, printing one line each:

- the run finished, with the verdict PASS, 6,361 bp, and the delivered sequence's sha256
  equal to the golden value (the same on CPU and GPU, scripts/regression/golden.tsv);
- at least one feature annotated (pLannotate's databases are there and work);
- no Medaka model was downloaded (every model it needed was already installed);
- ``validation-engine --version`` names the image's version (PLASVALIDATE_IMAGE_VERSION,
  recorded when the image was built; skipped when there is none);
- with ``--portal``: ``plasvalidate serve`` starts, with its private Redis and a throwaway
  data folder, and ``/health/ready`` answers 200.

Exits 0 when every check passes, 1 when one fails, and 2 when it could not run at all.
``--check-run DIR`` checks an existing run folder instead of running one.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import importlib.util
import os
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
from pathlib import Path

EXPECTED_SHA256 = "728f92f1b9a1badbf674ad45a2ad2cd71ecaf075b3f1d3d23fcde7e25980a4bc"
EXPECTED_LENGTH = 6361
EXPECTED_VERDICT = "PASS"
BARCODE = "barcode01"
SAMPLE_NAME = "barcode01.sample.fastq.gz"
# what Medaka says when a model it needs isn't installed and can't be fetched
_MEDAKA_MISSING = re.compile(r"is not already installed|could not be downloaded|"
                             r"model file for \S+ is not installed", re.I)


class CouldNotRun(Exception):
    """The self-test could not run (exit 2), as opposed to a check failing (exit 1)."""


def _command(name: str, module: str) -> list[str]:
    """The console script if it is on PATH, else ``python -m <module>``."""
    found = shutil.which(name)
    return [found] if found else [sys.executable, "-m", module]


def bundled_sample() -> Path:
    spec = importlib.util.find_spec("plasvalidate")
    if spec is None or not spec.submodule_search_locations:
        raise CouldNotRun("the plasvalidate package is not installed")
    path = Path(list(spec.submodule_search_locations)[0]) / "example_data" / "sample" / SAMPLE_NAME
    if not path.is_file():
        raise CouldNotRun(f"the bundled sample is missing ({SAMPLE_NAME})")
    return path


def model_files() -> set[str]:
    """Every file in Medaka's model folders (to see whether a run added one)."""
    try:
        import medaka.options as mo
        stores = list(mo.model_stores)
    except Exception:                                    # noqa: BLE001 - checked another way
        return set()
    out = set()
    for d in stores:
        p = Path(d)
        if p.is_dir():
            out |= {str(f) for f in p.iterdir()}
    return out


def final_sequence(run: Path) -> str:
    """The delivered sequence of the sample, upper case ("" when there is none)."""
    try:
        from validation_engine.export import _final_fasta
        fa = _final_fasta(run / "barcodes" / BARCODE, BARCODE)
    except Exception:                                    # noqa: BLE001 - fall back to a search
        fa = None
        for d in ("10b_polish", "10_reorient", "09_polish"):
            f = run / "barcodes" / BARCODE / d / f"{BARCODE}.fasta"
            if f.is_file():
                fa = f
                break
    if not fa or not Path(fa).is_file():
        return ""
    return "".join(ln.strip() for ln in Path(fa).read_text().splitlines()
                   if not ln.startswith(">")).upper()


def qc_row(run: Path) -> dict:
    tsv = run / "qc_summary.tsv"
    if not tsv.is_file():
        return {}
    with open(tsv, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("barcode") == BARCODE:
                return row
    return {}


def check_run(run: Path, log_text: str, models_added: set[str]) -> list[tuple[str, bool, str]]:
    """``(check, passed, detail)`` for a finished run folder."""
    row = qc_row(run)
    seq = final_sequence(run)
    sha = hashlib.sha256(seq.encode()).hexdigest() if seq else "none"
    verdict = row.get("verdict", "none")
    try:
        features = int(row.get("features") or 0)
    except ValueError:
        features = 0
    missing = _MEDAKA_MISSING.search(log_text or "")
    return [
        ("run finished", bool(row), "qc_summary.tsv written" if row else "no qc_summary.tsv"),
        (f"verdict {EXPECTED_VERDICT}", verdict == EXPECTED_VERDICT,
         verdict + (f": {row.get('reasons')}" if row.get("reasons") else "")),
        (f"length {EXPECTED_LENGTH:,} bp", len(seq) == EXPECTED_LENGTH, f"{len(seq):,} bp"),
        ("sequence as golden", sha == EXPECTED_SHA256, f"sha256 {sha[:16]}..."),
        ("features annotated", features >= 1, f"{features} feature(s)"),
        ("no Medaka model downloaded", not models_added and not missing,
         ("none" if not models_added and not missing
          else (", ".join(sorted(Path(m).name for m in models_added))
                or missing.group(0)))),
    ]


def check_version(engine: list[str], expected: str) -> tuple[str, bool | None, str]:
    try:
        out = subprocess.run([*engine, "--version"], capture_output=True, text=True,
                             timeout=300)
    except (OSError, subprocess.SubprocessError) as exc:
        raise CouldNotRun(f"validation-engine did not start: {exc}") from exc
    got = (out.stdout or out.stderr).strip()
    if not expected:
        return ("version as the image's", None, f"{got} (no image version recorded)")
    return ("version as the image's", got.split()[-1:] == [expected],
            f"{got}, image {expected}")


def _free_port() -> int:
    with contextlib.closing(socket.socket(socket.AF_INET, socket.SOCK_STREAM)) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def check_portal(plasvalidate: list[str], work: Path, timeout: float) -> tuple[str, bool, str]:
    """Start ``plasvalidate serve`` on a free local port with its own data folder and wait for
    /health/ready."""
    port = _free_port()
    data = work / "portal-data"
    data.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PLASVALIDATE_DATA_DIR=str(data),
               PLASVALIDATE_SCRATCH_DIR=str(data / "scratch"))
    env.pop("REDIS_URL", None)                 # its own private Redis
    env.pop("DATABASE_URL", None)
    log = open(work / "portal.log", "w")
    try:
        proc = subprocess.Popen([*plasvalidate, "serve", "--host", "127.0.0.1", "--port",
                                 str(port), "--web-workers", "1", "--pipeline-workers", "1"],
                                env=env, stdout=log, stderr=subprocess.STDOUT,
                                start_new_session=True)
    except OSError as exc:
        log.close()
        raise CouldNotRun(f"plasvalidate serve did not start: {exc}") from exc
    url = f"http://127.0.0.1:{port}/health/ready"
    detail = "no answer"
    ok = False
    try:
        t0 = time.time()
        while time.time() - t0 < timeout:
            if proc.poll() is not None:
                detail = f"serve exited ({proc.returncode})"
                break
            try:
                with urllib.request.urlopen(url, timeout=5) as r:
                    ok = r.status == 200
                    detail = f"{r.status} after {time.time() - t0:.0f} s"
                    break
            except urllib.error.HTTPError as e:
                detail = f"{e.code}"
            except (urllib.error.URLError, OSError):
                pass
            time.sleep(1)
    finally:
        if proc.poll() is None:
            with contextlib.suppress(ProcessLookupError):
                os.killpg(proc.pid, 15)
            try:
                proc.wait(timeout=30)
            except subprocess.TimeoutExpired:
                with contextlib.suppress(ProcessLookupError):
                    os.killpg(proc.pid, 9)
        log.close()
    return ("portal /health/ready", ok, detail)


def run_sample(engine: list[str], sample: Path, work: Path, threads: int,
               extra: list[str]) -> tuple[Path, str, set[str]]:
    inp = work / "in" / BARCODE
    inp.mkdir(parents=True, exist_ok=True)
    shutil.copy(sample, inp / SAMPLE_NAME)
    out = work / "out"
    before = model_files()
    cmd = [*engine, "-p", "1", "auto", str(work / "in"), "-o", str(out), "--threads",
           str(threads), "--no-progress", "--offline", *extra]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True)
    except OSError as exc:
        raise CouldNotRun(f"validation-engine did not start: {exc}") from exc
    log = (proc.stdout or "") + (proc.stderr or "")
    (work / "selftest.log").write_text(log, encoding="utf-8")
    if proc.returncode != 0 and not (out / "qc_summary.tsv").is_file():
        tail = " | ".join(log.strip().splitlines()[-3:])
        raise CouldNotRun(f"validation-engine auto exited {proc.returncode}: {tail}")
    return out, log, model_files() - before


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--portal", action="store_true", help="also start the portal")
    ap.add_argument("--threads", type=int, default=2, help="auto --threads (default: 2)")
    ap.add_argument("--workdir", type=Path, help="work here (default: a temporary folder)")
    ap.add_argument("--keep", action="store_true", help="keep the work folder")
    ap.add_argument("--engine", help="the validation-engine command (default: on PATH, "
                                     "else python -m validation_engine)")
    ap.add_argument("--plasvalidate", help="the plasvalidate command (default: likewise)")
    ap.add_argument("--sample", type=Path, help="the reads (default: the bundled sample)")
    ap.add_argument("--expect-version", default=os.environ.get("PLASVALIDATE_IMAGE_VERSION", ""),
                    help="the version validation-engine must report (default: the image's)")
    ap.add_argument("--portal-timeout", type=float, default=120)
    ap.add_argument("--check-run", type=Path, help="check this run folder instead of running")
    ap.add_argument("extra", nargs="*", help="after --: more arguments for auto")
    a = ap.parse_args(argv)
    engine = shlex.split(a.engine) if a.engine else _command("validation-engine",
                                                             "validation_engine")
    pv = shlex.split(a.plasvalidate) if a.plasvalidate else _command("plasvalidate",
                                                                      "plasvalidate")
    work = a.workdir or Path(tempfile.mkdtemp(prefix="plasvalidate-selftest-"))
    work.mkdir(parents=True, exist_ok=True)
    results: list[tuple[str, bool | None, str]] = []
    try:
        results.append(check_version(engine, a.expect_version))
        if a.check_run:
            log_f = a.check_run / "selftest.log"
            log = log_f.read_text(encoding="utf-8") if log_f.is_file() else ""
            results += check_run(a.check_run, log, set())
        else:
            sample = a.sample or bundled_sample()
            run, log, added = run_sample(engine, sample, work, a.threads, a.extra)
            results += check_run(run, log, added)
        if a.portal:
            results.append(check_portal(pv, work, a.portal_timeout))
    except CouldNotRun as exc:
        for name, ok, detail in results:
            print(f"{'SKIP' if ok is None else 'ok  ' if ok else 'FAIL'}  {name}: {detail}")
        print(f"ERROR could not run the self-test: {exc}")
        return 2
    finally:
        if not a.keep and not a.workdir:
            shutil.rmtree(work, ignore_errors=True)
    for name, ok, detail in results:
        print(f"{'SKIP' if ok is None else 'ok  ' if ok else 'FAIL'}  {name}: {detail}")
    failed = [n for n, ok, _ in results if ok is False]
    print(f"self-test: {'FAILED, ' + ', '.join(failed) if failed else 'all checks passed'}"
          + (f" (kept in {work})" if a.keep or a.workdir else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

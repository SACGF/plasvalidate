#!/usr/bin/env python3
"""Run the engine and portal test suites in parallel, one process per test module.

    python scripts/run_tests.py            # both suites, 16 at a time
    python scripts/run_tests.py -j 8       # fewer processes
    python scripts/run_tests.py tests      # one suite (tests or tests_web)
    python scripts/run_tests.py -k crosscheck   # only modules whose name contains this

Each module runs as ``python -m unittest <module>`` in its own interpreter from the repo
root, so it imports exactly as ``unittest discover -t .`` does, and every portal module gets
its own throwaway database (tests_web/__init__.py makes one per process). Modules start
slowest first, from the timings of the previous run (kept in ~/.cache), so the long ones
don't finish last, and a module that took more than ``SPLIT_OVER`` seconds last time runs as
its separate tests (tests_web.test_queue_drain's real-queue tests each start their own Redis,
so they can). Prints one summary line, then the full output of any module that failed;
exits non-zero if any did. The environment is passed through (PYTHONDONTWRITEBYTECODE for
mutation checks, for example).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CACHE = Path.home() / ".cache" / "plasvalidate-test-timings.json"
SUITES = ("tests", "tests_web")
SPLIT_OVER = 8.0          # seconds: a module slower than this last time runs test by test


def parse(output: str) -> tuple[int, bool, int]:
    """``(tests run, passed, skipped)`` from a ``python -m unittest`` run's output."""
    ran = re.search(r"^Ran (\d+) tests?", output, re.M)
    ok = re.search(r"^OK(?: \((.*)\))?\s*$", output, re.M)
    skipped = 0
    if ok and ok.group(1):
        m = re.search(r"skipped=(\d+)", ok.group(1))
        skipped = int(m.group(1)) if m else 0
    return (int(ran.group(1)) if ran else 0), bool(ok and ran), skipped


def order(modules: list[str], timings: dict[str, float], *, size) -> list[str]:
    """Slowest first: the last run's time, or for a module not timed yet an estimate from its
    file size (about 2 s per 4 kB)."""
    return sorted(modules, key=lambda m: -timings.get(m, size(m) / 2000.0))


def tests_in(mod: str) -> list[str]:
    """``module.Class.test_name`` for every test unittest runs in *mod*, inherited ones included
    (a scan of the source missed classes that only inherit their tests: 2,235 run, not 2,243).
    Asked of a fresh interpreter, as each test then runs, so the import has no side effects here.
    Empty if the module can't be loaded; it then runs whole, and reports why."""
    code = ("import sys, unittest\n"
            "def walk(s):\n"
            "    for t in s:\n"
            "        yield from (walk(t) if isinstance(t, unittest.TestSuite) else [t])\n"
            "for t in walk(unittest.defaultTestLoader.loadTestsFromName(sys.argv[1])):\n"
            "    print(t.id())\n")
    proc = subprocess.run([sys.executable, "-c", code, mod], cwd=REPO,
                          capture_output=True, text=True)
    if proc.returncode != 0:
        return []
    return [line for line in proc.stdout.splitlines() if line.startswith(mod + ".")]


def units(modules: list[str], timings: dict[str, float], *, tests_in=tests_in) -> list[str]:
    """What to run: each module, or its separate tests when it took over SPLIT_OVER last time."""
    out = []
    for m in modules:
        split = tests_in(m) if timings.get(m, 0.0) > SPLIT_OVER else []
        out.extend(split or [m])
    return out


def _modules(suites, keyword: str | None) -> list[str]:
    out = []
    for suite in suites:
        for p in sorted((REPO / suite).glob("test_*.py")):
            mod = f"{suite}.{p.stem}"
            if not keyword or keyword in mod:
                out.append(mod)
    return out


def _module_of(unit: str) -> str:
    return ".".join(unit.split(".")[:2])


def _size(unit: str) -> int:
    return (REPO / (_module_of(unit).replace(".", "/") + ".py")).stat().st_size


def _run(mod: str) -> tuple[str, int, bool, int, float, str]:
    start = time.perf_counter()
    proc = subprocess.run([sys.executable, "-m", "unittest", mod], cwd=REPO,
                          capture_output=True, text=True)
    out = proc.stdout + proc.stderr
    n, ok, skipped = parse(out)
    return mod, n, ok and proc.returncode == 0, skipped, time.perf_counter() - start, out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("suites", nargs="*", metavar="suite", help="tests and/or tests_web (default: both)")
    ap.add_argument("-j", "--jobs", type=int, default=16)
    ap.add_argument("-k", dest="keyword", default=None)
    args = ap.parse_args(argv)
    suites = args.suites or SUITES
    unknown = [x for x in suites if x not in SUITES]
    if unknown:
        ap.error(f"unknown suite {', '.join(unknown)} (choose from {', '.join(SUITES)})")
    try:
        timings = json.loads(CACHE.read_text())
    except (OSError, ValueError):
        timings = {}
    mods = _modules(suites, args.keyword)
    if not mods:
        print("no test modules matched")
        return 1
    todo = order(units(mods, timings), timings, size=_size)

    start = time.perf_counter()
    failed, total, skipped = [], 0, 0
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = [pool.submit(_run, u) for u in todo]
        split_time: dict[str, float] = {}
        for fut in as_completed(futures):
            mod, n, ok, sk, secs, out = fut.result()
            timings[mod] = round(secs, 2)
            if mod.count(".") > 1:                  # one test of a split module
                split_time[_module_of(mod)] = split_time.get(_module_of(mod), 0.0) + secs
            total += n
            skipped += sk
            if not ok:
                failed.append((mod, out))
    wall = time.perf_counter() - start
    for m, secs in split_time.items():              # keeps a split module split next time
        timings[m] = round(secs, 2)
    try:
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        CACHE.write_text(json.dumps(timings, indent=0, sort_keys=True))
    except OSError:
        pass

    for mod, out in sorted(failed):
        print(f"\n{'=' * 70}\nFAILED {mod}\n{'=' * 70}\n{out.rstrip()}")
    status = "OK" if not failed else f"FAILED ({len(failed)} module(s): " + \
        ", ".join(m for m, _ in sorted(failed)) + ")"
    print(f"\nRan {total} tests in {len(mods)} modules in {wall:.1f}s with {args.jobs} "
          f"processes" + (f", {skipped} skipped" if skipped else "") + f"\n{status}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())

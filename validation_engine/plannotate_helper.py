"""One pLannotate process per pipeline process, for the origin search and the annotation.

Each sample started pLannotate twice: once to find its origin of replication (reorient's
canonical rotation, a 0.1 s blastn) and once to annotate it (``plannotate batch``). Each start
imports pLannotate (pandas, Biopython, Bokeh and its own modules) before doing anything, about
1 CPU-s a time, and the origin search was little else. A pipeline process now keeps one
helper instead, as it keeps a Medaka helper (steps/polish.py): the same Python, with pLannotate
imported once, sent each call as one JSON request per line and answering each on a line after
``_TAG``. An annotation runs the ``plannotate`` script on PATH inside it, with the arguments,
environment and working directory its own process would have had, so it writes the same files;
the origin search runs ``rotate_to_origin`` as its own process did.

The helper is stopped, and started again for the next call, when a call fails or it crashes
(when the process per call would have ended too), when it runs out of time (it is killed with
everything it started, as the process per call was), when the environment it started with
changes, and after ``_REQUESTS`` calls, so nothing can build up in it for long. A forked
process never uses its parent's helper: it starts its own. ``PLASVALIDATE_PLANNOTATE_HELPER=0``
goes back to a process per call, as does a ``plannotate`` on PATH that is not pLannotate's own
console script (a wrapper or a shim).
"""

from __future__ import annotations

import atexit
import json
import logging
import multiprocessing.util
import os
import queue
import shutil
import subprocess
import threading
import time
from pathlib import Path

from . import timing

log = logging.getLogger(__name__)

_ENV = "PLASVALIDATE_PLANNOTATE_HELPER"
_REQUESTS = 50
_TAG = "@@plasvalidate-plannotate "
# Set for each call and never a reason to restart: the origin search points the temp dir at a
# folder of its own, the portal at each job's scratch, and RQ names each job.
_PER_REQUEST_ENV = ("TMPDIR", "TEMP", "TMP", "RQ_JOB_ID")
# What pLannotate's console script runs (pip's and conda's entry-point template): only then is
# running the script inside the helper the same as running it as a process.
_ENTRY_POINT = ("from plannotate.main import main", "sys.exit(main())")

_HELPER = """
import json, os, runpy, sys, tempfile, threading, time, traceback
tag, parent = sys.argv[1], os.getppid()


def orphaned():                         # the process that started it has gone: so does it
    while os.getppid() == parent:
        time.sleep(1)
    os._exit(1)


threading.Thread(target=orphaned, daemon=True).start()
try:                                    # what every call imports, once
    import plannotate.main
    from plannotate import rotate_to_origin
except Exception as exc:
    unavailable = f"{type(exc).__name__}: {exc}"
else:
    unavailable = None


def use(req):
    os.environ.clear()
    os.environ.update(req["env"])
    tempfile.tempdir = None             # found again from the environment, as at start-up
    os.chdir(req["cwd"])


def batch(req):
    sys.argv = [req["script"], *req["args"]]
    try:
        runpy.run_path(req["script"], run_name="__main__")
    except SystemExit as exc:           # the exit status its own process would have had
        if exc.code in (None, 0):
            return 0
        if isinstance(exc.code, int):
            return exc.code
        print(exc.code, file=sys.stderr)
        return 1
    return 0


def origins(req):
    if unavailable is not None:
        return {"error": unavailable}
    out = []
    for seq in req["seqs"]:
        try:
            r = rotate_to_origin(seq, cores=1)
            out.append({"seq": r.rotated_seq, "ori": r.ori_name, "found": not r.fallback_used})
        except Exception as exc:
            out.append({"error": f"{type(exc).__name__}: {exc}"})
    return {"results": out}


for line in sys.stdin:
    req = json.loads(line)
    try:
        use(req)
        answer = origins(req) if "seqs" in req else {"returncode": batch(req)}
    except BaseException:
        traceback.print_exc()
        answer = {"returncode": 1}
    sys.stdout.flush()
    sys.stderr.flush()
    print(tag + json.dumps(answer), flush=True)
    if answer.get("returncode"):
        break                           # a failed call ended its own process too
"""


class HelperTimeout(Exception):
    """The call ran out of time; the helper and everything it started were killed."""


def _read_lines(proc: subprocess.Popen, lines: queue.Queue) -> None:
    with proc.stdout:
        for line in proc.stdout:
            lines.put(line)
    lines.put(None)                     # end of output


def _startup_env(env: dict) -> list:
    return sorted((k, v) for k, v in env.items() if k not in _PER_REQUEST_ENV)


class _Helper:
    """The long-lived helper for one Python, started on first use."""

    def __init__(self, python: str):
        self.python = python
        self.owner = os.getpid()
        self.proc: subprocess.Popen | None = None
        self.lines: queue.Queue = queue.Queue()
        self.started_env: list | None = None
        self.served = 0
        self.lock = threading.Lock()

    def _ready(self, env: dict) -> subprocess.Popen:
        key = _startup_env(env)
        if self.proc is not None and (self.proc.poll() is not None or key != self.started_env):
            self.stop()
        if self.proc is None:
            proc = subprocess.Popen(
                [self.python, "-c", _HELPER, _TAG], stdin=subprocess.PIPE,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                errors="replace", env=env)
            self.lines = queue.Queue()
            threading.Thread(target=_read_lines, args=(proc, self.lines), daemon=True).start()
            self.proc, self.started_env, self.served = proc, key, 0
            timing.helper_started(proc.pid)        # its CPU goes in the spans' cpu_helpers
        return self.proc

    def ask(self, request: dict, env: dict, timeout: float | None) -> tuple[str, dict | None]:
        """Send *request* with *env*: ``(its output, the answer)``, the answer None when the
        helper ended first. Out of time it is killed and :class:`HelperTimeout` raised."""
        with self.lock:
            proc = self._ready(env)
            request = dict(request, env=env, cwd=os.getcwd())
            deadline = None if not timeout or timeout <= 0 else time.monotonic() + timeout
            out: list[str] = []
            try:
                try:
                    proc.stdin.write(json.dumps(request) + "\n")
                    proc.stdin.flush()
                except OSError:
                    pass               # it has already exited; its output says why
                while True:
                    left = None if deadline is None else deadline - time.monotonic()
                    if left is not None and left <= 0:
                        raise HelperTimeout()
                    try:
                        line = self.lines.get(timeout=left)
                    except queue.Empty:
                        continue
                    if line is None:                   # it ended without answering
                        self.stop()
                        return "".join(out), None
                    i = line.find(_TAG)
                    if i < 0:
                        out.append(line)
                        continue
                    if i:
                        out.append(line[:i])
                    answer = json.loads(line[i + len(_TAG):])
                    break
            except BaseException:
                self.stop()            # never left part-way through a call
                raise
            if answer.get("returncode"):
                self.stop()            # it ends itself after a failed call
            else:
                self.served += 1
                if self.served >= _REQUESTS:
                    self.stop()
            return "".join(out), answer

    def stop(self) -> None:
        """Kill the helper and anything it started, if it is running."""
        from .steps.assemble import _kill_proc_tree

        proc, self.proc = self.proc, None
        if proc is None:
            return
        timing.helper_ended(proc.pid)              # its last CPU reading, before it is reaped
        if proc.poll() is None:
            _kill_proc_tree(proc.pid)
        try:
            proc.wait(timeout=30)
        except subprocess.TimeoutExpired:
            pass
        try:
            proc.stdin.close()
        except OSError:
            pass


_HELPERS: dict[str, _Helper] = {}


def enabled() -> bool:
    return os.environ.get(_ENV, "1") != "0"


def _helper(python: str) -> _Helper:
    """This process's helper for *python*, made on first use (a forked child makes its own)."""
    helper = _HELPERS.get(python)
    if helper is None or helper.owner != os.getpid():
        if not any(h.owner == os.getpid() for h in _HELPERS.values()):
            # A pool's worker ends through multiprocessing, which runs these but not atexit's.
            multiprocessing.util.Finalize(None, stop_all, exitpriority=0)
        helper = _HELPERS[python] = _Helper(python)
    return helper


def stop_all() -> None:
    """Stop this process's helpers (at exit). Ones inherited from a parent are left alone."""
    for python, helper in list(_HELPERS.items()):
        if helper.owner == os.getpid():
            helper.stop()
            _HELPERS.pop(python, None)


atexit.register(stop_all)


def console_script() -> tuple[str, str] | None:
    """``(script, its Python)`` for the ``plannotate`` on PATH when it is pLannotate's own
    console script, else None (not installed, or a wrapper: run it as a process)."""
    from .annotate_cache import _script_python

    exe = shutil.which("plannotate")
    if exe is None:
        return None
    python = _script_python(exe)
    if python is None or not Path(python).is_file():
        return None
    try:
        text = Path(exe).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    if not all(part in text for part in _ENTRY_POINT):
        return None
    return exe, python


def run_script(script: str, python: str, args: list[str], timeout: float | None,
               env: dict | None = None) -> tuple[int, str]:
    """``plannotate <args>`` in the helper: ``(exit status, output)``, as its own process.
    Raises :class:`HelperTimeout` when out of time."""
    env = dict(os.environ if env is None else env)
    out, answer = _helper(python).ask({"script": script, "args": list(args)}, env, timeout)
    if answer is None:
        return 1, out or "(the pLannotate helper ended without answering)"
    return int(answer.get("returncode", 1)), out


def origins(python: str, seqs: list[str], timeout: float | None,
            env: dict) -> dict | None:
    """rotate_to_origin on each of *seqs* in the helper: ``{"results": [...]}`` or
    ``{"error": ...}``, or None when it ended without answering. Raises
    :class:`HelperTimeout` when out of time."""
    _, answer = _helper(python).ask({"seqs": list(seqs)}, dict(env), timeout)
    return answer

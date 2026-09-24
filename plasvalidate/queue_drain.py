"""Drain the pipeline queue before a redeploy, and let it start again afterwards.

``plasvalidate drain`` suspends the RQ workers, so each finishes the barcode it is on and takes
nothing new, then waits until none is busy. Queued barcodes stay in Redis and wait for
``plasvalidate resume``, which scripts/redeploy.sh runs once the new code answers. Stopping the
service without this kills every running barcode, and those samples end as errored.

This works from Redis alone (``REDIS_URL``, the portal's default otherwise). It never imports
the portal's settings: loading them creates a data directory and a session secret wherever the
operator happens to run the command.
"""

from __future__ import annotations

import os
import sys
import time

DEFAULT_REDIS_URL = "redis://127.0.0.1:6379/0"      # the portal's own default (config.py)


def connect(url: str | None = None):
    import redis
    return redis.from_url(url or os.environ.get("REDIS_URL") or DEFAULT_REDIS_URL)


def _suspend(conn) -> None:
    from rq.suspension import suspend
    suspend(conn)


def _resume(conn) -> None:
    from rq.suspension import resume as rq_resume
    rq_resume(conn)


def resume(conn) -> None:
    """Let the workers take queued barcodes again."""
    _resume(conn)


def worker_count(conn) -> int:
    from rq import Worker
    return len(Worker.all(connection=conn))


def busy_workers(conn) -> list[tuple[str, str]]:
    """(worker name, what it is running) for every worker in the middle of a job."""
    from rq import Worker
    busy = []
    for worker in Worker.all(connection=conn):
        if worker.get_state() != "busy":
            continue
        job = worker.get_current_job()
        busy.append((worker.name, job.description if job is not None else "an unknown job"))
    return busy


def drain(conn, *, timeout: float, poll: float = 15.0, out=sys.stdout,
          clock=time.monotonic, sleep=time.sleep) -> str:
    """Suspend the workers and wait until none is busy.

    Returns ``"drained"`` when nothing is running (the workers stay suspended for the restart),
    ``"timeout"`` when something is still running after *timeout* seconds, or ``"no-workers"``
    when no worker is registered at all, which most likely means this is not the service's
    Redis. In both refusals the workers are resumed, so nothing is left paused. An interrupt
    resumes them too.
    """
    _suspend(conn)
    try:
        if worker_count(conn) == 0:
            _resume(conn)
            print("no pipeline workers are registered in this Redis, so this is probably not "
                  "the service's queue; nothing was drained. Set REDIS_URL to the one the "
                  "service uses, or redeploy with --now.", file=out)
            return "no-workers"
        deadline = clock() + timeout
        while True:
            busy = busy_workers(conn)
            if not busy:
                print("drained: no barcode is running, and queued ones wait for "
                      "'plasvalidate resume'.", file=out)
                return "drained"
            if clock() >= deadline:
                _resume(conn)
                print(f"still running after {timeout:.0f} s, so the workers were resumed and "
                      f"nothing was stopped: " + "; ".join(job for _name, job in busy), file=out)
                return "timeout"
            print(f"waiting for {len(busy)} running barcode(s): "
                  + "; ".join(job for _name, job in busy), file=out, flush=True)
            sleep(poll)
    except KeyboardInterrupt:
        _resume(conn)
        print("interrupted: the workers were resumed.", file=out)
        raise

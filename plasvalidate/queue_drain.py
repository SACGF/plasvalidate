"""Drain the pipeline queue before a redeploy, and let it start again afterwards.

``plasvalidate drain`` suspends the RQ workers, so each finishes the barcode it is on and takes
nothing new, then waits until none is busy and every idle one has parked. Queued barcodes stay
in Redis and wait for ``plasvalidate resume``, which scripts/redeploy.sh runs once the new code
answers. Stopping the service without this kills every running barcode, and those samples end
as errored.

An idle RQ worker waits on the queue and never looks at the suspension while it waits, so it
would take the next barcode after a "drained" and have it killed by the stop. The portal's
workers are ``ParkingWorker``s: while idle they look every few seconds, and park (state
"suspended") once the queue is suspended. The drain waits for that.

This works from Redis alone (``REDIS_URL``, the portal's default otherwise). It never imports
the portal's settings: loading them creates a data directory and a session secret wherever the
operator happens to run the command.
"""

from __future__ import annotations

import os
import sys
import time

from rq import Worker

DEFAULT_REDIS_URL = "redis://127.0.0.1:6379/0"      # the portal's own default (config.py)
# How often an idle worker looks at the suspension. A drain waits for every idle worker to
# park, so this is also about how long a drain of an idle queue takes.
PARK_SECONDS = int(os.environ.get("PLASVALIDATE_PARK_SECONDS", "5"))


class ParkingWorker(Worker):
    """An RQ worker that stops waiting on the queue once the queue is suspended.

    RQ checks the suspension only between jobs; an idle worker sits in a blocking pop for
    minutes at a time and takes whatever arrives, suspended or not. This one waits in short
    slices and parks between them while the queue is suspended."""

    def dequeue_job_and_maintain_ttl(self, timeout, max_idle_time=None):
        if timeout is None or max_idle_time is not None:     # burst or idle-exit: RQ's own
            return super().dequeue_job_and_maintain_ttl(timeout, max_idle_time)
        while True:
            self.check_for_suspension(False)                  # parks while suspended
            result = super().dequeue_job_and_maintain_ttl(timeout, PARK_SECONDS)
            if result is not None:
                return result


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
    return len(Worker.all(connection=conn))


def busy_workers(conn) -> list[tuple[str, str]]:
    """(worker name, what it is running) for every worker in the middle of a job."""
    from rq.exceptions import NoSuchJobError
    busy = []
    for worker in Worker.all(connection=conn):
        if worker.get_state() != "busy":
            continue
        try:
            job = worker.get_current_job()
        except NoSuchJobError:
            # deleting a sample mid-run removes its job; the worker is still busy stopping it
            job = None
        busy.append((worker.name, job.description if job is not None else "an unknown job"))
    return busy


def unparked_workers(conn) -> list[str]:
    """Names of the workers that are neither running a job nor parked by the suspension:
    idle ones still waiting on the queue, which would take the next barcode."""
    return [w.name for w in Worker.all(connection=conn)
            if w.get_state() not in ("busy", "suspended")]


def drain(conn, *, timeout: float, poll: float = 15.0, out=sys.stdout,
          clock=time.monotonic, sleep=time.sleep) -> str:
    """Suspend the workers and wait until none is busy and every idle one has parked.

    Returns ``"drained"`` when nothing is running or about to run (the workers stay suspended
    for the restart), ``"timeout"`` when something is still running after *timeout* seconds,
    or ``"no-workers"`` when no worker is registered at all, which most likely means this is
    not the service's Redis. Any other way out, an interrupt, a signal or an error, resumes
    the workers too: only a drained queue is left suspended.
    """
    result = None
    _suspend(conn)
    try:
        if worker_count(conn) == 0:
            print("no pipeline workers are registered in this Redis, so this is probably not "
                  "the service's queue; nothing was drained. Set REDIS_URL to the one the "
                  "service uses, or redeploy with --now.", file=out)
            result = "no-workers"
            return result
        deadline = clock() + timeout
        while True:
            busy = busy_workers(conn)
            waiting = unparked_workers(conn) if not busy else []
            if not busy and not waiting:
                print("drained: no barcode is running, and queued ones wait for "
                      "'plasvalidate resume'.", file=out)
                result = "drained"
                return result
            if clock() >= deadline:
                what = ("; ".join(job for _name, job in busy) if busy else
                        "idle worker(s) that never stopped taking jobs: " + ", ".join(waiting))
                print(f"still running after {timeout:.0f} s, so the workers were resumed and "
                      f"nothing was stopped: {what}", file=out)
                result = "timeout"
                return result
            if busy:
                print(f"waiting for {len(busy)} running barcode(s): "
                      + "; ".join(job for _name, job in busy), file=out, flush=True)
            else:
                print(f"waiting for {len(waiting)} idle worker(s) to stop taking jobs: "
                      + ", ".join(waiting), file=out, flush=True)
            sleep(poll)
    except KeyboardInterrupt:
        print("interrupted: the workers were resumed.", file=out)
        raise
    finally:
        if result != "drained":
            _resume(conn)

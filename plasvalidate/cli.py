"""PlasValidate operator CLI - set up and launch the portal.

    python -m plasvalidate initdb
    python -m plasvalidate createuser --email you@lab.org --superuser   # prompts for the password
    python -m plasvalidate serve                 # gunicorn web tier + RQ pipeline workers
    python -m plasvalidate dev                    # single-process uvicorn (local testing)
    python -m plasvalidate worker                 # one RQ pipeline worker (manual scaling)
    python -m plasvalidate plan                   # how serve would split cores and memory
    python -m plasvalidate unblock-login --all    # clear login lockouts (unlock yourself)

``serve`` reads the resource split (all cores → 2 web workers + the rest as pipeline
workers) and launches that many processes, passing the same split to the children.
"""

from __future__ import annotations

import argparse
import os
import signal
import subprocess
import sys
import time

from . import __version__
from .resources import DEFAULT_WEB_WORKERS, SMALL_MACHINE_GB, plan

_MAX_WORKER_RESTARTS_PER_MINUTE = 5


def _apply_env(res) -> None:
    """Pin the resolved split into the environment so child processes match."""
    os.environ["PLASVALIDATE_CORES"] = str(res.cores)
    os.environ["PLASVALIDATE_WEB_WORKERS"] = str(res.web_workers)
    os.environ["PLASVALIDATE_PIPELINE_WORKERS"] = str(res.pipeline_workers)
    os.environ["PLASVALIDATE_PIPELINE_THREADS"] = str(res.pipeline_threads)


def cmd_initdb(args) -> int:
    from .db import init_db
    init_db()
    from .config import redact_url, settings
    print(f"initialised database: {redact_url(settings.database_url)}")
    print(f"data dir: {settings.data_dir}   scratch: {settings.scratch_dir}")
    return 0


def _new_password(args) -> str | None:
    """The new user's password: from stdin (--password-stdin), or prompted for twice. Never
    from the command line, where every user on the machine can read it in `ps` and it lands
    in the shell history. Programmatic callers may pass it as ``args.password``."""
    import getpass
    if getattr(args, "password_argv", None):
        print("createuser: don't put a password on the command line (it shows in `ps` and your "
              "shell history). Pipe it in with --password-stdin, or leave it out to be prompted.",
              file=sys.stderr)
        return None
    if getattr(args, "password_stdin", False):
        return sys.stdin.readline().rstrip("\r\n")
    if getattr(args, "password", None) is not None:
        return args.password
    first = getpass.getpass("Password: ")
    if first != getpass.getpass("Password again: "):
        print("createuser: the passwords didn't match", file=sys.stderr)
        return ""
    return first


def cmd_createuser(args) -> int:
    from sqlalchemy.exc import IntegrityError

    from .db import SessionLocal, init_db
    from . import auth, models

    from .config import is_internal_email
    if is_internal_email(args.email):
        print(f"createuser: {args.email.strip().lower()} is reserved for the portal's own use",
              file=sys.stderr)
        return 1
    password = _new_password(args)
    if password is None:
        return 2
    if not password:
        return 1
    init_db()
    db = SessionLocal()
    try:
        user = models.User(
            email=args.email.strip().lower(),
            is_superuser=bool(args.superuser),
            password_hash=auth.hash_password(password),
        )
        db.add(user)
        try:
            db.commit()
        except IntegrityError:
            db.rollback()
            print(f"a user with email {user.email} already exists", file=sys.stderr)
            return 1
        kind = "superuser" if user.is_superuser else "user"
        print(f"created {kind}: {user.email}  (uid {user.id})")
        return 0
    finally:
        db.close()


def cmd_unblock(args) -> int:
    """Clear login lockouts (the failed-attempt throttle) - the terminal escape hatch when
    an IP or account (maybe your own) is locked out of the sign-in page."""
    from . import auth

    if args.all:
        n = auth.clear_all_login_throttles()
        print(f"cleared {n} login lockout(s) (all IPs + accounts)")
        return 0
    if not args.ip and not args.account:
        rows = auth.list_login_throttles()
        if not rows:
            print("no active login lockouts.")
        else:
            print("active login lockouts (pass --ip / --account to reset, or --all):")
            for r in rows:
                mark = "  LOCKED OUT" if r["blocked"] else ""
                print(f"  {r['kind']:8} {r['value']:<24} {r['count']}/{r['max']}{mark}")
        return 0
    if args.ip:
        ok = auth.clear_login_throttle("ip", args.ip)
        print(f"unblocked IP {args.ip}" if ok else f"no active lockout for IP {args.ip}")
    if args.account:
        ok = auth.clear_login_throttle("account", args.account)
        print(f"unblocked account {args.account}" if ok
              else f"no active lockout for account {args.account}")
    return 0


def _resources_from_args(args):
    from .config import settings
    return plan(
        cores=args.cores, web_workers=args.web_workers,
        pipeline_workers=args.pipeline_workers, pipeline_threads=args.pipeline_threads,
        scratch_dir=settings.scratch_dir,
    )


def cmd_plan(args) -> int:
    """Print the split ``serve`` would start, and why; start nothing."""
    res = _resources_from_args(args)
    print("PlasValidate -", res.summary())
    for note in res.notes:
        print("  " + note)
    for w in res.warnings:
        print("  warning:", w)
    print("Change it with --web-workers / --pipeline-workers here and on serve, or "
          "PLASVALIDATE_WEB_WORKERS, PLASVALIDATE_PIPELINE_WORKERS and PLASVALIDATE_MEMORY_GB "
          "in the service's environment.")
    return 0


def cmd_serve(args) -> int:
    res = _resources_from_args(args)
    _apply_env(res)
    print("PlasValidate -", res.summary())
    for w in res.warnings:
        print("  warning:", w)

    # Start Redis if it isn't already running (local broker only) - the pipeline
    # workers can't queue anything without it.
    from . import jobs
    if jobs.ensure_redis():
        print("  redis: reachable")
    else:
        print("  warning: Redis unavailable - jobs can't be queued until it's started.")

    # Prepare the schema ONCE before spawning workers, so N web workers don't race
    # on create_all / migrations at startup.
    from .db import init_db
    init_db()

    # Web tier: gunicorn with UvicornWorker (Linux/WSL).
    # Timeouts are explicit: gunicorn's default 30 s silently kills a worker mid-request
    # (dropping every other request on it, including a streaming export). Uploads and big
    # exports legitimately take minutes.
    web_timeout = os.environ.get("PLASVALIDATE_WEB_TIMEOUT", "3600")
    web = subprocess.Popen([
        sys.executable, "-m", "gunicorn",
        "-w", str(res.web_workers), "-k", "uvicorn.workers.UvicornWorker",
        "-b", f"{args.host}:{args.port}",
        "--timeout", web_timeout, "--graceful-timeout", "30",
        "plasvalidate.app:app",
    ])

    # Pipeline tier: one RQ worker per pipeline worker (each is `plasvalidate worker`,
    # which runs the RQ worker via the API). They inherit REDIS_URL from the env.
    def _spawn_worker():
        return subprocess.Popen([sys.executable, "-m", "plasvalidate", "worker"])
    workers = [_spawn_worker() for _ in range(res.pipeline_workers)]

    print(f"  web:  http://{args.host}:{args.port}   ({res.web_workers} worker[s])")
    print(f"  pipeline workers: {res.pipeline_workers}   (Ctrl+C to stop all)")

    stopping = False

    def _stop(*_a):
        nonlocal stopping
        stopping = True
        for p in [web, *workers]:
            if p.poll() is None:
                p.terminate()
    signal.signal(signal.SIGINT, _stop)
    signal.signal(signal.SIGTERM, _stop)

    # Supervise. The web tier is the service: if it dies, stop everything and exit non-zero so
    # systemd (Restart=on-failure) restarts the lot, rather than looping on with the site down
    # while the unit reports active. A dead pipeline worker is replaced in place, unless they
    # keep dying (a broken install, Redis gone), which also fails the service.
    rc = 0
    recent_restarts: list[float] = []
    try:
        while not stopping:
            if web.poll() is not None:
                print(f"  web tier exited (code {web.returncode}); stopping", file=sys.stderr)
                rc = web.returncode or 1
                break
            for i, p in enumerate(workers):
                if p.poll() is None:
                    continue
                now = time.time()
                recent_restarts[:] = [t for t in recent_restarts if now - t < 60] + [now]
                if len(recent_restarts) > _MAX_WORKER_RESTARTS_PER_MINUTE:
                    print("  pipeline workers keep exiting; stopping", file=sys.stderr)
                    rc = 1
                    break
                print(f"  pipeline worker exited (code {p.returncode}); starting a new one",
                      file=sys.stderr)
                workers[i] = _spawn_worker()
            if rc:
                break
            time.sleep(1)
    finally:
        _stop()
    return rc


def cmd_dev(args) -> int:
    res = _resources_from_args(args)
    _apply_env(res)
    print("PlasValidate (dev) -", res.summary())
    from . import jobs
    jobs.ensure_redis()
    import uvicorn
    uvicorn.run("plasvalidate.app:app", host=args.host, port=args.port, reload=args.reload)
    return 0


def _log_offline_models() -> None:
    """An offline worker says at start which of Medaka's default models are installed (as
    ``validation-engine models check --set default``)."""
    import logging
    from validation_engine import medaka_models
    log = logging.getLogger("plasvalidate.worker")
    cat = medaka_models.catalogue()
    if cat is None:
        log.warning("offline: Medaka's models can't be listed (is Medaka installed?)")
        return
    names = medaka_models.model_set(cat, "default")
    gone = [n for n in names if medaka_models.installed(cat, n) is None]
    if gone:
        log.warning("offline: %d of %d default Medaka models aren't installed (samples whose "
                    "reads need one will error): %s; install them with 'validation-engine "
                    "models fetch'", len(gone), len(names), ", ".join(gone))
    else:
        log.info("offline: all %d default Medaka models are installed", len(names))


def cmd_worker(args) -> int:
    # Run an RQ worker via the API (there's no `python -m rq` entry point in RQ 2.x).
    import redis
    from rq import Queue

    from validation_engine.steps.polish import start_medaka_host

    from .config import redact_url, settings
    # parks while the queue is suspended, so a drain before a redeploy holds idle workers too
    from .queue_drain import ParkingWorker as Worker

    # RQ forks a process per job, so the helper that keeps medaka imported from one barcode
    # to the next belongs to this worker; its jobs find it through the environment. Started
    # before anything else, so it inherits no connection.
    start_medaka_host()

    from . import errorlog
    errorlog.install("worker")          # ERRORs to the admin error log (/admin/errors)
    if settings.offline:
        _log_offline_models()

    # Use the SAME resolved URL as the web tier (respects REDIS_URL, defaults to the
    # 127.0.0.1 loopback) - don't keep a second hardcoded "localhost" default here.
    url = settings.redis_url
    conn = redis.from_url(url)
    # Listen to the normal lane first, then the low-priority sample lane: RQ dequeues the
    # queues in order, so a signed-in user's job is always taken before an anonymous sample run.
    worker = Worker([Queue("plasvalidate", connection=conn),
                     Queue("plasvalidate-low", connection=conn)], connection=conn)
    print(f"pipeline worker {worker.name} - queues 'plasvalidate','plasvalidate-low' @ {redact_url(url)}")
    worker.work(with_scheduler=False)
    return 0


def cmd_drain(args) -> int:
    """Before a redeploy: suspend the pipeline workers and wait until none is running a
    barcode. Exit 0 when drained (the workers stay suspended for the restart), 1 when one is
    still running after --timeout, 3 when no worker is registered in this Redis (both resume
    the workers), 2 when Redis can't be reached, 130 when interrupted."""
    from . import queue_drain
    conn = queue_drain.connect()
    try:
        conn.ping()
    except Exception as exc:
        print(f"drain: can't reach Redis ({exc}); set REDIS_URL to the one the service uses",
              file=sys.stderr)
        return 2
    # A hang-up (the SSH session dropped) or a SIGTERM must end the drain the way Ctrl-C does,
    # so the workers are resumed instead of left suspended with nothing to undo it.
    def _hang_up(signum, _frame):
        raise KeyboardInterrupt
    for sig in (signal.SIGHUP, signal.SIGTERM):
        signal.signal(sig, _hang_up)
    try:
        result = queue_drain.drain(conn, timeout=args.timeout, poll=args.poll)
    except KeyboardInterrupt:
        return 130
    except Exception as exc:                  # the workers were resumed on the way out
        print(f"drain: failed ({exc}); the workers were resumed and nothing was stopped",
              file=sys.stderr)
        return 2
    return {"drained": 0, "timeout": 1, "no-workers": 3}[result]


def cmd_resume(args) -> int:
    """Let the pipeline workers take queued barcodes again, after ``drain`` and a redeploy."""
    from . import queue_drain
    try:
        queue_drain.resume(queue_drain.connect())
    except Exception as exc:
        print(f"resume: can't reach Redis ({exc}); set REDIS_URL to the one the service uses",
              file=sys.stderr)
        return 2
    print("resumed: the pipeline workers take queued barcodes again.")
    return 0


def cmd_uploads(args) -> int:
    """Around a redeploy: ``pause`` refuses new uploads (for --minutes, then on its own),
    ``wait`` waits for uploads in progress to go quiet (exit 1 if one still is after
    --timeout), ``resume`` lets new uploads start again."""
    from . import queue_drain
    if args.action == "wait":
        data_dir = args.data_dir or os.environ.get("PLASVALIDATE_DATA_DIR") or "/var/lib/plasvalidate"
        return 0 if queue_drain.wait_for_uploads(data_dir, timeout=args.timeout) else 1
    try:
        conn = queue_drain.connect()
        if args.action == "pause":
            queue_drain.pause_uploads(conn, args.minutes * 60)
            print(f"new uploads are refused for up to {args.minutes:g} minutes "
                  "('plasvalidate uploads resume' ends it).")
        else:
            queue_drain.resume_uploads(conn)
            print("new uploads can start again.")
    except Exception as exc:
        print(f"uploads: can't reach Redis ({exc}); set REDIS_URL to the one the service uses",
              file=sys.stderr)
        return 2
    return 0


def cmd_delete_user(args) -> int:
    """Delete an account and all its data (services.delete_user)."""
    from sqlalchemy import select

    from .db import SessionLocal, init_db
    from . import models, services
    init_db()
    db = SessionLocal()
    try:
        email = args.email.strip().lower()
        user = db.scalar(select(models.User).where(models.User.email == email))
        if user is None:
            print(f"delete-user: no account {email}", file=sys.stderr)
            return 1
        if not args.yes:
            reply = input(f"Delete {email} and ALL its runs, reports, uploads, reference sets "
                          "and configurations? This cannot be undone. Type the email to go on: ")
            if reply.strip().lower() != email:
                print("delete-user: not confirmed; nothing was deleted", file=sys.stderr)
                return 1
        try:
            counts = services.delete_user(db, user.id)
        except ValueError as exc:
            print(f"delete-user: {exc}", file=sys.stderr)
            return 1
        print(f"deleted {email}: {counts['runs']} run(s), {counts['reference_sets']} reference "
              f"set(s), {counts['configurations']} configuration(s)")
        return 0
    finally:
        db.close()


def cmd_usage(args) -> int:
    """What the portal has done, per day (usage.py): a table, or CSV with --csv."""
    from .db import SessionLocal, init_db
    from . import usage
    try:
        since, until = usage.check_day(args.since), usage.check_day(args.until)
    except ValueError:
        print("usage: dates are YYYY-MM-DD", file=sys.stderr)
        return 2
    init_db()
    db = SessionLocal()
    try:
        rows = usage.daily(db, since, until)
        if args.csv:
            sys.stdout.write(usage.daily_csv(rows))
            return 0
        if not rows:
            print("no usage recorded" + (" in this period" if since or until else ""))
            return 0
        total = usage.summary(db, since, until)["totals"]
        keys = [k for k, _ in usage.COLUMNS]
        table = [keys] + [["" if r[k] is None else str(r[k]) for k in keys]
                          for r in rows + [dict(total, day="total")]]
        widths = [max(len(row[i]) for row in table) for i in range(len(keys))]
        for row in table:
            print("  ".join(cell.rjust(w) if i else cell.ljust(w)
                            for i, (cell, w) in enumerate(zip(row, widths))))
        return 0
    finally:
        db.close()


def _add_resource_flags(p: argparse.ArgumentParser) -> None:
    p.add_argument("--cores", type=int, default=None, help="total cores to use (default: all detected)")
    p.add_argument("--web-workers", type=int, default=None, help=f"web server workers (default: {DEFAULT_WEB_WORKERS}, or 1 under "
                        f"{SMALL_MACHINE_GB:g} GB of memory)")
    p.add_argument("--pipeline-workers", type=int, default=None,
                   help="pipeline workers (default: one per remaining core, fewer if memory "
                        "holds fewer)")
    p.add_argument("--pipeline-threads", type=int, default=None, help="tool threads per pipeline worker (default: 1)")
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=8000)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="plasvalidate", description="PlasValidate portal.")
    parser.add_argument("--version", action="version", version=f"plasvalidate {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("initdb", help="create database tables").set_defaults(func=cmd_initdb)

    cu = sub.add_parser("createuser", help="create a user (add --superuser for admin access); "
                                           "prompts for the password")
    cu.add_argument("--email", required=True)
    cu.add_argument("--password-stdin", action="store_true",
                    help="read the password from standard input instead of prompting")
    cu.add_argument("--password", dest="password_argv", help=argparse.SUPPRESS)
    cu.add_argument("--superuser", action="store_true",
                    help="grant admin access (see/manage every user's runs) - the old 'operator'")
    cu.set_defaults(func=cmd_createuser)

    serve = sub.add_parser("serve", help="launch web tier + pipeline workers")
    _add_resource_flags(serve)
    serve.set_defaults(func=cmd_serve)

    dev = sub.add_parser("dev", help="single-process uvicorn for local testing")
    _add_resource_flags(dev)
    dev.add_argument("--reload", action="store_true")
    dev.set_defaults(func=cmd_dev)

    pl = sub.add_parser("plan", help="print how serve would split this machine's cores and "
                                     "memory between the web tier and the pipeline, and why; "
                                     "starts nothing")
    _add_resource_flags(pl)
    pl.set_defaults(func=cmd_plan)

    sub.add_parser("worker", help="run one RQ pipeline worker").set_defaults(func=cmd_worker)

    dr = sub.add_parser("drain", help="before a redeploy: stop the pipeline workers taking new "
                                      "barcodes and wait for the running ones to finish")
    dr.add_argument("--timeout", type=float, default=1200, metavar="SECONDS",
                    help="give up, and resume the workers, if a barcode is still running after "
                         "this long (default: 1200)")
    dr.add_argument("--poll", type=float, default=15, help=argparse.SUPPRESS)
    dr.set_defaults(func=cmd_drain)
    sub.add_parser("resume", help="let the pipeline workers take queued barcodes again, after "
                                  "'drain' and a redeploy").set_defaults(func=cmd_resume)

    up = sub.add_parser("uploads", help="around a redeploy: refuse new uploads (pause), wait "
                                         "for those in progress (wait), allow them again (resume)")
    up.add_argument("action", choices=("pause", "wait", "resume"))
    up.add_argument("--minutes", type=float, default=30,
                    help="pause: refuse new uploads for at most this long (default: 30)")
    up.add_argument("--timeout", type=float, default=600, metavar="SECONDS",
                    help="wait: give up after this long (default: 600)")
    up.add_argument("--data-dir", default=None,
                    help="wait: the portal's data directory (default: $PLASVALIDATE_DATA_DIR, "
                         "else /var/lib/plasvalidate)")
    up.set_defaults(func=cmd_uploads)

    du = sub.add_parser("delete-user", help="delete an account and all its data (runs, "
                                            "reports, uploads, reference sets, configurations)")
    du.add_argument("email")
    du.add_argument("--yes", action="store_true", help="don't ask to confirm")
    du.set_defaults(func=cmd_delete_user)

    us = sub.add_parser("usage", help="what the portal has done, per day: runs, samples, "
                                      "verdicts, errors, waiting and run times")
    us.add_argument("--since", help="first day, YYYY-MM-DD (default: the first event)")
    us.add_argument("--until", help="last day, YYYY-MM-DD (default: today)")
    us.add_argument("--csv", action="store_true", help="write CSV to standard output")
    us.set_defaults(func=cmd_usage)

    ub = sub.add_parser("unblock-login",
                        help="clear login lockouts (failed-attempt throttle) - unlock yourself")
    ub.add_argument("--ip", help="IP address to unblock")
    ub.add_argument("--account", help="account email to unblock")
    ub.add_argument("--all", action="store_true",
                    help="clear ALL login lockouts (every IP + account). With no flags, lists them.")
    ub.set_defaults(func=cmd_unblock)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())

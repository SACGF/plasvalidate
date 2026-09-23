"""PlasValidate operator CLI - set up and launch the portal.

    python -m plasvalidate initdb
    python -m plasvalidate createuser --email you@lab.org --password ... --superuser
    python -m plasvalidate serve                 # gunicorn web tier + RQ pipeline workers
    python -m plasvalidate dev                    # single-process uvicorn (local testing)
    python -m plasvalidate worker                 # one RQ pipeline worker (manual scaling)
    python -m plasvalidate unblock-login --all    # clear login lockouts (unlock yourself)

``serve`` reads the resource split (all cores → 4 web workers + the rest as pipeline
workers) and launches that many processes, passing the same split to the children.
"""

from __future__ import annotations

import argparse
import os
import signal
import subprocess
import sys
import time

from .resources import plan


def _apply_env(res) -> None:
    """Pin the resolved split into the environment so child processes match."""
    os.environ["PLASVALIDATE_CORES"] = str(res.cores)
    os.environ["PLASVALIDATE_WEB_WORKERS"] = str(res.web_workers)
    os.environ["PLASVALIDATE_PIPELINE_WORKERS"] = str(res.pipeline_workers)
    os.environ["PLASVALIDATE_PIPELINE_THREADS"] = str(res.pipeline_threads)


def cmd_initdb(args) -> int:
    from .db import init_db
    init_db()
    from .config import settings
    print(f"initialised database: {settings.database_url}")
    print(f"data dir: {settings.data_dir}   scratch: {settings.scratch_dir}")
    return 0


def cmd_createuser(args) -> int:
    from sqlalchemy.exc import IntegrityError

    from .db import SessionLocal, init_db
    from . import auth, models

    init_db()
    db = SessionLocal()
    try:
        user = models.User(
            email=args.email.strip().lower(),
            is_superuser=bool(args.superuser),
            password_hash=auth.hash_password(args.password),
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
    return plan(
        cores=args.cores, web_workers=args.web_workers,
        pipeline_workers=args.pipeline_workers, pipeline_threads=args.pipeline_threads,
    )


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

    procs: list[subprocess.Popen] = []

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
    procs.append(web)

    # Pipeline tier: one RQ worker per pipeline worker (each is `plasvalidate worker`,
    # which runs the RQ worker via the API). They inherit REDIS_URL from the env.
    for _ in range(res.pipeline_workers):
        procs.append(subprocess.Popen([sys.executable, "-m", "plasvalidate", "worker"]))

    print(f"  web:  http://{args.host}:{args.port}   ({res.web_workers} worker[s])")
    print(f"  pipeline workers: {res.pipeline_workers}   (Ctrl+C to stop all)")

    def _stop(*_a):
        for p in procs:
            if p.poll() is None:
                p.terminate()
    signal.signal(signal.SIGINT, _stop)
    signal.signal(signal.SIGTERM, _stop)
    try:
        while any(p.poll() is None for p in procs):
            time.sleep(1)
    finally:
        _stop()
    return 0


def cmd_dev(args) -> int:
    res = _resources_from_args(args)
    _apply_env(res)
    print("PlasValidate (dev) -", res.summary())
    from . import jobs
    jobs.ensure_redis()
    import uvicorn
    uvicorn.run("plasvalidate.app:app", host=args.host, port=args.port, reload=args.reload)
    return 0


def cmd_worker(args) -> int:
    # Run an RQ worker via the API (there's no `python -m rq` entry point in RQ 2.x).
    import redis
    from rq import Queue, Worker

    from .config import settings

    # Use the SAME resolved URL as the web tier (respects REDIS_URL, defaults to the
    # 127.0.0.1 loopback) - don't keep a second hardcoded "localhost" default here.
    url = settings.redis_url
    conn = redis.from_url(url)
    # Listen to the normal lane first, then the low-priority sample lane: RQ dequeues the
    # queues in order, so a signed-in user's job is always taken before an anonymous sample run.
    worker = Worker([Queue("plasvalidate", connection=conn),
                     Queue("plasvalidate-low", connection=conn)], connection=conn)
    print(f"pipeline worker {worker.name} - queues 'plasvalidate','plasvalidate-low' @ {url}")
    worker.work(with_scheduler=False)
    return 0


def _add_resource_flags(p: argparse.ArgumentParser) -> None:
    p.add_argument("--cores", type=int, default=None, help="total cores to use (default: all detected)")
    p.add_argument("--web-workers", type=int, default=None, help="web server workers (default: 4)")
    p.add_argument("--pipeline-workers", type=int, default=None, help="pipeline workers (default: remaining cores)")
    p.add_argument("--pipeline-threads", type=int, default=None, help="tool threads per pipeline worker (default: 1)")
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=8000)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="plasvalidate", description="PlasValidate portal.")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("initdb", help="create database tables").set_defaults(func=cmd_initdb)

    cu = sub.add_parser("createuser", help="create a user (add --superuser for admin access)")
    cu.add_argument("--email", required=True)
    cu.add_argument("--password", required=True)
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

    sub.add_parser("worker", help="run one RQ pipeline worker").set_defaults(func=cmd_worker)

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

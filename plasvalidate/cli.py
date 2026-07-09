"""PlasValidate operator CLI — set up and launch the portal.

    python -m plasvalidate initdb
    python -m plasvalidate createuser --email you@lab.org --password ... --role operator
    python -m plasvalidate serve                 # gunicorn web tier + RQ pipeline workers
    python -m plasvalidate dev                    # single-process uvicorn (local testing)
    python -m plasvalidate worker                 # one RQ pipeline worker (manual scaling)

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
    from .db import SessionLocal, init_db
    from . import auth, models
    from .services import get_or_create_client

    init_db()
    db = SessionLocal()
    try:
        client_id = None
        if args.client:
            client_id = get_or_create_client(db, args.client).id
        elif args.role == models.ROLE_CLIENT:
            print("error: a client user needs --client <name>", file=sys.stderr)
            return 1
        user = models.User(
            email=args.email.strip().lower(),
            role=args.role,
            password_hash=auth.hash_password(args.password),
            client_id=client_id,
        )
        db.add(user)
        db.commit()
        print(f"created {args.role} user: {user.email}"
              + (f" (client: {args.client})" if args.client else ""))
        return 0
    finally:
        db.close()


def _resources_from_args(args):
    return plan(
        cores=args.cores, web_workers=args.web_workers,
        pipeline_workers=args.pipeline_workers, pipeline_threads=args.pipeline_threads,
    )


def cmd_serve(args) -> int:
    res = _resources_from_args(args)
    _apply_env(res)
    print("PlasValidate —", res.summary())
    for w in res.warnings:
        print("  warning:", w)

    # Start Redis if it isn't already running (local broker only) — the pipeline
    # workers can't queue anything without it.
    from . import jobs
    if jobs.ensure_redis():
        print("  redis: reachable")
    else:
        print("  warning: Redis unavailable — jobs can't be queued until it's started.")

    # Prepare the schema ONCE before spawning workers, so N web workers don't race
    # on create_all / migrations at startup.
    from .db import init_db
    init_db()

    procs: list[subprocess.Popen] = []

    # Web tier: gunicorn with UvicornWorker (Linux/WSL).
    web = subprocess.Popen([
        sys.executable, "-m", "gunicorn",
        "-w", str(res.web_workers), "-k", "uvicorn.workers.UvicornWorker",
        "-b", f"{args.host}:{args.port}", "plasvalidate.app:app",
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
    print("PlasValidate (dev) —", res.summary())
    from . import jobs
    jobs.ensure_redis()
    import uvicorn
    uvicorn.run("plasvalidate.app:app", host=args.host, port=args.port, reload=args.reload)
    return 0


def cmd_worker(args) -> int:
    # Run an RQ worker via the API (there's no `python -m rq` entry point in RQ 2.x).
    import redis
    from rq import Queue, Worker

    url = os.environ.get("REDIS_URL", "redis://localhost:6379/0")
    conn = redis.from_url(url)
    worker = Worker([Queue("plasvalidate", connection=conn)], connection=conn)
    print(f"pipeline worker {worker.name} — queue 'plasvalidate' @ {url}")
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

    cu = sub.add_parser("createuser", help="create an operator or client user")
    cu.add_argument("--email", required=True)
    cu.add_argument("--password", required=True)
    cu.add_argument("--role", choices=["operator", "client"], default="operator")
    cu.add_argument("--client", default=None, help="client name (required for a client user)")
    cu.set_defaults(func=cmd_createuser)

    serve = sub.add_parser("serve", help="launch web tier + pipeline workers")
    _add_resource_flags(serve)
    serve.set_defaults(func=cmd_serve)

    dev = sub.add_parser("dev", help="single-process uvicorn for local testing")
    _add_resource_flags(dev)
    dev.add_argument("--reload", action="store_true")
    dev.set_defaults(func=cmd_dev)

    sub.add_parser("worker", help="run one RQ pipeline worker").set_defaults(func=cmd_worker)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())

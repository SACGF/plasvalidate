# PlasValidate portal

The web/product layer over the `validation_engine` pipeline. A user uploads a
sequencing run; the portal fans each barcode out to pipeline workers as an isolated
job and returns a standalone validation report per sample.

> **The root [README.md](../README.md) is the canonical documentation** (what the
> product does, the pipeline, how to run it yourself, the full environment-variable
> table). This file is just the module-level map for people working in this package.

## Architecture

```
User ─▶ NGINX ─▶ FastAPI (gunicorn, N=web_workers)
                     │        │
                     │        └─▶ Postgres/SQLite  (users, runs, samples, jobs, configs)
                     └─▶ Redis (RQ queue) ─▶ pipeline workers ─▶ validation_engine.run_barcode
                                                                   │
                                   tmpfs scratch (intermediates) ──┘──▶ persistent disk (deliverables)
```

The machine's cores are split by `plasvalidate.resources`: **all cores** →
**`web_workers` (default 4)** + **the rest as pipeline workers** (one tool-thread each
by default). On a small host this is tuned down via the `PLASVALIDATE_WEB_WORKERS` /
`_PIPELINE_WORKERS` / `_PIPELINE_THREADS` variables documented in the root README.

## Module map

| Module | Responsibility |
|---|---|
| `app.py` | FastAPI routes: auth, upload wizard, runs, reports, admin, public `/demo` |
| `jobs.py` | RQ job definitions; runs the engine per barcode |
| `services.py` | Run/sample registration, retention and purging |
| `references.py` | Reference sets and reference-validation job dispatch |
| `refreport.py` | Renders the reference-validation comparison report |
| `models.py` | SQLAlchemy models (User, Run, Sample, Job, Configuration) |
| `configs.py` | Named pipeline/QC configurations, merged over engine defaults |
| `auth.py` | Sessions, access control, login throttling; pluggable backend |
| `db.py` | Engine/session setup and lightweight column migration |
| `config.py` | Settings, paths, secrets, quotas |
| `resources.py` | Core split: web workers vs pipeline workers vs tool threads |
| `reporting.py` | Wraps `plasvalidate/report/generate_report.py` to build the sample report |
| `cli.py` | `serve`, `worker`, `dev`, `initdb`, `createuser`, `unblock-login` |
| `example_data/` | Bundled ONT sample behind **Generate example run**, plus the report and deliverables served by the public `/demo` |

## Run

```bash
python -m plasvalidate initdb
python -m plasvalidate createuser --email you@lab.org --password 'strong-pw' --superuser

python -m plasvalidate serve                     # gunicorn web tier + RQ workers (Linux/WSL)
# or, for local dev:
python -m plasvalidate dev --reload              # single-process uvicorn
python -m plasvalidate worker                    # one extra pipeline worker
python -m plasvalidate unblock-login --all       # clear login lockouts
```

Requires a running **Redis** (broker); Postgres is optional and only for deploy
(SQLite is the default).

## Access model

One flat role. `createuser` takes `--email`, `--password` and an optional
`--superuser`; a superuser sees and manages every user's runs and gets the **Workers**
admin page. Everyone else sees only their own. Access control is by **run owner**, and
registration is self-service from the sign-in page.

## Flow

1. **New run** → upload a `fastq_pass` folder (+ optional sample sheet), or click
   **Generate example run** to use the bundled sample.
2. The configure screen sets each sample's expected size (or leaves it to the engine)
   and its configuration.
3. **Submit to queue** creates `run`/`sample`/`job` rows and enqueues one job per
   barcode.
4. Pipeline workers run `validation_engine.run_barcode` in tmpfs scratch, write
   status/verdict to the DB, and flush deliverables (report, FASTA, annotations, VCF,
   QC) to the persistent volume.
5. The console shows live progress; each finished sample has its own report.

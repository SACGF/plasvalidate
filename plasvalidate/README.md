# PlasValidate portal

The web/product layer over the `validation_engine` pipeline. Operators register a
sequencing run; the portal fans each barcode out to pipeline workers as an isolated
job; clients receive a polished validation report for only their own sample(s).

## Architecture

```
Operator/Client ─▶ NGINX ─▶ FastAPI (gunicorn, N=web_workers)
                                │        │
                                │        └─▶ Postgres/SQLite  (runs, samples, clients, jobs)
                                └─▶ Redis (RQ queue) ─▶ pipeline workers ─▶ validation_engine.run_barcode
                                                                              │
                                              tmpfs scratch (intermediates) ──┘──▶ persistent disk (deliverables)
```

The machine's cores are split by `plasvalidate.resources`: **all cores** →
**`web_workers` (default 4)** + **the rest as pipeline workers** (one per core,
1 tool-thread each by default). See `docs/webapp/build-instructions.md`.

## Install

```bash
pip install -e ".[web]"          # portal deps (FastAPI, SQLAlchemy, RQ, …)
# plus the engine's bioinformatics toolchain (Flye, Medaka, pLannotate) on the workers
```

Requires a running **Redis** (broker) and, for deploy, **Postgres**.

## Configure (env)

| var | default | meaning |
|-----|---------|---------|
| `DATABASE_URL` | `sqlite:///<data>/plasvalidate.db` | `postgresql+psycopg2://…` in prod |
| `REDIS_URL` | `redis://localhost:6379/0` | broker |
| `PLASVALIDATE_DATA_DIR` | `data/plasvalidate` | persistent (uploads + deliverables) |
| `PLASVALIDATE_SCRATCH_DIR` | `<data>/scratch` | tmpfs mount for intermediates |
| `PLASVALIDATE_SECRET_KEY` | (random, ephemeral) | session signing — **set in prod** |
| `PLASVALIDATE_CORES` / `_WEB_WORKERS` / `_PIPELINE_WORKERS` / `_PIPELINE_THREADS` | auto | resource split overrides |
| `PLASVALIDATE_XACCEL_PREFIX` | — | if set, downloads use NGINX `X-Accel-Redirect` |

## Run

```bash
python -m plasvalidate initdb
python -m plasvalidate createuser --email you@lab.org --password secret --role operator
python -m plasvalidate createuser --email client@acme.org --password secret --role client --client "Acme Bio"

python -m plasvalidate serve                     # gunicorn web tier + RQ workers (Linux/WSL)
# or, for local dev on any OS:
python -m plasvalidate dev --reload              # single-process uvicorn
python -m plasvalidate worker                    # one extra pipeline worker
```

Open `http://localhost:8000/` → sign in → **operators** register a run and monitor
the console; **clients** see only their assigned samples.

## Flow

1. Operator → **New run** → points at a `fastq_pass` + optional sample sheet.
2. Portal creates `run`/`sample`/`job` rows and enqueues one job per barcode.
3. Pipeline workers run `validation_engine.run_barcode` (tmpfs), write status/verdict
   to the DB, and flush deliverables (report, FASTA, annotations, VCF, QC) to disk.
4. Operator assigns barcodes → clients (or a `client` column in the sheet does it).
5. Client views/downloads **only their own** validated plasmids.

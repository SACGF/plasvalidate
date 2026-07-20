# PlasValidate portal — build instructions

> **Historical planning artifact (design phase).** The portal described here has since
> been **built and deployed** (live at [plasvalidate.com](https://plasvalidate.com)).
> This document is kept for the design rationale and the stack decisions only. For the
> system as actually built, see the root [README.md](../../README.md) and
> [INSTALL.md](../../INSTALL.md), which supersede anything below (including the
> "shelved" status, the hardware assumptions and the storage model).

Planning artifact for the per-client delivery portal. **PlasValidate** is the
client-facing product; **`validation_engine`** is the pipeline package the workers
run (the "ValidationEngine" within the program). The web build is currently
**shelved**; these instructions capture the agreed design so it can be picked up
later (by a build session or by hand). Locked stack: **FastAPI + Gunicorn**,
**SQLAlchemy (SQLite dev → Postgres deploy)**, **Redis + RQ/Celery**, thin web
tier + heavy async workers. The worker's unit of work is the existing
`validation_engine run-barcode` / `pipeline.run_barcode` (one barcode, isolated).

Two actors:
- **Operator** (biologist): uploads a run, maps barcodes → clients, monitors all jobs.
- **Client**: views/downloads **only their own** sample(s).

---

## Storage model (decided)

- **tmpfs (RAM) for all pipeline intermediates.** Machines have 64–256 GB RAM; a
  barcode is ≤100 MB and a full run <1 GB, so intermediates fit with huge headroom
  and we get fast I/O + automatic cleanup. Mount a **size-capped** tmpfs (e.g. a
  few GB) and point each job's per-barcode subtree there
  (`run-barcode -o /scratch/<run>/<barcode>`).
- **Persistent disk for durable data only:** raw uploads and final deliverables
  (report HTML, `<alias>.final.fasta`, annotations, QC). The worker **must flush
  deliverables to persistent disk before the tmpfs subtree is reaped.**
- Rule of thumb: if losing it on reboot is fine, it lives in tmpfs; otherwise disk.

---

## Resource allocation (decided)

One `resources` module computes the split once; the web launcher and the worker
launcher both read from it.

- **cores** = detected (Linux: `len(os.sched_getaffinity(0))` → cgroup/container-aware;
  else `os.cpu_count()`). Default: use ALL; override with `--cores N` /
  `PLASVALIDATE_CORES`.
- **web_workers** = 4 by default (`--web-workers` / env) — the Gunicorn/uvicorn
  processes serving FastAPI.
- **pipeline** = `max(1, cores − web_workers)` — "the rest". Default: one pipeline
  worker per free core, `--threads 1` (max barcode concurrency, best for a large
  batch). Configurable via `--pipeline-workers` / `--pipeline-threads`, with the
  invariant `pipeline_workers × threads ≤ pipeline cores` (clamp + warn).

---

## Instruction 1 — Add the Postgres database (system of record)

**Goal:** durable, queryable state for runs, samples, clients, and jobs — replacing
the prototype's in-memory `ST.jobs` dict in `scripts/live_server.py`. Redis is only
the broker; it is **not** the system of record.

**Stack:** SQLAlchemy 2.0 + Alembic migrations. One `DATABASE_URL` env var selects
the backend, so dev and deploy differ only by connection string:
- dev: `sqlite:///./plasvalidate.db`
- deploy: `postgresql+psycopg2://user:pass@host:5432/plasvalidate`

**Steps**
1. `pip install sqlalchemy alembic psycopg2-binary` (in the web app's deps, not the
   `validation_engine` package).
2. Define models (`app/models.py`). Core tables:
   - **client** — `id, name, contact_email, created_at`
   - **run** — `id, name, operator_id, raw_path, sample_sheet_path, status,
     created_at` (one upload/batch)
   - **sample** — `id, run_id→run, barcode, alias, client_id→client, approx_size`
     (this row **is** the barcode→alias→client mapping the whole project hinges on)
   - **job** — `id, sample_id→sample, status[pending|running|done|error],
     verdict[PASS|WARN|FAIL], length, circular, agreement, worker, started_at,
     finished_at, error, subtree_path, deliverables_path` (one per barcode = one
     `run_barcode` unit)
   - **user** — `id, email, role[operator|client], client_id→client (null for
     operators), password_hash` (feeds Instruction 2)
3. Alembic: `alembic init migrations`; point `sqlalchemy.url` at `DATABASE_URL`;
   `alembic revision --autogenerate -m "initial"`; `alembic upgrade head`.
4. FastAPI DB dependency (`app/db.py`): a `get_session()` that yields a SQLAlchemy
   session per request.
5. **Wire the worker to the DB.** When a job dequeues: set `job.status=running`,
   `started_at`. On completion: read the run's `qc_summary.tsv` / final artifacts
   and write `verdict, length, circular, agreement, finished_at, deliverables_path`
   (or `error`). The dashboard/report endpoints then query `job`/`sample` instead of
   the in-memory dict.

**Acceptance**
- Job state survives a web/worker restart (no lost dashboard).
- `SELECT … FROM sample WHERE client_id = :id` returns exactly one client's samples.
- Swapping `DATABASE_URL` from SQLite to Postgres needs no code change.

---

## Instruction 2 — Authentication + the two actors (access control)

**Goal:** operators see/manage everything; **clients see only their own samples**.
This is the per-client isolation the product exists to provide.

**Mechanism (local-first, keep simple):** email + password with hashed passwords
(`passlib[bcrypt]`), session cookies or JWT via FastAPI. External OAuth/SSO can come
later; the role model below doesn't change.

**Steps**
1. `pip install "passlib[bcrypt]" python-jose[cryptography]` (or `itsdangerous` for
   signed session cookies).
2. Login endpoint: verify `password_hash`, issue a session cookie / JWT carrying
   `user_id, role, client_id`.
3. FastAPI dependencies (`app/auth.py`):
   - `current_user()` — resolve the session; 401 if none.
   - `require_operator()` — 403 unless `role == operator`.
   - `authorize_sample(sample_id, user)` — operators pass; clients pass **only if
     `sample.client_id == user.client_id`**; else 404 (prefer 404 over 403 so URLs
     don't leak existence).
4. Apply the checks on **every** sample/report/deliverable route. The client-facing
   report and download endpoints run `authorize_sample` before returning anything.
5. **Client↔sample assignment** (the ingest gap): MinKNOW data carries no client
   mapping. Operators set `sample.client_id` at upload time — from a `client` column
   added to the sample sheet, or a small "assign barcodes → clients" step in the
   operator UI. Nothing is client-visible until it's assigned.

**Acceptance**
- A logged-in client `GET`ing another client's report → 404, even with the exact URL.
- Operator sees all samples across runs; client sees only theirs.
- Unauthenticated request → redirected to login.

---

## Instruction 4 — Fix the upload flow; gate the download flow

**Goal:** uploads go **through** FastAPI (auth + validation), never NGINX→disk
directly. Downloads are **authorized by FastAPI, then streamed by NGINX** (fast
static serving without bypassing auth).

### Uploads: NGINX → FastAPI → disk
1. NGINX: raise `client_max_body_size` (e.g. `2g`) so large `fastq_pass` uploads
   aren't rejected; keep `proxy_request_buffering off` so NGINX streams to the app
   rather than buffering the whole body.
2. FastAPI: accept the upload with `UploadFile` / `request.stream()` and **stream it
   to persistent disk in chunks** (never load a GB into RAM). Land it under
   `/<persistent>/uploads/<run_id>/`.
3. Validate + register: confirm it's a `fastq_pass` with `barcode*` dirs, create the
   `run` row, parse the sample sheet into `sample` rows (Instruction 1), require the
   caller be an operator (Instruction 2).
4. For very large / flaky uploads, consider a resumable protocol (tus) later; the
   streaming path above is the v1.

### Downloads: FastAPI authorizes, NGINX serves (X-Accel-Redirect)
1. Keep the deliverables dir **internal** in NGINX so it's not directly reachable:
   ```nginx
   location /internal/deliverables/ {
       internal;
       alias /data/deliverables/;
   }
   ```
2. Client hits a FastAPI route, e.g. `GET /samples/{id}/report`. FastAPI runs
   `authorize_sample`, then returns an empty body with:
   ```
   X-Accel-Redirect: /internal/deliverables/<client>/<sample>.report.html
   Content-Type: text/html
   ```
   NGINX intercepts the header and streams the file efficiently. Python never
   ships the bytes; the file is unreachable without passing the auth check.

**Acceptance**
- Uploading requires an operator session; anonymous upload → 401.
- A GB `fastq_pass` uploads without the web process OOMing.
- A client cannot fetch another client's deliverable even by guessing the internal
  path (it 404s at the app and the internal location isn't directly routable).

---

## Not covered here (already agreed / acknowledged)

- **Worker provisioning (#5):** containerize the worker with the bioinformatics
  toolchain baked in (Flye, Medaka, pLannotate in their separate conda envs — the
  env-isolation reason). Web tier stays a light image; workers are the heavy,
  independently-scaled ones.
- **Redis durability:** enable AOF/RDB so a Redis restart doesn't silently drop
  queued jobs.

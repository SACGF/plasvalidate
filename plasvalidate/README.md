# PlasValidate portal

The web/product layer over the `validation_engine` pipeline. A user uploads a
sequencing run; the portal fans each barcode out to pipeline workers as an isolated
job and returns a standalone validation report per sample.

> The root [README.md](../README.md) and the [docs/](../docs/) folder are the main
> documentation: what PlasValidate does, [how the pipeline works](../docs/architecture.md)
> and [how to run your own copy](../docs/running-locally.md).
> [docs/configuration.md](../docs/configuration.md) lists the portal's environment
> variables and [docs/deploy.md](../docs/deploy.md) covers running a public server. This
> file is the module map for people working in this package.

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
**`web_workers` (default 2)** + **the rest as pipeline workers** (one tool-thread each
by default). On a small host, tune it with the `PLASVALIDATE_WEB_WORKERS` /
`_PIPELINE_WORKERS` / `_PIPELINE_THREADS` variables (see
[docs/configuration.md](../docs/configuration.md) and [docs/deploy.md](../docs/deploy.md)).

## Module map

| Module | Responsibility |
|---|---|
| `app.py` | FastAPI routes: auth, upload wizard, runs, reports, share links, admin, public `/demo` |
| `jobs.py` | RQ job definitions; runs the engine per barcode; the watchdog |
| `services.py` | Run/sample registration, retention and purging, deleting raw reads |
| `portal_settings.py` | Retention limits a superuser changes on `/admin/settings` (env vars are the defaults) |
| `audit.py` | The deletion records: what was deleted or changed, when, by whom (no emails stored) |
| `api_tokens.py`, `api_v1.py` | API tokens (hashed, scoped, revocable) and the `/api/v1` app (docs/api.md) |
| `qc_json.py` | `qc.json`, each sample's QC record as JSON (schema_version 1) |
| `references.py` | Reference sets and reference-validation job dispatch |
| `refreport.py` | Renders the reference-validation comparison report |
| `models.py` | SQLAlchemy models (User, Run, Sample, Job, Configuration, reference sets and design comparisons) |
| `configs.py` | Named pipeline/QC configurations, merged over engine defaults, and the portal's safety caps |
| `auth.py` | Sessions, access control, login and share-link throttling; pluggable backend |
| `db.py` | Engine/session setup and the additive schema updates |
| `config.py` | Settings, paths, secrets, quotas |
| `resources.py` | Core and memory split: web workers vs pipeline workers vs tool threads |
| `reporting.py` | Wraps `plasvalidate/report/generate_report.py` to build the sample report |
| `report/` | The self-contained HTML report: its sources and build (see [report/README.md](report/README.md)) |
| `queue_drain.py` | `drain` and `resume`: let running barcodes finish before a redeploy |
| `redeploy.py` | The Workers page's Redeploy button: leaves a request for the server's systemd unit, reads its status |
| `errorlog.py` | The admin error log: copies every ERROR record into the database for the Errors page |
| `cli.py` | `serve`, `plan`, `worker`, `dev`, `initdb`, `createuser`, `unblock-login`, `drain`, `resume`, `--version` |
| `templates/`, `static/` | Jinja page templates, styles and scripts |
| `example_data/` | Bundled ONT sample behind **Generate example run** and **Run sample data**, plus the report and deliverables served by the public `/demo` |

## Run

```bash
python -m plasvalidate initdb
python -m plasvalidate createuser --email you@lab.org --superuser    # asks for the password

python -m plasvalidate serve                     # gunicorn web tier + RQ workers (Linux/WSL)
# or, for local dev:
python -m plasvalidate dev --reload              # single-process uvicorn
python -m plasvalidate worker                    # one extra pipeline worker
python -m plasvalidate unblock-login --all       # clear login lockouts
```

`createuser` asks for the password twice, or reads it from standard input with
`--password-stdin`; it refuses one given on the command line, where other users can see it
in `ps`.

The portal needs a running **Redis** (broker). `serve` starts a private one if none is
running, but that one keeps nothing on disk, so a server should run Redis as a system
service. Postgres is optional (SQLite is the default).

## Access model

- **Accounts.** One flat role. Anyone can register from the sign-in page with an email
  and password, or sign in with GitHub where the server has it configured. A superuser
  (made with `createuser --superuser`) sees and manages every user's runs and gets the
  **Workers** admin page; everyone else sees only their own. Access control is by
  **run owner**.
- **No login.** `/demo` runs the bundled sample, or the visitor's own reads, without an
  account. These runs belong to an internal account (`sample@plasvalidate.internal`),
  wait behind signed-in work on a lower-priority queue, use the Default configuration, and
  are limited per client: one run at a time, up to 96 barcodes (see
  [docs/deploy.md](../docs/deploy.md)). An upload lands on its own run page, and that link
  is the only way back to the results.
- **Share links.** Every run has a read-only run page at `/r/run/<token>`, listing its
  samples with live status, and every report has its own link at `/r/<token>`. The tokens
  are long and random. Anyone with a link can view and download what it points to and
  nothing else: a report link never reaches its sibling samples, and nothing reached
  through a share link can change a run. Owners copy both kinds of link from the run's page
  in the console.
- **Deleting.** A submitted run's delete, and removing or clearing its samples or deleting its
  raw reads, is confirmed by the server (a signed 15-minute token, and the run's name typed for
  a whole run) and recorded in the audit trail (audit.py), which its owner sees on their
  Activity page. A no-login run is never deleted from its link; it goes when its time is up.
- **API tokens.** With `PLASVALIDATE_API` on, an account can make tokens for `/api/v1`
  (api_v1.py). A token is Bearer-only, never reads the session, and never has superuser
  rights: it sees what its account owns and its labs hold. See SECURITY.md.
- **GitHub sign-in.** A GitHub sign-in never enters an existing password account.
  Registration doesn't verify email addresses, so matching on email could hand an account
  to whoever holds the GitHub address while someone else still knows its password. When an
  account already has the GitHub account's email, sign-in is refused. When the owner then
  signs in with their password in the same browser, a bar at the bottom of the page offers
  **Link GitHub**; from then on either way works. A GitHub identity with no account gets a new GitHub-only account, matched from
  then on by GitHub's stable user id, and only a verified GitHub email is ever used.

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
5. The console shows live progress; each finished sample has its own report and share
   link.

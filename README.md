# PlasValidate

Hands-free validation of engineered plasmids from Oxford Nanopore (ONT) long-read
sequencing. Upload your reads, and PlasValidate assembles the plasmid from scratch
(no reference needed), polishes it, annotates it, runs QC, and shows per-base read
support - all in the browser, with a client-ready report at the end.

Live at **[plasvalidate.com](https://plasvalidate.com)**.

## What's in the box

The repo is two cooperating packages:

- **`validation_engine`** - the analysis pipeline (the science). A pure-Python
  orchestration layer that drives established bioinformatics tools as subprocesses;
  it does not reimplement algorithms.
- **`plasvalidate`** - a FastAPI web portal that runs the engine as a multi-user
  service: uploads, a job queue, a live console, per-user results, and reports.

## What it does

- **Reference-free de novo assembly.** Reconstructs the plasmid with no expected
  sequence, so it catches the unexpected (wrong plasmid, unintended size, junk).
- **Adaptive, size-aware recovery.** Predicts the plasmid size from the reads,
  subsamples until it forms a consensus, then uses every available read for a
  whole-sample consensus. If the reads suggest several sizes, it assembles each
  candidate and picks the best.
- **Tandem / concatemer handling.** Detects when a result is k copies of one unit,
  automatically re-runs at the monomer size, and presents both.
- **Explainable QC.** A PASS / WARN / FAIL verdict where every check shows its
  value against the threshold, and every threshold is operator-tunable.
- **Base-support viewer.** A Sanger-style, per-base view of how the reads support
  the consensus, with zoom and a marker on the plasmid map.
- **A client-ready report** per sample (plasmid map, features, QC, base support),
  downloadable as FASTA / GenBank / a full export.

## Pipeline stages

`concat -> host-filter -> trim/QC -> size-predict -> adaptive subsample ->
Flye assembly -> de-concatenate -> reconcile (size-anchored) -> read-anchored
consensus -> Medaka polish -> reorient -> pLannotate annotation ->
(optional) reference comparison -> per-base support pileup`

## Portal

Per-user accounts (self-service registration); a guided **upload -> configure ->
submit** flow; a live console with progress donuts and QC summaries; reusable
pipeline/QC **configurations**; a bundled example run; and an operator **Workers**
page with live CPU / RAM / storage. Raw reads are transient (deleted once a run
finishes); results are kept for a retention window (7 days by default) and then
auto-removed.

## Tech stack

FastAPI + gunicorn/uvicorn, Jinja templates, SQLAlchemy (SQLite for local, Postgres
for deploy), Redis + RQ for the job queue. Pipeline tools from bioconda: Flye,
Medaka, pLannotate, minimap2 (via `mappy`), samtools/bcftools.

## Quick start (local)

```bash
mamba env create -f environment.yml      # or: conda env create -f environment.yml
conda activate plasvalidate
pip install -e ".[web]"
plannotate setupdb                        # download pLannotate's databases (once)

plasvalidate initdb                       # create the SQLite schema
plasvalidate createuser --email you@lab.org --password '...' --superuser
plasvalidate serve                        # web tier + pipeline workers on :8000
```

Then open http://127.0.0.1:8000. For a production deployment (systemd, NGINX, TLS,
a persistent volume), see **[INSTALL.md](INSTALL.md)**.

## Command line

Two CLIs are installed:

- `plasvalidate` - the portal: `serve`, `worker`, `dev`, `initdb`, `createuser`.
- `validation-engine` - the pipeline directly, for headless/CLI runs.

## Repository layout

```
placementproj/
├── validation_engine/   # the analysis pipeline (steps/, qc, config, cli)
├── plasvalidate/         # the FastAPI portal (app, jobs, services, templates, static)
│   └── example_data/     # bundled example run
├── scripts/              # report templates + redeploy.sh
├── environment.yml       # conda environment (bioconda tools + python)
├── pyproject.toml        # package + entry points
├── INSTALL.md            # deployment guide
└── docs/
```

## Configuration (environment variables)

The portal reads these (all optional; sensible defaults):

| Variable | Purpose | Default |
|---|---|---|
| `PLASVALIDATE_DATA_DIR` | persistent storage (uploads + deliverables + DB) | `data/plasvalidate` |
| `DATABASE_URL` | SQLite (local) or Postgres (deploy) | SQLite in the data dir |
| `REDIS_URL` | job-queue broker | `redis://127.0.0.1:6379/0` |
| `PLASVALIDATE_SECRET_KEY` | session-cookie signing key | persisted per data dir |
| `PLASVALIDATE_WEB_WORKERS` / `_PIPELINE_WORKERS` / `_PIPELINE_THREADS` | resource split | auto |
| `PLASVALIDATE_AUTH_BACKEND` | `local` \| `ldap` \| `oauth` | `local` |
| `PLASVALIDATE_HTTPS_ONLY` | mark the session cookie Secure | off |
| `PLASVALIDATE_MAX_RUN_GB` | per-run upload cap | 20 |
| `PLASVALIDATE_MAX_DISK_PCT` | pause uploads above this % full | 75 |
| `PLASVALIDATE_RETENTION_DAYS` | keep results this many days | 7 |

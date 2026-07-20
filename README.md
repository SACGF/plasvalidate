# PlasValidate

Reference-free validation of engineered plasmids from Oxford Nanopore (ONT) long-read
sequencing.

PlasValidate assembles a plasmid de novo from raw reads, polishes and annotates it,
runs QC, and produces a standalone, self-contained report for every sample — with an
explainable PASS / WARN / FAIL verdict reached from the reads alone. A design size or
reference sequence can corroborate the verdict, but is never required.

Deployed at [plasvalidate.com](https://plasvalidate.com). An example report can be viewed
at [/demo](https://plasvalidate.com/demo) without an account, and the pipeline can be run
entirely from the command line with no portal and no registration.

---

## Contents

- [Overview](#overview)
- [Capabilities](#capabilities)
- [Architecture](#architecture)
- [Pipeline](#pipeline)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Command-line interface](#command-line-interface)
- [Configuration](#configuration)
- [Benchmark](#benchmark)
- [Testing](#testing)
- [Repository layout](#repository-layout)
- [Status](#status)
- [License](#license)

## Overview

A cloning lab needs one question answered: **is this plasmid what we designed?**

The established tool for ONT plasmid validation, ONT's EPI2ME `wf-clone-validation`,
answers it well but emits a single run-wide summary covering all 96 barcodes at once.
A lab running plasmids for many separate submitters must then split that output by hand,
and the verdict is only as good as the reference and expected size supplied to it.

PlasValidate packages the same workflow as a multi-user service. Biologists upload a
complete multiplexed run, track each sample as it progresses, and receive one
self-contained report per sample. The verdict is derived intrinsically from read
evidence rather than from an operator-supplied expected size.

## Capabilities

| Capability | Description |
|---|---|
| **Reference-free de novo assembly** | Reconstructs the plasmid with no expected sequence, so unexpected outcomes (wrong plasmid, unintended size, junk) are detectable rather than silently accommodated. |
| **Adaptive, size-aware recovery** | Predicts plasmid size from the read-length distribution, then subsamples and assembles until independent replicates agree, rebuilding the consensus from all usable reads. Where the reads support several sizes, each candidate is assembled and the best-supported one selected. |
| **Explicit failure** | When reads and assemblies genuinely disagree, the pipeline reports `size_conflict` / FAIL rather than emitting a confident wrong answer. This is a deliberate design rule. |
| **Tandem / concatemer handling** | Detects assemblies that are *k* copies of a single unit (self-ligation) and recovers the monomer. |
| **Mixed-clone detection** | Flags preparations containing two plasmid populations by testing whether minority disagreements co-segregate across the same reads. A single averaged consensus of two clones is a silent failure mode that comparable tools do not report. |
| **Explainable QC** | PASS / WARN / FAIL where every check reports its measured value against its threshold, and every threshold is operator-tunable. |
| **Base-support viewer** | Sanger-style per-base view of read support for the consensus, with zoom and a linked marker on the plasmid map. |
| **Per-sample reporting** | One self-contained report per sample (plasmid map, features, QC, base support), downloadable as FASTA, GenBank, or a full export. |

## Architecture

Two cooperating Python packages:

- **`validation_engine`** — the analysis pipeline. A pure-Python orchestration layer
  that drives established bioinformatics tools as subprocesses; it deliberately does
  not reimplement algorithms the field has already solved.
- **`plasvalidate`** — a FastAPI portal that runs the engine as a multi-user service:
  uploads, a job queue, a live console, per-user results, and report delivery.

**Stack.** FastAPI with gunicorn/uvicorn, Jinja templates, SQLAlchemy (SQLite locally,
PostgreSQL in deployment), Redis and RQ for the job queue. Pipeline tools are installed
from bioconda: Flye, Medaka, pLannotate, minimap2 (via `mappy`), dnaapler,
samtools/bcftools.

## Pipeline

Each barcode is processed in an isolated stage subtree, then published into the
canonical run layout:

```
01_concat → 02_filter (host, optional) → 03_trim → 04_predict (size from read lengths)
  → 05_subsample → 06_assemble (Flye) → 07_deconcat → 08_reconcile (size-anchored)
  → 08b_refine (read-anchored consensus) → 09_polish (Medaka) → 10_reorient (dnaapler)
  → 11_annotate (pLannotate) → 12_variants (optional, requires --references)
  → 13_support (per-base pileup) → 14_heterogeneity (mixed-clone verdict)
```

Stages worth noting:

- **Adaptive subsampling** (`adaptive.py`) draws the full candidate pool up front, then
  assembles lazily — best batch first — stopping as soon as one length cluster wins a
  majority *and* matches the size evidence. Assembly dominates runtime, so the common
  case performs the minimum work.
- **Size-anchored reconcile** (`steps/reconcile.py`) clusters replicate assemblies and
  ranks them against the size anchors, discarding fragments and collapsed multimers.
  Mis-assemblies err short, so proximity to the read-length prediction outranks raw
  vote count. With no anchors available it falls back to the best-supported cluster,
  which is what makes a size-free verdict possible.
- **Read-anchored refine** (`steps/refine.py`) realigns every full-length read to the
  draft and majority-calls with indels, allowing the consensus to grow or shrink to
  what the reads support before Medaka runs.
- **Mixed-clone detection** (`steps/heterogeneity.py`) identifies variable positions,
  then tests whether the same reads carry the alternate base across many of them.
  Random basecalling error scatters; a genuine second species co-segregates.
- **Fallbacks** (`steps/read_consensus.py`) fire only on `size_conflict`: an alternative
  assembler, then a read-guided abPOA consensus built from full-length reads. Both are
  re-checked against the size anchor.

External tools driven as subprocesses: **Flye** (assembly), **Medaka** (polishing),
**pLannotate** (annotation), **minimap2/mappy** (alignment), **dnaapler** (canonical
rotation), **abPOA** (read-guided consensus).

## Installation

> **Linux or WSL is required.** `mappy`, the minimap2 Python binding, does not build on
> Windows Python.

```bash
mamba env create -f environment.yml     # or: conda env create -f environment.yml
conda activate plasvalidate
pip install -e ".[web]"
plannotate setupdb                      # download pLannotate's databases (once)
```

Install the package in editable mode (`-e`) as shown.

For a production deployment — systemd, a persistent volume, and one-command redeploys —
see **[INSTALL.md](INSTALL.md)**.

## Quick start

```bash
plasvalidate initdb                                     # create the SQLite schema
plasvalidate createuser --email you@lab.org --password '...' --superuser
plasvalidate serve                                      # web tier + pipeline workers
```

The portal serves on `http://127.0.0.1:8000`. Sign in with the account created above,
then choose **+ New run → Generate example run** to exercise the full workflow on
bundled ONT data without uploading anything.

**Portal features.** Self-service registration with per-user accounts; a guided
upload → configure → submit flow; a live console with progress indicators and QC
summaries; reusable pipeline and QC configurations; and an admin **Workers** page
exposing live CPU, RAM and storage, per-user usage, and login-lockout controls.

**Public demo.** `/demo` serves a complete example report with no account required. It is
a pre-generated report rather than a live run: with a single pipeline worker, anonymous
job submission would let one visitor monopolise the worker, so the demo performs no
compute and writes no state.

**Storage and retention.** Raw reads are retained for 24 hours after a run completes so
a sample can be requeued without re-uploading, then removed. Results are retained for
7 days (configurable). A per-run upload cap and per-user quota apply, and uploads pause
automatically when the server runs low on disk.

## Command-line interface

Two console scripts are installed:

| Command | Purpose | Subcommands |
|---|---|---|
| `plasvalidate` | the web portal | `serve`, `worker`, `dev`, `initdb`, `createuser`, `unblock-login` |
| `validation-engine` | the pipeline, for headless runs | `auto`, `run-barcode`, `benchmark`, `qc`, `export`, plus each individual stage |

Pipeline-wide flags (for example `-p` for parallelism) are parsed by the top-level
parser and must be given **before** the subcommand:

```bash
python -m validation_engine -p 6 auto <fastq_pass_dir> -o <out_dir>
```

## Configuration

The portal is configured entirely through environment variables. All are optional and
have working defaults.

| Variable | Purpose | Default |
|---|---|---|
| `PLASVALIDATE_DATA_DIR` | persistent storage (uploads, deliverables, database) | `data/plasvalidate` |
| `PLASVALIDATE_SCRATCH_DIR` | transient pipeline scratch | tmpfs (`/dev/shm`) if present |
| `DATABASE_URL` | SQLite (local) or PostgreSQL (deployment) | SQLite in the data dir |
| `REDIS_URL` | job-queue broker | `redis://127.0.0.1:6379/0` |
| `PLASVALIDATE_SECRET_KEY` | session-cookie signing key | generated and persisted per data dir |
| `PLASVALIDATE_CORES` | total cores to plan against | auto-detected |
| `PLASVALIDATE_WEB_WORKERS` / `_PIPELINE_WORKERS` / `_PIPELINE_THREADS` | resource split | 4 / remainder / 1 |
| `PLASVALIDATE_AUTH_BACKEND` | `local` \| `ldap` \| `oauth` | `local` |
| `PLASVALIDATE_HTTPS_ONLY` | mark the session cookie `Secure` | off |
| `PLASVALIDATE_MAX_RUN_GB` | per-run upload cap | 20 |
| `PLASVALIDATE_USER_QUOTA_BYTES` | per-user storage quota | 5 GB |
| `PLASVALIDATE_MAX_DISK_PCT` | pause uploads above this % full | 75 |
| `PLASVALIDATE_RETENTION_DAYS` | retain results for this many days | 7 |
| `PLASVALIDATE_INPUT_RETENTION_HOURS` | retain raw reads for this many hours | 24 |
| `PLASVALIDATE_LOGIN_MAX_ATTEMPTS` / `_LOGIN_WINDOW_SECONDS` | failed-login lockout | 3 / 24h |

Additional tuning variables — `PLASVALIDATE_JOB_TIMEOUT`, `_STALL_TIMEOUT`,
`_LOST_GRACE`, `_MONITOR_INTERVAL`, `_COMPRESS_UPLOADS`, `_COMPRESS_ABOVE_PCT`, and
`_XACCEL_PREFIX` — are read in `plasvalidate/config.py`, `app.py`, and `jobs.py`.
Only `PLASVALIDATE_AUTH_BACKEND=local` is implemented; the `ldap` and `oauth` values
are reserved and currently raise `NotImplementedError`.

## Benchmark

PlasValidate was benchmarked head-to-head against EPI2ME `wf-clone-validation` (`sup`
basecalling, flowcell FBC24981) across a 96-plasmid production run, scored
automatically by `validation_engine/benchmark.py`.

The denominator is the **96 plasmids EPI2ME itself assembled**, so the comparison does
not credit PlasValidate for samples the reference tool also failed.

| Result | Count |
|---|---|
| Recovered an assembly | 93 / 96 |
| Byte-for-byte identical circular sequence to EPI2ME | 41 / 96 |
| Samples with any base substitution vs EPI2ME | 1 / 96 (2 bp, one sample) |

Across the full run, 92 of 93 assemblies carry zero base substitutions against the
reference tool. Differences from EPI2ME are almost entirely in length and indels rather
than base identity.

The 3 samples with no delivered assembly are counted as failures in every figure above.
On those, Flye collapsed and no assembly met the size evidence, so the pipeline declined
to emit one.

To reproduce:

```bash
python -m validation_engine benchmark \
  --run <run_dir> \
  --epi2me <epi2me_output_dir>/sup/FBC24981 \
  --sample-sheet <samplesheet.csv> \
  -o <run_dir>/benchmark.tsv
```

Sequencing data for this comparison is published by Oxford Nanopore at
<https://epi2me.nanoporetech.com/plasmid_2025.04/>. Raw reads, EPI2ME outputs, and
benchmark results are not distributed with this repository.

**Interpreting the results.** The benchmark also reports a `CLEANER` class (identical
sequence, shorter in our output). That class is treated as **unresolved** rather than
as a win: on those samples EPI2ME matches the design size exactly while PlasValidate
falls short of it, which is at least as consistent with our assembly dropping bases as
with EPI2ME carrying redundancy. It is excluded from the figures above.

Consensus-selection changes were additionally validated by replaying recorded per-
subsample data from all 93 replayable barcodes through the selection logic and diffing
against a baseline. The most recent such change moved 4 barcodes, all toward the EPI2ME
result, with no regressions. That validation was a one-off exercise against data not
distributed here; its conclusions are preserved as fixtures in
`tests/test_reconcile_outvote.py`.

### Comparison with related tools

| | PlasValidate | EPI2ME wf-clone-validation | Plasmidsaurus | Autocycler |
|---|---|---|---|---|
| Verdict without a reference | yes (intrinsic) | no (needs reference + thresholds) | no (delivers sequence) | n/a (assembler) |
| Reconcile | size-anchored, no operator size needed | Trycycler (human-guided) | single path | compacted DBG |
| Rotation | reference-free (dnaapler) | — | to origin | overlap-trim |
| Mixed-clone verdict | yes (read co-segregation) | no | flags only | no |
| Report | HTML, per-base support | standard | standard | none |
| Assembly | Flye × N subsamples, adaptive | Flye × 3 (or Canu) | miniasm sketch → Flye | multi-assembler consensus |

The two principal differentiators are the intrinsic, size-free verdict and the per-base
report. The field's accuracy frontier is ensemble assembly plus move-table polishing,
which PlasValidate does not yet match. The automated mixed-clone and structural verdict
is the gap not otherwise filled.

## Testing

Eleven test suites cover the components that must not silently regress: consensus
selection and the size out-vote, mixed-clone co-segregation, the read-guided fallback,
canonical rotation, fail-loud polishing, the alignment fast path, and the report's QC
checklist.

```bash
python -m unittest discover -s tests
```

The suites are deliberately **tool-free**: pure logic is separated from `mappy`, Flye
and Medaka, so the whole suite runs in under a second on any machine — including
Windows — with no bioinformatics stack installed. Run them from the repository root.

## Repository layout

```
plasvalidate/
├── validation_engine/    # analysis pipeline (steps/, adaptive, reconcile, qc, benchmark, cli)
├── plasvalidate/         # FastAPI portal (app, jobs, services, templates, static)
│   └── example_data/     # bundled example run + the public /demo report
├── benchmarks/           # third-party comparator recipes; vendors an Apache-2.0 script
├── scripts/              # report generation (generate_report.py, imported by the portal;
│                         #   report_template.html), standalone dev consoles, redeploy.sh
├── tests/                # tool-free unit suites
├── docs/                 # roadmap, feature specs, design notes
├── environment.yml       # conda environment (bioconda tools + python)
├── pyproject.toml        # packages and entry points
└── INSTALL.md            # deployment guide
```

The `plasvalidate/` package carries its own [module-level README](plasvalidate/README.md);
this file remains canonical.

## Status

Deployed and in use at [plasvalidate.com](https://plasvalidate.com). The core pipeline,
portal, reporting and QC are complete and benchmarked. More recent capabilities —
reference-free rotation, the mixed-clone verdict, and the read-guided fallback — are
implemented and unit-tested, with full acceptance runs on the sequencing instrument
still in progress.

Known gaps are tracked in
**[docs/pipeline_review_and_roadmap.md](docs/pipeline_review_and_roadmap.md)**: a
single-assembler path (an always-on multi-assembler ensemble is designed but not
built), limited variant-confidence reporting, and no structural-variant verdict against
the design.

Original scope and the input contract are recorded in
[docs/project-goal.md](docs/project-goal.md).

## License

Licensed under the **Creative Commons Attribution-NonCommercial 4.0 International
Licence (CC BY-NC 4.0)** — see [LICENSE](LICENSE).

Academic, research and educational use is free. Commercial use requires a separate
licence; contact the copyright holder.

Third-party components — the vendored Apache-2.0 comparator script and the external
tools the pipeline invokes as subprocesses — are listed in
[THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).

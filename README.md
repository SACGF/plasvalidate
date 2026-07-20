# PlasValidate

Hands-free validation of engineered plasmids from Oxford Nanopore (ONT) long-read
sequencing. Upload your reads, and PlasValidate assembles the plasmid from scratch
(no reference needed), polishes it, annotates it, runs QC, and shows per-base read
support, all in the browser, with a client-ready report at the end.

Live at **[plasvalidate.com](https://plasvalidate.com)**.

---

## The problem

A cloning lab needs one question answered: **is this plasmid what we designed?**

The established tool for ONT plasmid validation, ONT's own EPI2ME
`wf-clone-validation`, answers it well but produces a single run-wide summary for all
96 barcodes at once. A service lab running plasmids for many clients then has to split
that by hand, and the answer it gives is only as good as the reference and expected
size you feed it.

PlasValidate turns that workflow into a **service**: biologists upload a whole
multiplexed run, watch each sample progress live, and every sample comes out the other
end as its own standalone, client-ready report with an explainable PASS / WARN / FAIL
verdict. Crucially, it reaches that verdict **intrinsically**, from the reads alone. A
design size or reference can corroborate the answer, but is never required.

## What's in the box

Two cooperating packages:

- **`validation_engine`** — the analysis pipeline (the science). A pure-Python
  orchestration layer that drives established bioinformatics tools as subprocesses.
  It deliberately does not reimplement the algorithms the field has already solved.
- **`plasvalidate`** — a FastAPI web portal that runs the engine as a multi-user
  service: uploads, a job queue, a live console, per-user results, and reports.

## What it does

- **Reference-free de novo assembly.** Reconstructs the plasmid with no expected
  sequence, so it catches the unexpected (wrong plasmid, unintended size, junk).
- **Adaptive, size-aware recovery.** Predicts the plasmid size from the read lengths,
  subsamples and assembles until independent replicates agree, then rebuilds the
  consensus from every usable read. If the reads suggest several sizes, it assembles
  each candidate and picks the best-supported one.
- **Honest failure.** When the reads and the assemblies genuinely disagree, it says so
  (`size_conflict`, FAIL) rather than shipping a confident wrong answer. This is a
  design rule, not an accident.
- **Tandem / concatemer handling.** Detects when an assembly is k copies of one unit
  (self-ligation) and recovers the monomer.
- **Mixed-clone detection.** Flags a prep containing two plasmid populations by
  testing whether minority disagreements **co-segregate** across the same reads. A
  single averaged consensus of two clones is the most dangerous silent failure in
  cloning, and no comparable tool reports it.
- **Explainable QC.** A PASS / WARN / FAIL verdict where every check shows its value
  against its threshold, and every threshold is operator-tunable.
- **Base-support viewer.** A Sanger-style, per-base view of how the reads support the
  consensus, with zoom and a marker on the plasmid map.
- **A client-ready report** per sample (plasmid map, features, QC, base support),
  downloadable as FASTA / GenBank / a full export.

## Validated against the industry standard

Benchmarked head-to-head against **EPI2ME `wf-clone-validation`** (sup basecalling,
flowcell FBC24981) over a **96-plasmid** production run, scored automatically by
`validation_engine/benchmark.py` and reproducible with:

```bash
python -m validation_engine benchmark \
  --run <run_dir> \
  --epi2me <epi2me_outputs>/sup/FBC24981 \
  --sample-sheet ont_plasmid_validation/comparison_96/samplesheet.csv \
  -o <run_dir>/benchmark.tsv
```

The denominator is the **96 plasmids EPI2ME itself assembled**, so the comparison never
flatters us by counting samples the reference tool also failed.

| Result | Count |
|---|---|
| Recovered an assembly | **93 / 96** |
| Byte-for-byte identical circular sequence to EPI2ME | **41 / 96** |
| Samples with **any** base substitution vs EPI2ME | **1 / 96** (2 bp, one sample) |

Read that third row twice: across an entire 96-plasmid run, **92 of our 93 assemblies
carry zero base substitutions** against the reference tool. Where we differ from
EPI2ME, we differ on length and indels, essentially never on base identity.

The **3 samples we did not deliver** are the point rather than the caveat. On those,
Flye collapsed and no assembly met the size evidence, so the pipeline declined to ship
one. They are counted as failures in every number above. A validation tool that
quietly emits a wrong-length plasmid is worse than one that says "I could not resolve
this".

Consensus-selection changes are additionally guarded by a **replay harness**: the
recorded per-subsample data from all 93 replayable barcodes is re-run through the
selection logic and diffed against the baseline. The most recent such change moved 4
barcodes, **all toward the EPI2ME truth, with zero regressions**.

> Honest reading of the numbers. The benchmark also reports a `CLEANER` class (same
> sequence, ours shorter). We are treating that class as **unresolved** rather than as
> a win: on those samples EPI2ME lands exactly on the design size and we sit short of
> it, which is at least as consistent with our assembly dropping bases as with EPI2ME
> carrying redundancy. It is excluded from the headline above until we can tell those
> apart. See `runs/comparison_96_delivered/benchmark_summary.md`.

## What makes it different

| | PlasValidate | EPI2ME wf-clone-validation | Plasmidsaurus | Autocycler |
|---|---|---|---|---|
| Verdict without a reference | **yes (intrinsic)** | no (needs ref + thresholds) | no (delivers seq) | n/a (assembler) |
| Reconcile | **size-anchored, no operator size needed** | Trycycler (human-guided) | single path | compacted DBG |
| Rotation | **reference-free (dnaapler)** | — | to origin | overlap-trim |
| Mixed-clone verdict | **yes (read co-segregation)** | no | flags only | no |
| Report | **rich HTML, per-base support** | standard | standard | none |
| Assembly | Flye ×N subsamples, adaptive | Flye ×3 (or Canu) | miniasm sketch → Flye | multi-assembler consensus |

The two genuine differentiators are the **intrinsic, size-free verdict** and the
**rich per-base report**. The field's accuracy frontier is ensemble assembly plus
move-table polishing, which we do not yet match and do not claim to. The gap nobody
else fills is the automated **mixed-clone / structural verdict**, which is where the
most dangerous silent failures live.

## How it works

Each barcode runs through its own isolated stage subtree, which is then published into
the canonical run layout:

```
01_concat → 02_filter (host, optional) → 03_trim → 04_predict (size from read lengths)
  → 05_subsample → 06_assemble (Flye) → 07_deconcat → 08_reconcile (size-anchored)
  → 08b_refine (read-anchored consensus) → 09_polish (Medaka) → 10_reorient (dnaapler)
  → 11_annotate (pLannotate) → 12_variants (optional, needs --references)
  → 13_support (per-base pileup) → 14_heterogeneity (mixed-clone verdict)
```

The parts worth knowing about:

- **Adaptive subsampling** (`adaptive.py`) draws the whole candidate pool up front,
  then assembles lazily, best batch first, stopping as soon as one length cluster wins
  a majority *and* matches the size evidence. Assembly is the expensive step, so the
  common case does the minimum work.
- **Size-anchored reconcile** (`steps/reconcile.py`) clusters the replicate assemblies
  and ranks them against the size anchors, discarding fragments and collapsed
  multimers. Mis-assemblies err *short*, so proximity to the read-length prediction
  outranks raw vote count. With no anchors at all it still falls back to the
  best-supported cluster, which is what makes the size-free verdict possible.
- **Read-anchored refine** (`steps/refine.py`) realigns every full-length read to the
  draft and majority-calls **with indels**, so the plasmid can grow or shrink to what
  the reads actually support before Medaka ever sees it.
- **Mixed-clone detection** (`steps/heterogeneity.py`) finds variable positions, then
  asks whether the same reads carry the alternate base across many of them. Random
  basecalling error scatters; a real second species co-segregates.
- **Fallbacks on failure** (`steps/read_consensus.py`) only fire on a `size_conflict`:
  a different assembler, then a read-guided abPOA consensus built from full-length
  reads. Both are re-checked against the size anchor, so they recover the molecule or
  stay honestly failed.

External tools, all driven as subprocesses: **Flye** (assembly), **Medaka**
(polishing), **pLannotate** (annotation), **minimap2/mappy** (alignment),
**dnaapler** (canonical rotation), **abPOA** (read-guided consensus).

## Portal

Per-user accounts with self-service registration; a guided **upload → configure →
submit** flow; a live console with progress donuts and QC summaries; reusable
pipeline/QC **configurations**; a bundled example run so you can try it with no data
of your own; and an admin **Workers** page with live CPU / RAM / storage, per-user
usage and login-lockout controls.

**Storage and retention.** Raw reads are kept for **24 hours** after a run finishes so
a sample can be requeued or re-run without uploading again, then removed. Results are
kept for **7 days** (configurable), then the run and its deliverables are removed
automatically. Per-run upload cap and a per-user quota apply, and uploads pause
automatically if the server runs low on space.

## Tech stack

FastAPI + gunicorn/uvicorn, Jinja templates, SQLAlchemy (SQLite local, Postgres for
deploy), Redis + RQ for the job queue. Pipeline tools from bioconda: Flye, Medaka,
pLannotate, minimap2 (via `mappy`), dnaapler, samtools/bcftools.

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

Then open http://127.0.0.1:8000 and click **Generate example run** to see the whole
flow on real ONT data without uploading anything.

> The engine needs Linux or WSL: `mappy` (minimap2's Python binding) does not build on
> Windows Python. For a production deployment (systemd, NGINX, TLS, a persistent
> volume), see **[INSTALL.md](INSTALL.md)**.

## Command line

Two CLIs are installed:

- `plasvalidate` — the portal: `serve`, `worker`, `dev`, `initdb`, `createuser`,
  `unblock-login`.
- `validation-engine` — the pipeline directly, for headless runs: `auto`, `benchmark`,
  `qc`, plus each stage individually. Global flags (e.g. `-p`) go **before** the
  subcommand.

## Tests

11 test suites covering the parts that must not silently break: consensus selection
and the size out-vote, mixed-clone co-segregation, the read-guided fallback, canonical
rotation, fail-loud polishing, the alignment fast path, and the report's QC checklist.

```bash
python -m unittest discover -s tests
```

They are deliberately **tool-free**: the pure logic is separated from `mappy`/Flye/
Medaka so the whole suite runs in under a second on any machine, including Windows,
with no bioinformatics stack installed. Heavier changes are additionally validated by
the replay harness and the 96-sample benchmark.

## Status

Deployed and in use at [plasvalidate.com](https://plasvalidate.com). The core pipeline,
portal, reporting and QC are complete and benchmarked. Recent capabilities
(reference-free rotation, mixed-clone verdict, read-guided fallback) are implemented
and unit-tested, with full acceptance runs on the sequencing box still in progress.

Known gaps, tracked in **[docs/pipeline_review_and_roadmap.md](docs/pipeline_review_and_roadmap.md)**:
a single-assembler path (an always-on multi-assembler ensemble is designed but not
built), a thin variant-confidence story, and no structural-variant verdict against the
design yet.

## Repository layout

```
placementproj/
├── validation_engine/    # the analysis pipeline (steps/, adaptive, reconcile, qc, benchmark, cli)
├── plasvalidate/         # the FastAPI portal (app, jobs, services, templates, static)
│   └── example_data/     # bundled example run
├── scripts/              # generate_report.py (imported by the portal) + report_template.html, redeploy.sh
├── tests/                # tool-free unit suites
├── docs/                 # roadmap, feature specs, design notes
├── environment.yml       # conda environment (bioconda tools + python)
├── pyproject.toml        # packages + entry points
└── INSTALL.md            # deployment guide
```

## Configuration (environment variables)

The portal reads these (all optional; sensible defaults):

| Variable | Purpose | Default |
|---|---|---|
| `PLASVALIDATE_DATA_DIR` | persistent storage (uploads + deliverables + DB) | `data/plasvalidate` |
| `PLASVALIDATE_SCRATCH_DIR` | transient pipeline scratch | tmpfs (`/dev/shm`) if present |
| `DATABASE_URL` | SQLite (local) or Postgres (deploy) | SQLite in the data dir |
| `REDIS_URL` | job-queue broker | `redis://127.0.0.1:6379/0` |
| `PLASVALIDATE_SECRET_KEY` | session-cookie signing key | persisted per data dir |
| `PLASVALIDATE_CORES` | total cores to plan against | auto-detected |
| `PLASVALIDATE_WEB_WORKERS` / `_PIPELINE_WORKERS` / `_PIPELINE_THREADS` | resource split | 4 / rest / 1 |
| `PLASVALIDATE_AUTH_BACKEND` | `local` \| `ldap` \| `oauth` | `local` |
| `PLASVALIDATE_HTTPS_ONLY` | mark the session cookie Secure | off |
| `PLASVALIDATE_MAX_RUN_GB` | per-run upload cap | 20 |
| `PLASVALIDATE_USER_QUOTA_BYTES` | per-user storage quota | 5 GB |
| `PLASVALIDATE_MAX_DISK_PCT` | pause uploads above this % full | 75 |
| `PLASVALIDATE_RETENTION_DAYS` | keep results this many days | 7 |
| `PLASVALIDATE_LOGIN_MAX_ATTEMPTS` / `_LOGIN_WINDOW_SECONDS` | failed-login lockout | 3 / 24h |

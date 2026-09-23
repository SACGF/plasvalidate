# PlasValidate

A command-line-free plasmid validation and analysis pipeline.

PlasValidate is a web platform for Oxford Nanopore plasmid validation, built to be as easy
to use as possible. Its goal is to reduce both the number of steps and the command-line
expertise that validating a clone normally demands, so the scientist who made the plasmid
can do the whole thing themselves.

Upload a sequencing run and the rest is automatic. Every barcode
is assembled from scratch, polished, annotated, and quality-checked on its own, with live
progress for each, and comes back as a finished **standalone report per sample**: a clear
**PASS / WARN / FAIL** verdict plus the downloadable files (FASTA, GenBank, full export). It
replaces EPI2ME's single run-wide summary, where each clone is one row in a shared table,
with a polished, shareable result for each plasmid.

Because that verdict is derived de novo from the reads alone, no reference or expected size
is required, so a wrong plasmid or an unexpected size is detected rather than silently
accepted. It also flags mixed clones, preparations that contain two plasmid populations, by
testing whether the minority disagreements co-segregate across the same reads instead of
scattering as basecalling noise; a single consensus would otherwise average the two into one
confident-but-wrong sequence, a silent failure that comparable tools do not report. And when
the reads and the assemblies genuinely disagree on the size, the report says so
(`size conflict`) rather than presenting a confident wrong sequence.

Use it at **[plasvalidate.com](https://plasvalidate.com)**. See an
[example report](https://plasvalidate.com/demo) without an account.

---

## Contents

- [Who it is for](#who-it-is-for)
- [Capabilities](#capabilities)
- [Architecture](#architecture)
- [Pipeline](#pipeline)
- [Running it yourself](#running-it-yourself)
- [Command line](#command-line)
- [Configuration](#configuration)
- [Accuracy](#accuracy)
- [License](#license)

## Who it is for

Existing nanopore plasmid workflows require multiple steps, with the output of each tool
manually converted and passed into the next: the reads are assembled, the contig is checked
for circularity, rotated, annotated, converted to a viewable format, and its coverage
reviewed, each in a separate program. The process is slow and assumes bioinformatics
expertise.

PlasValidate consolidates this into a single platform for validation and analysis: the
sequencing reads are the only input, and the output is a finished report for each sample. The
assembly, circularity, rotation, annotation, QC, per-base read support, and downloadable files
are all produced together, with no intermediate files to move between tools.

## Capabilities

| Capability | Description |
|---|---|
| **Reference-free de novo assembly** | Reconstructs the plasmid with no expected sequence, so unexpected outcomes (wrong plasmid, unintended size, junk) are detectable rather than silently accommodated. |
| **Adaptive, size-aware recovery** | Predicts plasmid size from the read-length distribution, then subsamples and assembles until independent replicates agree, rebuilding the consensus from all usable reads. Where the reads support several sizes, each candidate is assembled and the best-supported one selected. |
| **Tandem / concatemer handling** | Detects assemblies that are *k* copies of a single unit (self-ligation) and recovers the monomer. |
| **Mixed-clone detection** | Flags preparations containing two plasmid populations by testing whether minority disagreements co-segregate across the same reads. A single averaged consensus of two clones is a silent failure mode that comparable tools do not report. |
| **Explainable QC** | PASS / WARN / FAIL where every check reports its measured value against its threshold, and every threshold is operator-tunable. |
| **Base-support viewer** | Sanger-style per-base view of read support for the consensus, with zoom and a linked marker on the plasmid map. |
| **Per-sample reporting** | One self-contained report per sample (plasmid map, features, QC, base support), downloadable as FASTA, GenBank, or a full export. |

## Architecture

Two cooperating Python packages:

- **`validation_engine`** is the analysis pipeline. A pure-Python orchestration layer that
  drives established bioinformatics tools as subprocesses. It deliberately does not
  reimplement algorithms the field has already solved.
- **`plasvalidate`** is the web portal that runs the engine as a multi-user service:
  uploads, a job queue, a live console, per-user results and report delivery.

**Stack.** FastAPI, Jinja templates, SQLAlchemy and Redis with RQ for the job queue.
Pipeline tools are installed from bioconda: Flye, Medaka, pLannotate, minimap2 (via
`mappy`), dnaapler, samtools/bcftools.

## Pipeline

Each barcode is processed in an isolated stage subtree, then published into the canonical
run layout:

```
01_concat → 02_filter (host, optional) → 03_trim → 04_predict (size from read lengths)
  → 05_subsample → 06_assemble (Flye) → 07_deconcat → 08_reconcile (size-anchored)
  → 08b_refine (read-anchored consensus) → 09_polish (Medaka) → 10_reorient (dnaapler)
  → 10b_polish (repolish, only if reorient rotated the sequence)
  → 11_annotate (pLannotate) → 12_variants (optional, requires --references)
  → 13_support (per-base pileup) → 14_heterogeneity (mixed-clone verdict)
  → 15_structural (structural-variant verdict)
```

Stages worth knowing about:

- **Adaptive subsampling** (`adaptive.py`) draws the full candidate pool up front, then
  assembles lazily, best batch first, stopping as soon as one length cluster wins a
  majority *and* matches the size evidence. Assembly dominates runtime, so the common case
  performs the minimum work.
- **Size-anchored reconcile** (`steps/reconcile.py`) clusters replicate assemblies and
  ranks them against the size anchors, discarding fragments and collapsed multimers.
  Mis-assemblies err short, so proximity to the read-length prediction outranks raw vote
  count. With no anchors available it falls back to the best-supported cluster, which is
  what makes a size-free verdict possible.
- **Read-anchored refine** (`steps/refine.py`) realigns every full-length read to the
  draft and majority-calls with indels, allowing the consensus to grow or shrink to what
  the reads support before Medaka runs.
- **Mixed-clone detection** (`steps/heterogeneity.py`) identifies variable positions, then
  tests whether the same reads carry the alternate base across many of them. Random
  basecalling error scatters; a genuine second species co-segregates.
- **Configurations.** The built-in default is the thorough setting (up to 12 subsamples per
  barcode). A **Fast** configuration (3 subsamples, about a third less assembly work) is
  offered alongside it in the portal, and on the command line as `--max-subsamples 3`.
- **Fallbacks** (`steps/read_consensus.py`) fire only on `size_conflict`: an alternative
  assembler, then a read-guided abPOA consensus built from full-length reads. Both are
  re-checked against the size anchor.

External tools driven as subprocesses: **Flye** (assembly), **Medaka** (polishing),
**pLannotate** (annotation), **minimap2/mappy** (alignment), **dnaapler** (canonical
rotation), **abPOA** (read-guided consensus).

## Running it yourself

Most people should just use [plasvalidate.com](https://plasvalidate.com). If you want your
own copy, it needs Linux or WSL, because `mappy` (minimap2's Python binding) does not build
on Windows Python.

```bash
mamba env create -f environment.yml     # or: conda env create -f environment.yml
conda activate plasvalidate
pip install -e ".[web]"
plannotate setupdb                      # download pLannotate's databases (once)

plasvalidate initdb                     # create the SQLite schema
plasvalidate createuser --email you@lab.org --password '...' --superuser
plasvalidate serve                      # web tier plus pipeline workers
```

That serves the portal on `http://127.0.0.1:8000`. Sign in with the account you just
created, then choose **+ New run → Generate example run** to exercise the whole workflow on
bundled ONT data without uploading anything.

Redis is required for the job queue (`apt install redis-server`). For a public server
(NGINX in front, systemd, HTTPS, the settings that matter), see [docs/deploy.md](docs/deploy.md).

**Storage and retention.** Raw reads are kept after a run finishes so a sample can be
requeued without re-uploading: 7 days with an account, 24 hours for a no-login run. Results
are kept for 30 days with an account and 7 days without one (all configurable). A per-run upload cap and a per-user quota apply, and uploads pause
automatically when the server runs low on disk.

## Command line

The portal is the product, but the engine is usable directly for headless or scripted runs.
Two console scripts are installed:

| Command | Purpose | Subcommands |
|---|---|---|
| `plasvalidate` | the web portal | `serve`, `worker`, `dev`, `initdb`, `createuser`, `unblock-login` |
| `validation-engine` | the pipeline directly | `auto`, `run-barcode`, `benchmark`, `qc`, `export`, plus each individual stage |

Pipeline-wide flags (for example `-p` for parallelism) are parsed by the top-level parser
and must be given **before** the subcommand:

```bash
python -m validation_engine -p 6 auto <fastq_pass_dir> -o <out_dir>
```

## Configuration

The portal is configured through environment variables. All are optional and have working
defaults.

| Variable | Purpose | Default |
|---|---|---|
| `PLASVALIDATE_DATA_DIR` | persistent storage (uploads, deliverables, database) | `data/plasvalidate` |
| `PLASVALIDATE_SCRATCH_DIR` | transient pipeline scratch | tmpfs (`/dev/shm`) if present |
| `DATABASE_URL` | SQLite or PostgreSQL | SQLite in the data dir |
| `REDIS_URL` | job-queue broker | `redis://127.0.0.1:6379/0` |
| `PLASVALIDATE_SECRET_KEY` | session-cookie signing key | generated and persisted per data dir |
| `PLASVALIDATE_CORES` | total cores to plan against | auto-detected |
| `PLASVALIDATE_WEB_WORKERS` / `_PIPELINE_WORKERS` / `_PIPELINE_THREADS` | resource split | 4 / remainder / 1 |
| `PLASVALIDATE_AUTH_BACKEND` | `local` \| `ldap` \| `oauth` | `local` |
| `PLASVALIDATE_HTTPS_ONLY` | mark the session cookie `Secure` | off |
| `PLASVALIDATE_MAX_RUN_GB` | per-run upload cap | 20 |
| `PLASVALIDATE_USER_QUOTA_BYTES` | per-user storage quota | 50 GB |
| `PLASVALIDATE_MAX_DISK_PCT` | pause signed-in uploads above this % full | 90 |
| `PLASVALIDATE_ANON_MAX_DISK_PCT` | pause no-login uploads above this % full (the sample run stays on) | 75 |
| `PLASVALIDATE_RETENTION_DAYS` | retain a signed-in user's results for this many days | 30 |
| `PLASVALIDATE_INPUT_RETENTION_HOURS` | retain a signed-in user's raw reads for this many hours | 168 |
| `PLASVALIDATE_ANON_RETENTION_DAYS` | retain a no-login run's results for this many days | 7 |
| `PLASVALIDATE_ANON_INPUT_RETENTION_HOURS` | retain a no-login run's raw reads for this many hours | 24 |
| `PLASVALIDATE_LOGIN_MAX_ATTEMPTS` / `_LOGIN_WINDOW_SECONDS` | failed-login lockout | 3 / 24h |

Additional tuning variables (`PLASVALIDATE_JOB_TIMEOUT`, `_STALL_TIMEOUT`, `_LOST_GRACE`,
`_MONITOR_INTERVAL`, `_COMPRESS_UPLOADS`, `_COMPRESS_ABOVE_PCT`, `_XACCEL_PREFIX`) are read
in `plasvalidate/config.py`, `app.py` and `jobs.py`. Only
`PLASVALIDATE_AUTH_BACKEND=local` is implemented; `ldap` and `oauth` are reserved and
currently raise `NotImplementedError`. "Sign in with GitHub" is separate from that setting:
it is additive, and goes live when `PLASVALIDATE_GITHUB_CLIENT_ID`/`_SECRET` are set.

For a public deployment (NGINX, systemd, HTTPS), see [docs/deploy.md](docs/deploy.md).

## Accuracy

Ease of use is worth nothing if the answer is wrong, so PlasValidate was scored over a
96-plasmid run (flowcell FBC24981, `sup` basecalling) against both EPI2ME `wf-clone-validation`
and the design references (the true sequences), using `validation_engine/benchmark.py`.

**EPI2ME was given each plasmid's expected size** (the sample sheet's `approx_size`), because
that is the input it expects. **PlasValidate was given none of it**, because that is the goal:
hands-free validation from the long reads alone, with no command line, no reference, no expected
size, nothing to supply. The two are not run on equal footing, and that is the point, to show
what PlasValidate recovers with none of the design information EPI2ME is handed. Even so, it
matches the design on more plasmids than the size-guided EPI2ME:

| vs the design reference | PlasValidate (reads only) | EPI2ME (given the size) |
|---|---|---|
| Recovered an assembly | **96 / 96** | 96 / 96 |
| Correct sequence | **89 / 96** | 86 / 96 |

Per sample, PlasValidate **matches or improves on EPI2ME on 94 of 96**. Where it is better, it
is byte-for-byte correct against the design where EPI2ME carries a stray indel, and on a
concatemer it recovers the true single-copy plasmid where EPI2ME emits a lossy double.

The two where EPI2ME edges ahead (barcodes 11 and 17) are **inverted-repeat plasmids**: a large
invertible segment can be assembled in either orientation, and from the reads alone there is
genuinely no way to tell which one matches the design. This is no fault of PlasValidate's
assembly, it is a property of the molecule. If a reference sequence is supplied (`--references`),
the design information EPI2ME's run was given, they match. They are the only two samples where
that withheld information changes the outcome.

PlasValidate is also **faster**, on the same 16-core hardware:

| Runtime, 96 plasmids | PlasValidate (reads only) | EPI2ME (given the size) |
|---|---|---|
| Full run | **~65 min** | ~82 min |
| Per plasmid | ~40 s (amortised) | N/A (run-wide) |

About 20% quicker than EPI2ME's assembly-ensemble-plus-Trycycler workflow, and per plasmid rather
than run-wide because each barcode is processed as its own isolated job. These are also
PlasValidate's **maximum-sensitivity** settings; the adaptive subsampling is tuneable, so a
lighter run (for example `--max-subsamples 3`) roughly halves the runtime again when full
sensitivity is not needed.

No sample was dropped. Where Flye collapses or wedges on a structurally-hard plasmid, a Flye
timeout plus the fallback assembler (miniasm+minipolish) and a read-guided consensus recover it
rather than emitting nothing, so every plasmid EPI2ME produced was recovered.

To reproduce (PlasValidate gets no size; EPI2ME's outputs already used it):

```bash
python -m validation_engine auto <fastq_pass_dir> -o <run_dir>            # predicted-only, no size
python -m validation_engine benchmark \
  --run <run_dir> \
  --epi2me <epi2me_output_dir>/sup/FBC24981 \
  --sample-sheet <samplesheet.csv> \
  -o <run_dir>/benchmark.tsv
```

Sequencing data for this comparison is published by Oxford Nanopore at
<https://epi2me.nanoporetech.com/plasmid_2025.04/>. Raw reads, EPI2ME outputs and benchmark
results are not distributed with this repository.

### Related tools

| | PlasValidate | EPI2ME wf-clone-validation | Plasmidsaurus | Autocycler |
|---|---|---|---|---|
| Verdict without a reference | yes (intrinsic) | no (needs reference and thresholds) | no (delivers sequence) | n/a (assembler) |
| Reconcile | size-anchored, no operator size needed | Trycycler (human-guided) | single path | compacted DBG |
| Rotation | reference-free (dnaapler) | not applicable | to origin | overlap-trim |
| Mixed-clone verdict | yes (read co-segregation) | no | flags only | no |
| Report | HTML, per-base support | standard | standard | none |
| Assembly | Flye × N subsamples, adaptive | Flye × 3 (or Canu) | miniasm sketch → Flye | multi-assembler consensus |

These are all good tools, and several are more accurate on raw assembly than PlasValidate
is: the field's accuracy frontier is ensemble assembly plus move-table polishing, which it
does not yet match. What none of them offer is the whole path from a folder of reads to a
finished, shareable answer without the user assembling that path themselves. The automated
mixed-clone and structural verdict is the one analysis gap not otherwise filled.

## License

Licensed under the **Creative Commons Attribution-NonCommercial 4.0 International Licence
(CC BY-NC 4.0)**. See [LICENSE](LICENSE).

Academic, research and educational use is free. Commercial use requires a separate licence;
contact the copyright holder.

Third-party components, meaning the external tools the pipeline invokes as subprocesses, are
listed in [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).

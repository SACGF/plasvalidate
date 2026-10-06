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
is required, so an unexpected size or a mixed prep shows in the report rather than being
silently accepted; whether the sequence is the plasmid you designed needs a comparison with the
design, which the portal and `--references` offer. It also fails mixed clones, preparations that contain two versions of a plasmid, by
testing whether the minority disagreements co-segregate across the same reads instead of
scattering as basecalling noise; a single consensus would otherwise average the two into one
confident-but-wrong sequence, a silent failure that most comparable tools do not report. A sample
that holds a second, different plasmid fails too, from the plasmid-length reads the delivered
sequence does not explain, and a second version that differs at only one or two positions is
flagged with where it differs. And when
the reads and the assemblies genuinely disagree on the size, the report says so
(`size conflict`) rather than presenting a confident wrong sequence.

Use it at **[plasvalidate.com](https://plasvalidate.com)**. See an
[example report](https://plasvalidate.com/demo), run your own reads, and compare a finished
sample against its design, all without an account.

---

## Contents

- [Who it is for](#who-it-is-for)
- [Capabilities](#capabilities)
- [Architecture](#architecture)
- [Pipeline](#pipeline)
- [Running it yourself](#running-it-yourself)
- [Command line](#command-line)
- [Configuration](#configuration)
- [Pipeline settings](#pipeline-settings)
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
| **Reference-free de novo assembly** | Reconstructs the plasmid with no expected sequence, so unexpected outcomes (an unintended size, a second plasmid, junk) show in the report rather than being silently accommodated; confirming that it is your design needs **Compare to a design**. |
| **Adaptive, size-aware recovery** | Predicts plasmid size from the read-length distribution, then subsamples and assembles until independent replicates agree, rebuilding the consensus from all usable reads. Where the reads support several sizes, each candidate is assembled and the best-supported one selected. |
| **Tandem / concatemer handling** | Detects assemblies that are *k* copies of a single unit (self-ligation) and recovers the monomer, and tells them from a plasmid built from a long repeat by how the copies differ. |
| **Mixed-clone detection** | Fails a preparation holding two versions of a plasmid, found by testing whether minority disagreements co-segregate across the same reads, or a second, different plasmid, and flags a second version that differs at only one or two positions. A single averaged consensus of two clones is a silent failure mode that most comparable tools do not report. |
| **A fixed start** | Starts every plasmid at its origin of replication on the forward strand, so the same clone is written the same way on every run. |
| **Explainable QC** | PASS / WARN / FAIL where every check reports its measured value against its threshold, and every threshold is operator-tunable. |
| **Base-support viewer** | Sanger-style per-base view of read support for the consensus, with zoom and a linked marker on the plasmid map. |
| **Per-sample reporting** | One self-contained report per sample (plasmid map, features, QC, base support), downloadable as FASTA, GenBank, or a full export. |

## Architecture

Two cooperating Python packages:

- **`validation_engine`** is the analysis pipeline. Its own methods decide the answer:
  size prediction from the read lengths, size-anchored reconciliation of independent
  assemblies, read-anchored refinement at repeats and seams, the mixed-clone test on
  co-segregating reads, and the QC verdict. Established tools (miniasm, Flye, Medaka,
  pLannotate, minimap2) do the steps the field has already solved, run as subprocesses.
- **`plasvalidate`** is the web portal that runs the engine as a multi-user service:
  uploads, a job queue, a live console, per-user results and report delivery.

**Stack.** FastAPI, Jinja templates, SQLAlchemy and Redis with RQ for the job queue.
Pipeline tools are installed from bioconda: miniasm and minipolish, Flye, Medaka, pLannotate
and minimap2 (via `mappy`).

## Pipeline

Each barcode is processed in an isolated stage subtree, then published into the canonical
run layout:

```
01_concat → 02_filter (host, optional) → 03_trim → 04_predict (size from read lengths)
  → 05_subsample → 06_assemble (miniasm, Flye fallback) → 07_deconcat
  → 08_reconcile (size-anchored) → 08b_refine (read-anchored consensus) → 09_polish (Medaka)
  → 10_reorient (to the origin of replication)
  → 10b_polish (a second Medaka pass, only with --repolish)
  → 11_annotate (pLannotate) → 12_variants (optional, requires --references)
  → 13_support (per-base pileup) → 14_heterogeneity (mixed-clone and second-plasmid verdict)
  → 15_structural (structural-variant verdict, circularity)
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
- **Read-anchored refine** (`steps/refine.py`) realigns a subsample of the reads to the
  draft, whole-plasmid reads first, in a fixed random order (a hash of the read ID), about
  600x from each strand by default (`refine_strand_x`), and majority-calls with indels, allowing the consensus to grow or
  shrink to what the reads support before Medaka runs.
- **Mixed-clone detection** (`steps/heterogeneity.py`) identifies variable positions, then
  tests whether the same reads carry the alternate base across many of them. Random
  basecalling error scatters; a genuine second version co-segregates, and the sample fails. A
  position counts only when both strands carry the alternate, so a methylation miscall that
  reads of one strand make at every motif is not taken for a second clone. It
  also places every plasmid-length read on the delivered sequence: reads it does not explain
  but that overlap one another are a second plasmid, and above 10% of those reads the sample
  fails. A second version at only one or two positions, which this test can't see, is flagged
  from the base-support pileup (`split_sites.py`). Where more than half the reads disagree with
  the delivered sequence instead, the sequence is likely wrong there, and the sample fails.
- **Cross-check** (`crosscheck.py`) runs once every barcode of a run has finished: each
  sample's unexplained plasmid-length reads are matched against every delivered plasmid in the
  run, and a sample holding 2% or more of another sample's plasmid is named as a mix
  (`run_crosscheck.tsv`, the `second_plasmid_source` QC column, and the portal's run page).
  Labels only; `--no-crosscheck` turns it off. The same pass splits the non-plasmid reads into
  E. coli (the bundled K-12 genome) and other DNA; `--no-ecoli-split` turns that off.
- **One configuration.** PlasValidate ships a single default, called Default in the portal: up
  to 12 subsamples per barcode, assembled once a barcode has 24x of plasmid-length reads. An
  A/B of every setting found nothing worth a second preset: at full depth nothing beat the
  defaults, and more subsamples or more coverage bought no accuracy: with miniasm the default
  usually stops after 4 subsamples anyway, and on the benchmark capping it at 3 took as long
  and reproduced four fewer clones.
- **Fallbacks** fire only when miniasm's replicates fail or conflict with the size the reads
  show: Flye assembles a fresh draw, and if that fails too, a read-guided abPOA consensus is
  built from full-length reads (`steps/read_consensus.py`). The read-guided consensus also
  runs when most replicates collapse a long repeat to one copy. Both are re-checked against
  the size anchor.
- **Annotation cache** (`annotate_cache.py`). The same sequence gives the same annotation, so a
  plasmid already annotated by the same pLannotate, databases and options is copied from a cache
  instead of annotated again (6-9 s a barcode). The key is the sequence's bases (not the
  barcode or FASTA header, so the same plasmid on another barcode or flow cell is a hit), the
  pLannotate install and databases, and its options. On the command line the cache is
  `~/.cache/plasvalidate/plannotate`, capped at 2 GB with the least recently used entries going
  first; `--no-annotate-cache` turns it off and `--annotate-cache-dir` / `--annotate-cache-gb`
  move and size it. `annotation_summary.tsv` says where each annotation came from.
- **Origin rotation** (`steps/reorient.py`) starts each plasmid at its highest-ranked origin
  of replication on the forward strand, found with pLannotate, or in a fixed sequence-based
  frame when no origin is recognised. With `--references` it rotates to the reference instead.

External tools driven as subprocesses: **miniasm** and **minipolish** (assembly), **Flye**
(fallback assembly), **Medaka** (polishing) and **pLannotate** (annotation, and the origin
each plasmid starts at). **minimap2** (through `mappy`) and **abPOA** (through `pyabpoa`) are
used as libraries. Gzipped read files are read and written through **ISA-L** (`python-isal`,
about 2.5 times faster than Python's own gzip); without it the pipeline falls back to Python's
gzip and gives the same results.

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
plasvalidate createuser --email you@lab.org --superuser    # prompts for the password
plasvalidate serve                      # web tier plus pipeline workers
```

That serves the portal on `http://127.0.0.1:8000`. Sign in with the account you just
created, then choose **+ New run → Generate example run** to exercise the whole workflow on
bundled ONT data without uploading anything.

`environment.lock.yml` pins the exact tool versions behind the published numbers; use it
instead of `environment.yml` to reproduce them.

Redis is required for the job queue. `plasvalidate serve` starts a private one if none is
running, but that keeps nothing across a restart, so for anything beyond a trial run install a
system Redis (`apt install redis-server`) and point `REDIS_URL` at it. For a public server (NGINX in
front, systemd, HTTPS, the settings that matter), see [docs/deploy.md](docs/deploy.md).

**Storage and retention.** Raw reads are kept after a run finishes so a sample can be
requeued without re-uploading: 7 days with an account, 24 hours for a no-login run. Results
are kept for 30 days with an account and 7 days without one (all configurable). A per-run upload cap and a per-user quota apply, and uploads pause
automatically when the server runs low on disk.

## Command line

The portal is the product, but the engine is usable directly for headless or scripted runs.
Two console scripts are installed:

| Command | Purpose | Subcommands |
|---|---|---|
| `plasvalidate` | the web portal | `serve`, `worker`, `dev`, `initdb`, `createuser`, `unblock-login`, `drain`, `resume` |
| `validation-engine` | the pipeline directly | `auto`, `run-barcode`, `benchmark`, `qc`, `export`, plus each individual stage |

Pipeline-wide flags (for example `-p` for parallelism) are parsed by the top-level parser
and must be given **before** the subcommand:

```bash
python -m validation_engine -p 6 auto <fastq_pass_dir> -o <out_dir>
```

Every pipeline setting and its flag is in [Pipeline settings](#pipeline-settings);
`validation-engine auto --help` gives the same with each flag's default.

The tests are plain `unittest`. Run the portal suite with the repo root as the top-level
directory, so every module goes through its throwaway test database:

```bash
python scripts/run_tests.py                         # both suites in parallel (16 processes, ~20 s)
python -m unittest discover -s tests               # engine, one at a time
python -m unittest discover -s tests_web -t .      # portal (needs the web extra)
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
| `PLASVALIDATE_WEB_WORKERS` / `_PIPELINE_WORKERS` / `_PIPELINE_THREADS` | resource split | 2 / remainder / 1 |
| `PLASVALIDATE_AUTH_BACKEND` | `local` \| `ldap` \| `oauth` | `local` |
| `PLASVALIDATE_HTTPS_ONLY` | mark the session cookie `Secure` | off |
| `PLASVALIDATE_BASE_URL` | scheme and host for the GitHub sign-in callback, behind a proxy that rewrites them | from the request |
| `PLASVALIDATE_MAX_RUN_GB` | per-run upload cap | 20 |
| `PLASVALIDATE_MAX_ANON_RUN_GB` | no-login upload cap, per client across its open uploads | 5 |
| `PLASVALIDATE_MAX_ANON_BARCODES` | barcodes in one no-login run | 96 |
| `PLASVALIDATE_USER_QUOTA_BYTES` | per-user storage quota | 50 GB |
| `PLASVALIDATE_MAX_DISK_PCT` | pause signed-in uploads above this % full | 90 |
| `PLASVALIDATE_ANON_MAX_DISK_PCT` | pause no-login uploads above this % full (the sample run stays on) | 75 |
| `PLASVALIDATE_RETENTION_DAYS` | retain a signed-in user's results for this many days | 30 |
| `PLASVALIDATE_INPUT_RETENTION_HOURS` | retain a signed-in user's raw reads for this many hours | 168 |
| `PLASVALIDATE_ANON_RETENTION_DAYS` | retain a no-login run's results for this many days | 7 |
| `PLASVALIDATE_ANON_INPUT_RETENTION_HOURS` | retain a no-login run's raw reads for this many hours | 24 |
| `PLASVALIDATE_LOGIN_MAX_ATTEMPTS` / `_LOGIN_WINDOW_SECONDS` | failed-login lockout | 3 / 24h |
| `PLASVALIDATE_ANNOTATE_CACHE` | copy an already-annotated plasmid's annotation from a cache (`0` turns it off) | on |
| `PLASVALIDATE_ANNOTATE_CACHE_DIR` | where the annotation cache lives | `cache/plannotate` in the data dir |
| `PLASVALIDATE_ANNOTATE_CACHE_GB` | annotation cache size cap, least recently used entries first | 2 |
| `PLASVALIDATE_ANNOTATE_CACHE_DAYS` | drop annotation cache entries unused this long | the longer result retention (30) |
| `PLASVALIDATE_ANNOTATE_CACHE_PER_USER` | one annotation cache per user instead of one shared | off |

Additional tuning variables (`PLASVALIDATE_JOB_TIMEOUT`, `_STALL_TIMEOUT`, `_LOST_GRACE`,
`_MONITOR_INTERVAL`, `_WEB_TIMEOUT`, `_COMPRESS_UPLOADS`, `_COMPRESS_ABOVE_PCT`,
`_XACCEL_PREFIX`, `_MAX_REF_SET_MB`, `_SHARE_MAX_LOOKUPS`, `_SHARE_WINDOW_SECONDS`,
`_LOGIN_IP_MAX_ATTEMPTS`, `_LOGIN_IP_WINDOW_SECONDS`) are read in `plasvalidate/`
(`config.py`, `app.py`, `jobs.py`, `auth.py`, `references.py`, `cli.py`); the engine reads
`PLASVALIDATE_FALLBACK_TIMEOUT`, `_ANNOTATE_TIMEOUT`, `_MEDAKA_WRAPPER`, `_MEDAKA_HELPER`
and `_MEDAKA_HELPER_REQUESTS`. Only
`PLASVALIDATE_AUTH_BACKEND=local` is implemented; `ldap` and `oauth` are reserved and
currently raise `NotImplementedError`. "Sign in with GitHub" is separate from that setting:
it is additive, and goes live when `PLASVALIDATE_OAUTH_GITHUB_CLIENT_ID` and
`PLASVALIDATE_OAUTH_GITHUB_CLIENT_SECRET` are set (the `PLASVALIDATE_GITHUB_CLIENT_*`
spellings work too).

The portal's annotation cache is shared by every user by default. The same sequence always
gives the same annotation, so a shared entry tells no one anything about another user's
plasmid, except through timing: an annotation that comes back in a fraction of a second shows
that someone has annotated that exact sequence on this server before. Setting
`PLASVALIDATE_ANNOTATE_CACHE_PER_USER=1` keys the cache by owner as well, which closes that at
the cost of no hits between users. An entry holds the annotated sequence, so deleting a run
does not remove it; it goes once unused for `PLASVALIDATE_ANNOTATE_CACHE_DAYS`. The Guide and
the privacy statement say so.

For a public deployment (NGINX, systemd, HTTPS), see [docs/deploy.md](docs/deploy.md).

## Pipeline settings

The same settings drive the portal and the command line. In the portal they are the fields of
a configuration (**Configs** in the menu; the built-in Default is the engine's own values);
on the command line they are flags of `validation-engine auto` and `run-barcode`. A value
outside a setting's range is refused, with the range named: on the portal for every setting,
on the command line for the QC thresholds (outside its range a threshold switches its check
off or fails every sample). The command line takes its other flags as given. A configuration saved with a value that has
since gone out of range runs at the nearest end of the range, and the worker logs it. A report
names any QC setting that differs from its default beside the verdict.

| Setting (configuration page) | Command line | Default | Allowed |
|---|---|---|---|
| Read QC, Assembly & plasmid map, Annotation (features), Base-support viewer | - | on | on / off (the command line writes every output) |
| Base-support depth limit (×) | `--support-max-depth` | 2000 | 0 (every read) to 100,000 |
| Target coverage (×) | `--target-coverage` | 60 | 0 (keep every read) or 20 to 10,000 |
| Assemble from (share of target coverage) | `--min-coverage-frac` | 0.4 | 0.2 to 1 |
| Subsamples per batch | `--subsamples` | 4 | 2 to 24 |
| Max subsamples | `--max-subsamples` | 12 | 2 to 48 |
| Min read quality (Q) | `--min-quality` | 9 | 0 to 40 |
| Length bias | `--length-bias` | 0 | 0 to 4 |
| Min plasmid size (bp) | `--min-plasmid-size` | 1000 | 100 to 100,000 |
| Default approx size (bp) | `--sample-sheet` (`approx_size`) | predicted from the reads | 1 to 1,000,000 |
| Assembler | `--assembler` | miniasm | miniasm, flye, canu (where installed) |
| Fallback assembler | `--fallback-assembler` | flye | flye, miniasm, canu, none |
| Read-guided draft (when assembly fails) | `--no-read-consensus` | on | on / off |
| Read-guided draft: min full-length reads | `--read-consensus-min-reads` | 10 | 3 to 10,000 |
| Read-guided draft: min full-length fraction | `--read-consensus-min-fraction` | 0.15 | 0 to 0.9 |
| Reconcile tolerance | `--reconcile-tolerance` | 0.02 | 0 to 0.1 |
| Size-anchor tolerance | `--size-anchor-tol` | 0.03 | 0 to 0.2 |
| Hard retry on size conflict | `--no-hard-retry` | on | on / off |
| Two-pass sketch re-depth | `--two-pass-sketch` | off | on / off |
| Two-pass re-depth coverage (×) | `--sketch-redepth-coverage` | 100 | 20 to 1,000 |
| Assembly timeout (s) | `--flye-timeout` | 600 | 60 to 1,800 on the portal; 0 = no cap on the command line |
| Assembly memory cap (GB) | `--flye-max-gb` | 16 on the portal; 0 (no cap) on the command line | 1 to 16 on the portal |
| Consensus agreement floor | `--refine-min-agreement` | 0.7 | 0.5 to 0.9 |
| Read alignment min MAPQ | `--align-min-mapq` | 0 | 0 to 60 |
| Read alignment min identity | `--align-min-identity` | 0.9 | 0.6 to 0.99 |
| Read alignment min read fraction | `--align-min-read-frac` | 0.8 | 0.3 to 0.99 |
| Consensus read choice | `--refine-selection` | v3 (whole-plasmid reads first) | v3, file |
| Consensus reads per strand (×) | `--refine-strand-x` | 600 | 50 to 1,200 on the portal, 10,000 on the command line |
| Consensus: reads of any length | `--no-all-reads` | on | on / off |
| Max consensus coverage, first-reads choice (×) | `--refine-max-coverage` | 1000 | 0 (no cap) or 100 to 100,000 |
| Medaka model | `--medaka-model` | `r1041_e82_400bps_sup_v5.0.0` (used only with methylation-aware polishing off) | the models installed, or auto |
| Methylation-aware polishing | `--no-bacteria` | on | on / off |
| hac reads: also polish with the bacterial model | `--no-hac-hybrid` | on | on / off |
| Medaka depth limit (×) | `--medaka-max-depth` | 400 | 50 to 1,000 on the portal; 0 = every read on the command line |
| Polishing timeout (s) | `--medaka-timeout` | 600 on the portal; 0 (no cap) on the command line | 60 to 600 on the portal |
| Rotate-then-repolish | `--repolish` | off | on / off |
| Mixed-clone detection | `--no-heterogeneity` | on | on / off |
| Mixed-clone purity threshold | `--het-purity` | 0.9 | 0.6 to 0.99 |
| Mixed-clone min variable sites | `--het-min-variable` | 3 | 3 to 20 |
| Structural-variant verdict | `--no-structural` | on | on / off |
| Structural-variant min fraction | `--structural-min-fraction` | 0.15 | 0.01 to 0.5 |
| Structural-variant min length (bp) | `--structural-min-len` | 50 | 30 to 200 |
| E. coli share of non-plasmid reads | `--no-ecoli-split` | on | on / off |
| Read-check min identity | `--support-min-identity` | 0.7 | 0.6 to 0.9 |
| Read-check min read fraction | `--support-min-read-frac` | 0.4 | 0.2 to 0.8 |
| Canonical rotation (reference-free) | `--no-canonical-rotation` | on | on / off |
| Size-vs-prediction WARN | `--qc-predict-size-warn` | 0.3 | 0.05 to 1 |
| Expected-size window (low ×) | `--qc-size-window-lo` | 0.8 | 0.5 to 0.95 |
| Expected-size window (high ×) | `--qc-size-window-hi` | 1.5 | 1.05 to 2 |
| Min agreeing columns | `--qc-min-agree-columns` | 0.9 | 0.5 to 0.99 |
| Disable tandem-repeat FAIL | `--qc-disable-tandem-fail` | off | on / off |
| Minimum consensus depth (×) | `--qc-min-consensus-depth` | 0 (the target coverage, or 60× when that is 0) | 0 or 20 to 10,000 |

On the portal, cross-checking a run's samples against each other is a switch on the new-run
page (`--no-crosscheck` on the command line), and the annotation cache is the server's, set
by its operator (see [Configuration](#configuration)).

**Command line only.** These are set by the portal's operator, tied to inputs the portal
doesn't take, or assembly details the A/B of every setting found nothing in:

| Flag | Default | What it does |
|---|---|---|
| `--threads` | 1 | assembler and Medaka threads per barcode (with `-p` barcodes in parallel) |
| `--compress` | auto | gzip intermediate read files: `auto` from half full, `on`, `off` (`--uncompressed` is `off`) |
| `--medaka-cmd` | `medaka_consensus` | how to invoke Medaka |
| `--no-annotate-cache` | cache on | run pLannotate on every plasmid |
| `--annotate-cache-dir` | `~/.cache/plasvalidate/plannotate` | where the annotation cache lives |
| `--annotate-cache-gb` | 2 | annotation cache size cap (0 = none) |
| `--annotate-cache-days` | 0 (keep) | drop cache entries unused this long |
| `--host-min-coverage` | 0.5 | with `-r`, drop reads whose host alignment covers this share of the read |
| `--references` | none | reference FASTA (or folder) to rotate and compare to |
| `--reorient-min-coverage` | 0.5 | skip rotation to a reference covering less than this share |
| `--min-length` / `--max-length` | 0 (off) | read length filters, as EPI2ME has |
| `--min-size` | 500 | read lengths below this are ignored when predicting the size |
| `--hist-bin` | 100 | read-length histogram bin (bp) |
| `--seed` | 0 | subsampling seed |
| `--read-window-low` / `--read-window-high` | 0 (off) | keep only reads within these shares of the predicted size (experimental; worse on small plasmids) |
| `--auto-length-bias` | 2 | length bias applied when the reads show the concatemer signature (0 = off) |
| `--max-read-multiple` | 4 | leave reads over this multiple of the size out of assembly draws (0 = off) |
| `--sketch-coverage` | 40 | with `--two-pass-sketch`, coverage of the sketch draw |
| `--no-deconcat-reads` | on | turn off read-level de-concatenation |
| `--deconcat-read-copy-tol` | 0.15 | how close to a whole multiple a read must be to be cut |
| `--deconcat-tolerance` | 0.2 | how close an assembly's unit must be to the size to be collapsed |
| `--anchor-confirm` | 3 | stop assembling once this many subsamples land on the size (0 = off) |
| `--hard-retry-coverage` | 3 | the hard retry's draw, as a multiple of the target coverage |
| `--polish-max-overlap` | 1000 | trim a polished sequence's end repeating its start, up to this many bp |
| `--ensemble` | off | not yet implemented |
| `--no-repolish` | - | kept for older scripts; repolishing is off unless `--repolish` |

Run options of `auto`: the run folder, `-o/--output`, `-r/--host-reference` (turns host
filtering on), `-s/--start` (resume at a stage), `--sample-sheet` (alias and `approx_size` per
barcode), `--include-unclassified`, `--no-crosscheck` and `--no-progress`. A few knobs are
set by the pipeline itself and offered nowhere (the hard retry's own length bias, the
homopolymer re-call that lost clones at scale, the minority band a variable position must
fall in); `validation_engine/config.py` lists them with the reason for each.

## Accuracy

Ease of use is worth nothing if the answer is wrong, so PlasValidate was scored on Oxford
Nanopore's public `plasmid_2025.04` dataset: 96 designs, each sequenced on four `sup` flow
cells, 384 clones in all, against each clone's design sequence and against EPI2ME `wf-clone-validation`'s published
outputs for the same reads. A clone counts as exact only if the delivered sequence **is** the
design: same length, no substitution, no insertion or deletion, judged circularly so the start
position and strand don't matter.

**EPI2ME was given each plasmid's expected size** (the sample sheet's `approx_size`), because
that is the input it expects. **PlasValidate was given none of it**, because that is the goal:
hands-free validation from the long reads alone, with no command line, no reference, no expected
size, nothing to supply. The two are not run on equal footing, and that is the point, to show
what PlasValidate recovers with none of the design information EPI2ME is handed. Even so, it
matches the design on more plasmids than the size-guided EPI2ME:

| 384 clones, 4 flow cells | Exact to the design | All four flow cells, 12 CPUs | CPU time |
|---|---|---|---|
| PlasValidate (reads only) | **372/384** (372/376) | **20.8 min** | **3.4 CPU-hours** |
| EPI2ME, published configuration (given the size) | 348/384 | 5.6 hours | 16.7 CPU-hours |

Per clone, PlasValidate is exact on every clone EPI2ME gets exactly right, and on 24 more.
EPI2ME's published outputs for these reads, as released by Nanopore, reproduce 345; its current
default workflow (Flye in place of Canu) reproduces 292.
On the same reads basecalled with the faster `hac` model, PlasValidate reproduces 353 clones
and EPI2ME's published outputs 332 (27 clones only PlasValidate gets exact, 6 only EPI2ME;
McNemar p = 0.0003 over clones; counting each design once, PlasValidate is exact on more flow
cells for 16 designs and EPI2ME for 4, sign test p = 0.012), in 20.7 minutes. PlasValidate recognises `hac` reads from their headers,
polishes them with both Medaka's `hac` model and its bacterial model, and where the two differ
lets the reads decide, strand by strand. It also warns where the reads don't settle a
homopolymer's length. For the most exact sequences, basecall with `sup`.

Every sample got a sequence: the read-guided consensus was needed for one clone (barcode75, a
plasmid built from two identical 2,325 bp copies) and the Flye fallback for one run of it.

The 12 clones it did not reproduce are barcodes 02, 19 and 51 on each flow cell. On all 12 its
sequence is byte-identical to EPI2ME's and differs from the published design by a single base.
For barcodes 02 and 19 nearly every read carries the difference. We did not make or sequence
these clones, so we cannot say whether the clone or the published design is wrong; the 376 basis leaves those 8 clones out, for both
tools. barcode51 is a mixture: about 70% of its reads carry the variant and 30% the design's
base, so the design is the minority version; PlasValidate flags it (below) and counts as
missing it, leaving 372 of 376. Supplied with the design
(`--references`), it fails each of them and lists the difference with the reads behind it:
barcode02's base is carried by 99.7% of reads, barcode19's shorter run by 97% (a homopolymer,
which the report marks as a place nanopore reads can miscount), and barcode51's variant by 68%,
with 31% carrying the design's base.

The 372 include barcodes 11 and 17, which are mixtures on every flow cell: about 30-55% of
their plasmid-length reads come from a different plasmid. PlasValidate delivers the majority
plasmid, which is the design, and fails both samples as "not a single plasmid". It warns about
three samples holding a second version of the same plasmid in 28-32% of their reads, the same
on both strands and on every flow cell: barcode51 (a single-base variant), barcode69 (a 10 bp
deletion) and barcode30 (a 3 bp deletion); for 69 and 30 the delivered majority is the design.
Six other designs (barcodes 20, 21, 22, 24, 25 and 91; 18 clones) warn on some flow cells for a homopolymer length
the reads disagree on. barcode68 carries barcode69's deletion in 16-20% of its reads, just
under the line, and passes.

Times are wall-clock on one 8-core (16-thread) Xeon w3-2435 with 12 CPUs per run, nothing else
running: PlasValidate took 20.8 minutes for all 384 (three timed runs of 1,243-1,247 s, with
byte-identical output), about 16 times faster than EPI2ME with a fifth of its CPU time. On ELP
p12, a 22 kb repeat array outside the benchmark, on the same 4 CPUs, EPI2ME took 8.1
hours and delivered a sequence 302 bp short of the design as "Completed successfully";
PlasValidate took 93 minutes and delivered it exactly.
PlasValidate's polishing used the machine's GPU and EPI2ME's the CPU, and CPU-hours leave GPU
time out; on 3 hac samples, Medaka on the CPU gave the same sequence in about the same time
(8-11 s per sample either way).
EPI2ME is its published configuration (Canu, M13 primers, expected sizes) rerun on the
same machine with the same 12 CPUs on all four flow cells: 85, 86, 89 and 88 of 96, 5.6 hours
in all. Each
PlasValidate barcode is its own job, so a sample's report is ready when that sample is, not
when the run is.

### Known limits

- **Tested on** Oxford Nanopore R10.4.1 reads of plasmids grown in E. coli. R9.4.1 reads and plasmids grown in other hosts are untested.
- **Minorities have a floor.** Measured on mixtures of real sup and hac reads of three plasmids of 2.7 to 7.2 kb at 100x to 2,000x (15 runs per setting, 5 for the plasmid sharing the backbone), a minority under these shares of the molecules can pass: an unrelated second plasmid 15-20%, a second plasmid sharing the backbone 15-30%, a one-base second version 22-30%, a 10 bp deletion 30% (50% on sup at 100x), a mixed clone 22-25%, a 500 bp deletion 25-40% and a 1.3 kb insertion 20%.
- **Small plasmids.** On plasmids under about 4 kb, a deletion of about 0.6 to 1.3 kb or an insertion of about 0.8 kb carried by a minority of the molecules can be missed.
- **Below 60x** consensus depth every sample FAILs, right or wrong, and a second plasmid seen in fewer than 25 plasmid-length reads is not failed.
- **Without a design**, a clone whose reads all agree passes even if it differs from its design.
- **Repeat-rich plasmids** can gain or lose a repeat unit with only a WARN, and large tandem repeats are slow (a 22 kb one took 93 minutes on 4 CPUs); the same reads always give the same sequence and verdict.
- **Mixtures are failed, not separated**: you get the majority plasmid and the reason. The cross-check only knows the plasmids of the same run.

The full list, with the evidence for each, is in the CHANGELOG.

An older 3-subsample setting saved little time with miniasm, because the default usually stops
after 4, and reproduced fewer designs, so PlasValidate ships one configuration. Results are reproducible: on sup reads all 96 barcodes came out byte-identical across
the four flow cells (85 of 96 on hac).

To reproduce, with the dataset laid out as Oxford Nanopore publishes it (see
[scripts/benchmark/README.md](scripts/benchmark/README.md)):

```bash
python scripts/benchmark/run_benchmark.py --data <plasmid_2025.04 root> --out <out dir>
```

`--preset thorough_legacy` and `--preset fast_legacy` reproduce the settings published before
1.0.

Sequencing data for this comparison is published by Oxford Nanopore at
<https://epi2me.nanoporetech.com/plasmid_2025.04/>. Raw reads, EPI2ME outputs and benchmark
results are not distributed with this repository.

### Related tools

| | PlasValidate | EPI2ME wf-clone-validation | Plasmidsaurus | Autocycler |
|---|---|---|---|---|
| Verdict without a reference | yes (intrinsic) | no (needs reference and thresholds) | no (delivers sequence) | n/a (assembler) |
| Reconcile | size-anchored, no operator size needed | Trycycler, automated (given the size) | single path | compacted DBG |
| Rotation | to origin, reference-free | not applicable | to origin | overlap-trim |
| Mixed-clone verdict | yes (read co-segregation, second plasmid) | no | flags only | no |
| Report | HTML, per-base support | standard | standard | none |
| Assembly | miniasm × N subsamples, adaptive, Flye fallback | Flye × 3 (or Canu) | miniasm sketch → Flye | multi-assembler consensus |

These are all good tools, and each does its own job well. What none of them offer is the whole path from a folder of reads to a
finished, shareable answer without the user assembling that path themselves. The automated
mixed-clone and structural verdict is the one analysis gap not otherwise filled.

## License

Licensed under the **Creative Commons Attribution-NonCommercial 4.0 International Licence
(CC BY-NC 4.0)**. See [LICENSE](LICENSE). For research use only.

Academic, research and educational use is free. Commercial use requires a separate licence;
contact the copyright holder.

Third-party components, meaning the external tools the pipeline invokes as subprocesses, are
listed in [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).

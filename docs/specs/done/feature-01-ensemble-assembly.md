# PlasValidate — Feature 01: Ensemble / fallback assembly for the hard failures

*Self-contained implementation spec. Everything needed to implement this feature is in this
file. Hand this whole file to Claude Code.*

## Context & ground rules (read first)

**What this is.** PlasValidate is an automated ONT plasmid-validation pipeline: fastq →
validated circular plasmid sequence + report. The engine package is `validation_engine`. Core goal: recover and validate the
correct plasmid **intrinsically — without requiring an operator-supplied design size or
reference.** A supplied size/reference may *corroborate*, never be *required*.

**Pipeline stages** (`validation_engine/pipeline.py` `STAGES`; per-stage code in
`validation_engine/steps/`):
`01_concat → 03_trim → 04_predict → 05_subsample → 06_assemble (Flye) → 07_deconcat →
08_reconcile → 08b_refine → 09_polish (Medaka) → 10_reorient → 11_annotate (pLannotate) →
12_variants (optional, needs --references) → 13_support`.
The production consensus path is `validation_engine/adaptive.py` (adaptive subsampling; it
calls `reconcile.choose_consensus(predicted=, expected=, ...)`). QC verdict logic is
`validation_engine/qc.py`. Benchmark-vs-EPI2ME is `validation_engine/benchmark.py`. CLI is
`validation_engine/cli.py`; config + defaults are `validation_engine/config.py`
(`reconcile_tolerance=0.02`, `size_anchor_tol=0.03`). CLI global flags (e.g. `-p`) go on the
top-level parser **before** the subcommand.

**Run environment (Windows host, engine runs in WSL).** Windows Python cannot build `mappy`.
Use WSL: `~/miniconda3/envs/placement/bin/python` (has mappy, flye, medaka, minimap2). Project
is mounted at `/mnt/d/Placement/Github/placementproj`. Run engine commands as:
```
wsl.exe -e bash -lc 'source ~/miniconda3/etc/profile.d/conda.sh; conda activate placement; \
  cd /mnt/d/Placement/Github/placementproj; python -m validation_engine -p 6 auto <fastq_pass> -o <out>'
```
(pipe WSL output through `tr -d '\0'`). Pure-stdlib modules (reconcile, benchmark, predict,
qc) also import under Windows Python for fast unit-style testing without mappy.

**Deployment target is modest** (Nectar 4 vCPU / 8 GB, 1 pipeline worker). New heavy deps or
N-assembler fan-outs must stay within that envelope — prefer lean options and make expensive
paths opt-in / fallback-only.

**Benchmark & validation harness (MANDATORY for any change to assembly/reconcile/polish
output).** The ground truth is EPI2ME `wf-clone-validation`:
```
python -m validation_engine benchmark \
  --run <run_dir> \
  --epi2me ont_plasmid_validation/plasmid_2025.04/analysis/outputs/outputs/sup/FBC24981 \
  --sample-sheet ont_plasmid_validation/comparison_96/samplesheet.csv \
  -o <run_dir>/benchmark.tsv
```
Baseline to beat / not regress: the delivered 96-sample run
(`runs/comparison_96_delivered/benchmark_summary.md`): **41 IDENTICAL, 33 CLEANER, 19 DIFFERS,
3 MISSING; 74/96 cleaner-or-same.** Test data present locally:
`ont_plasmid_validation/comparison_16/fastq_pass` (has bc04/10/24/54/37/75 — the reconcile
out-vote & failure cases) and `ont_plasmid_validation/comparison_96/fastq_pass` (all 96).

**Hard-won rules (do not skip):**
1. **Validate reconcile/consensus changes on a replay of recorded subsample data BEFORE any
   live run**, and confirm **zero regressions** on the IDENTICAL/CLEANER set. A prior change
   that "looked right" regressed 8 cases; the replay caught it. Compare the *emitted* sequence
   length (`rep.length`), NOT the returned cluster median.
2. The read-length `predicted` size runs **~0.5–1% below true** — reliable for choosing the
   *cluster*, NOT precise enough to pick the *member* or to hard-set a length.
3. Never fabricate sequence: size is a **prior over the assemblies Flye actually produced**,
   never an override that invents bases.
4. **Never emit a silent empty/low-support result.** A failure must be loud (`size_conflict`,
   `FAIL`, explicit reason), never a zero-length FASTA passed off as done.
5. The heavy pipeline (Flye/Medaka) is normally run by the user; keep iterations cheap
   (unit/replay first, then a targeted 6-barcode WSL run, then the full 96 only to confirm).

**Definition of done for every feature:** code + a short test (unit or replay) + a note in
`docs/pipeline_review_and_roadmap.md` marking the item implemented + benchmark evidence of
no-regression where applicable.

---

## The feature — Ensemble / fallback assembly for the hard failures

**Priority P1 · Effort H · Evidence High (Autocycler, Bioinformatics 2025 btaf474)**

**Problem.** Single-Flye is the weak link: bc33/35/79 (96-set) and bc75 (16-set) produce no
shippable plasmid — Flye returns 0 contigs or a half-length repeat collapse (confirmed:
bc75 → 0 contigs on 6/8 subsamples, 2349 = half of ~4690 on the rest). Long-read Flye recovers
only ~79% of <10 kb plasmids.

**Objective.** When Flye fails to yield an assembly near the predicted size (i.e. reconcile
would return `size_conflict`, or a barcode yields 0 usable contigs), run a **fallback
assembler** and feed its contigs into the same deconcat→reconcile path. Full Autocycler is the
gold standard but heavy; for the constrained deploy, implement a **lean fallback** first.

**Approach (staged):**
- **1a (lean, ship first):** add **Plassembler** and/or **miniasm+minipolish** as a fallback in
  `adaptive.py`, triggered only on `size_conflict` / no-contig (so the common path stays
  Flye-only and cheap). Plassembler is the plasmid specialist (recovers down to ~2.5 kb);
  miniasm/minipolish circularises cleanly where Flye collapses. Reuse `deconcat` + `reconcile`
  on the fallback contigs. Gate behind a config flag (default on for the fallback trigger only).
- **1b (optional, later):** a true multi-assembler consensus (Flye + Raven + miniasm) reconciled
  across assemblers as well as subsamples — Autocycler-style. Keep opt-in (`--ensemble`) due to
  compute.

**Files.** `validation_engine/steps/assemble.py` (add assembler wrappers), `adaptive.py`
(fallback trigger, mirror `_hard_retry_assembly`), `config.py` (flags:
`--fallback-assembler`, default `plassembler`; `--ensemble` off), `cli.py` (surface flags),
`environment.yml` (add plassembler/raven/miniasm/minipolish).

**Acceptance criteria.**
- bc75 and ≥1 of bc33/35/79 now produce a circular assembly near predicted size (WSL run of
  those barcodes; compare recovered length to `epi2me_truth.csv`).
- No regression on comparison_96 benchmark (still ≥74 cleaner-or-same; the 3 MISSING should
  drop).
- Fallback path only fires on failure (verify the common Flye path timing is unchanged).
- Respect the deploy envelope: document added runtime/RAM for the fallback.

---

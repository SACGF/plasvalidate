# PlasValidate — Feature 04: Mixed-clone / heterogeneity verdict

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

## The feature — Mixed-clone / heterogeneity verdict

**Priority P1 · Effort M · Evidence High method / Med plasmid-tuning (Sniffles2; OnRamp;
NAR purity rule)**

**Problem.** A prep with two plasmid species is averaged into one confident-but-wrong
consensus — the retraction-grade silent failure **no competitor detects.** We already compute
the signals but emit no verdict.

**Objective.** Emit an explicit `homogeneous | mixed (~X% : Y%)` verdict with a population
fraction, from data we already have.

**Approach (lean, uses existing signals):**
- `steps/refine.py` already produces a per-position agreement track (fraction of reads
  supporting the consensus base). Detect **coordinated bimodal disagreement**: positions where
  a *consistent* alternate base is supported by a substantial minority (~20–50%) and these
  positions co-segregate across reads → a second species, not random error.
- Concrete starting thresholds (from the research, tune on plasmid data): call a base "pure"
  when ≥5 reads each match consensus at ≥90% over ≥90% of their length; flag the clone **mixed
  below a purity score of 0.9**. Cross-check with **read-length histogram multimodality**
  (`predict.find_candidate_peaks` already finds multiple peaks) as an independent signal.
- Emit a QC WARN/flag + estimated fraction; do **not** silently collapse. Optionally borrow
  Sniffles2 mosaic-mode logic (5–20% VAF window, edit-distance read weighting) for the
  structural version.

**Files.** `steps/refine.py` (or a new `steps/heterogeneity.py`), `qc.py` (new verdict line +
threshold in `QCThresholds`), report template to surface it.

**Acceptance criteria.**
- On a constructed/known mixed input (or two barcodes' reads merged), the verdict reports
  "mixed" with a plausible fraction.
- On the clean comparison_96 set, **no false "mixed" flags** on the 41 IDENTICAL.
- Thresholds are config-exposed and documented.

---

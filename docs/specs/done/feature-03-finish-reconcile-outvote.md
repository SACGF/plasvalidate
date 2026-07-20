# PlasValidate — Feature 03: Finish the reconcile out-vote fix (bc24-type residual)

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

## The feature — Finish the reconcile out-vote fix (bc24-type residual)

**Priority P1 · Effort L · Evidence High (own benchmark + replay)**

**Problem.** The `tight_hits` fix in `reconcile.choose_consensus` recovers bc04/10/23/54/37 but
**not bc24**: its prediction (~7150) runs ~1% low and lands *between* a short mis-assembly
cluster (7076) and the correct 7221 — both inside the 1.5% tight band — so `tight_hits` ties
and votes still win.

**Objective.** Close the residual without regressing the 74 cleaner-or-same.

**Approach (pick ONE, replay-validate before shipping):**
- **(a) Prediction-bias correction:** the read-length peak centroid is pulled down by short
  fragments; use the **upper edge / mode of the full-length peak** in `predict.py` so the
  anchor sits on true length, off the short cluster. Lowest-risk conceptually but touches the
  anchor everything depends on → replay ALL 96.
- **(b) Asymmetric tie-break:** within the tight band, prefer the **longer** candidate cluster
  (mis-assemblies err short: repeat collapse, dimer-halving). Add as the key *after*
  `tight_hits`, *before* raw votes, in `choose_consensus`. Also consider circularity as a
  representative tie-break before monomer-ness.

**Files.** `steps/reconcile.py` (`choose_consensus`) and/or `steps/predict.py`.

**Acceptance criteria.**
- **Replay harness** over all 96 delivered reports' recorded subsample lengths: bc24 flips
  toward 7221, **zero regressions** on IDENTICAL/CLEANER (compare emitted `rep.length`).
- Confirmed on a real WSL run of comparison_16 bc24 (recovers ~7220).

---

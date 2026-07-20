# PlasValidate — Feature Implementation Specs (Claude hand-off)

**How to use this file.** Each feature below is a self-contained task. To implement one,
give Claude Code the **§0 Context & ground rules** preamble *plus* the one feature section.
Features are ordered by priority (P1 → P3); dependencies are noted per feature. Do not
batch unrelated features in one branch.

---

## §0 Context & ground rules (read first — applies to every feature)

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

## P1 — do now (close the failures + the accuracy gap + the differentiator)

### Feature 1 — Ensemble / fallback assembly for the hard failures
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

### Feature 2 — Methylation-aware polishing + fail-loud polish
**Priority P1 · Effort M · Evidence High (Lerminiaux 2024 PMC11170131; Medaka v2 notes)**

**Problem.** (a) Residual consensus errors are *systematic Dam/Dcm-context C→T/G→A miscalls*
that more polishing can't fix — only methylation-aware models do. (b) In testing, **every
Medaka polish failed** with `bcftools: libgsl.so.25: cannot open shared object file`, which
currently produces a **silent zero-length final** — unacceptable for a validation tool. (c)
Old Medaka can make accuracy *worse* than the draft (v1.12.1: 18→28 errors).

**Objective.** Use the methylation-aware bacterial model and make any polish failure a loud,
explicit error.

**Approach.**
- Switch the Medaka model to the bacterial methylation model
  `r1041_e82_400bps_bacterial_methylation` (Medaka `--bacteria`) or route through
  `dorado polish --bacteria` (shared weights). Make the model configurable
  (`--medaka-model` already exists — set the new default; keep override).
- Pin a working Medaka ≥ v2.0.0 and repair the `bcftools`/`libgsl.so.25` dependency in
  `environment.yml` (or route Medaka through its non-bcftools consensus path — note
  `variants.py`'s docstring already flags bcftools/libgsl fragility).
- In `steps/polish.py` / `adaptive.py`: on polish failure, set the barcode status to a loud
  `polish_failed` and surface it in QC as FAIL with the reason — **never** emit an empty FASTA
  as success. Fall back to the un-polished reconcile consensus (clearly labelled) rather than
  nothing.

**Files.** `steps/polish.py`, `adaptive.py`, `config.py`/`cli.py` (default model),
`qc.py` (new failure reason), `environment.yml` (medaka/dorado + libgsl pin).

**Acceptance criteria.**
- A WSL run completes polish end-to-end (no libgsl error) on comparison_16 barcodes.
- Benchmark identity vs EPI2ME on the 96-set is unchanged or improved (esp. any residual SNPs;
  the delivered set had ~0 real SNPs so watch for no new ones).
- Deliberately breaking polish (e.g. bad model name) yields a FAIL with an explicit reason and
  no zero-length final FASTA.

---

### Feature 3 — Finish the reconcile out-vote fix (bc24-type residual)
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

### Feature 4 — Mixed-clone / heterogeneity verdict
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

## P2 — next

### Feature 5 — Reference-free canonical rotation (dnaapler)
**Priority P2 · Effort L–M · Evidence High (dnaapler JOSS 05968)**

**Problem.** `steps/reorient.py` rotates/strand-normalises **only against a supplied
reference**. With no reference (headline use case) the emitted plasmid has an arbitrary
start/strand → not deterministic, not comparable run-to-run.

**Objective.** Rotate every circular assembly to a canonical start with **no operator input**.

**Approach.** Add a reference-free rotation path using **dnaapler `all`** (auto-detects
replicon type, priority dnaA > repA > terL; rotates plasmids to *repA* on the forward strand;
now uses MMseqs2, not BLAST). Use it when no `--references` is given; keep the existing
reference-based rotation when a reference exists.

**Files.** `steps/reorient.py`, `config.py`/`cli.py`, `environment.yml` (dnaapler).

**Acceptance criteria.** A no-reference run produces deterministic start/strand across repeat
runs on the same input; existing reference-based behaviour unchanged; no length change beyond
rotation (benchmark unaffected).

---

### Feature 6 — Context-aware variant confidence
**Priority P2 · Effort L–M · Evidence High**

**Problem.** `steps/variants.py` reports every SNP/indel identically. A call on a homopolymer
run or a Dam/Dcm motif (GATC, CC[AT]GG) is *probably an ONT artifact*, not a real mutation →
false frameshift calls.

**Objective.** Annotate each variant with confidence context and flag likely-artifacts.

**Approach (pure-Python post-pass over the existing VCF + sequence — no new heavy dep).** For
each called variant add: `on_homopolymer` (run length ≥ ~4 at the locus), `on_dam_dcm`
(within a GATC / CC[AT]GG motif), `strand_balance` (require both-strand read support — needs
the pileup from `steps/support.py`), and `feature` + `frame_consequence` (map onto the
annotation; is a CDS frameshifted?). Downgrade artifact-prone calls in the report.

**Files.** `steps/variants.py` (or a new post-filter), `steps/support.py` (strand counts),
`qc.py`, report template.

**Acceptance criteria.** Known homopolymer/methylation-motif diffs in the comparison set are
flagged likely-artifact; a real CDS indel is flagged with frame consequence; both-strand
requirement drops single-strand noise.

---

### Feature 7 — Feature-level pass/fail vs design
**Priority P2 · Effort M · Evidence High (need)**

**Objective.** When a design reference/features are available, produce the per-feature table a
biologist reads: for each designed feature (promoter, ori, resistance marker, CDS, tags, RBS,
terminator, junctions) → present/absent, intact/mutated, and **in-frame/frameshifted** for CDSs.

**Approach.** Map design features onto the assembly (via the existing reorient/variants
alignment), intersect variant calls with feature intervals, compute per-feature status and CDS
frame. Builds on `steps/annotate.py` + `steps/variants.py`.

**Files.** new `steps/feature_check.py` (or extend `variants.py`), `qc.py`, report template.

**Acceptance criteria.** A run with a design reference emits a per-feature status table; a
seeded single-base CDS indel shows that feature as "frameshifted".

---

### Feature 8 — Rotate-then-repolish the breakpoint
**Priority P2 · Effort L–M · Evidence High (Hybracter) · Depends on Feature 5**

**Problem.** `reorient` runs *after* `polish`, so the circular seam (indel-prone contig ends)
is never re-polished once rotation moves it internal.

**Objective.** After rotation, run one more polish pass so the old breakpoint region is
repaired in the middle.

**Approach.** Add a second Medaka pass after `10_reorient` (or reorder: reconcile → rotate →
polish). Keep it a single extra pass; idempotent.

**Files.** `pipeline.py` (stage order / extra pass), `steps/polish.py`, `adaptive.py`.

**Acceptance criteria.** No length change; identity vs EPI2ME unchanged or improved,
especially near the former seam; benchmark no-regression.

---

### Feature 9 — Clair3 read-level variant calling (optional upgrade)
**Priority P2 · Effort M · Evidence High**

**Objective.** Offer a read-level variant caller for the reference-comparison step. ONT has
**deprecated Medaka's diploid workflow**; Clair3/DeepVariant lead on bacterial ONT (indel F1
~99.5%, SNP ~99.99% on R10.4.1 sup).

**Approach.** Add an optional Clair3 backend behind a flag (align reads to the design/assembly
→ Clair3). Keep the current pure-Python assembly-vs-reference diff as the default no-dep path.

**Files.** `steps/variants.py` (backend switch), `config.py`/`cli.py`, `environment.yml`.

**Acceptance criteria.** With Clair3 enabled + a reference, variant calls carry per-call
quality/depth; default path unchanged when the flag is off.

---

## P3 — later

Concise specs; same ground rules apply.

### Feature 10 — Structural-variant verdict vs design (Sniffles2 / DBSCAN)
**P3 · Effort H · Evidence Med (human-tuned).** Detect recombination, large deletions,
inversions by clustering discordant/spanning reads (Sniffles2 mosaic mode; NGSEP-style DBSCAN
on (start,end,length) signatures). Needs plasmid-specific VAF/param tuning. Files:
new `steps/structural.py`, `qc.py`, report. Done: seeded large deletion is called with an
approximate breakpoint + fraction.

### Feature 11 — Two-pass "sketch → re-depth → Flye"
**P3 · Effort M · Evidence Med.** Cheap miniasm sketch → length estimate → re-subsample to
~100× of that length → final Flye (Plasmidsaurus pattern); self-calibrates coverage, helps
repeats. Files: `adaptive.py`, `steps/subsample.py`. Done: coverage target derives from the
sketch; no benchmark regression.

### Feature 12 — Concatemer distribution + contamination % report
**P3 · Effort L–M · Evidence Med.** Surface monomer/dimer/trimer % (signals in `predict`
multimer flag + `deconcat`) and % host/other reads (from `hostfilter` / unmapped
classification) as first-class report outputs. Files: `steps/deconcat.py`, `steps/hostfilter.py`,
report. Done: report shows both figures.

### Feature 13 — `size_conflict` → read-guided consensus
**P3 · Effort M · Evidence Med · overlaps Feature 1.** When Flye collapses but reads *are*
full-length (bc75: 54% span the molecule), cluster full-length reads and take an spoa/abpoa
consensus directly, bypassing the collapsing assembler. Files: `adaptive.py`, new
`steps/read_consensus.py`. Done: bc75 recovers a ~4690 bp circle or stays honest-failed (never
ships 2349 as confident).

### Feature 14 — `consensus_length` = emitted `rep.length` consistency
**P3 · Effort L · Evidence High.** In `reconcile.choose_consensus`, the returned
`consensus_length` is the cluster **median**, but the emitted FASTA is the **representative**
member — they differ for multi-member clusters (e.g. bc37 median 7358 vs rep 7365). Make the
reported length equal the emitted sequence's length; re-derive `size_ok` accordingly. Guard
with the 96-replay so verdict counts don't move. Files: `steps/reconcile.py`.

### Feature 15 — Insert orientation + copy-number as a headline
**P3 · Effort L · Evidence High.** `qc.detect_tandem` already finds k× concatemers; surface
insert **orientation** and **copy number** as a first-class verdict line, not a footnote.
Files: `qc.py`, report template.

### Feature 16 — Machine-readable JSON verdict
**P3 · Effort L.** Emit a per-barcode JSON verdict (status, length, circular, features,
variants, heterogeneity, coverage) for LIMS/portal integration alongside the HTML report.
Files: `qc.py` / a new exporter, `steps/…` summaries already exist to source it.

---

## Suggested sequencing
P1 in order 3 → 2 → 4 → 1 (cheapest-first: finish reconcile, de-risk polish, add the
differentiator, then the heavy assembly work). Then P2 (5 → 6 → 7 → 8 → 9), then P3 as
capacity allows. Each feature ships on its own branch with its acceptance test green and a
benchmark no-regression check.

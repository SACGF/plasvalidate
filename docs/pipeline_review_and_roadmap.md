# PlasValidate — Pipeline Review & Roadmap to "the pinnacle of plasmid validation"

*Author: engineering review, 2026-07-16. Scope: fastq → validated plasmid + report.*

This document reviews the current pipeline against the field and the underlying biology,
and lays out (1) improvements/additions, (2) issues, (3) concrete logic changes. It is
grounded in four evidence streams:

- **Benchmark** of the delivered FBC24981 run (96 samples) vs EPI2ME
  `wf-clone-validation` truth: 93/96 assemblies recovered, 41/96 byte-identical, 1/96
  with any base substitution. The raw run and benchmark output are not distributed with
  this repository; the source dataset is public at
  <https://epi2me.nanoporetech.com/plasmid_2025.04/>.
- **Landscape research** (existing ONT plasmid tools) and **biology research** (what
  validation means + failure modes) — cited inline below.
- **Real WSL runs** of 6 comparison_16 barcodes through the actual engine, predicted-only
  (no operator sizes), to confirm the reconcile fix and characterise failures.

---

## 0. Where we stand vs the field

| Axis | Us (PlasValidate) | EPI2ME wf-clone-validation | Plasmidsaurus | Autocycler (2025) |
|---|---|---|---|---|
| Assembly | Flye ×N subsamples, adaptive | Flye ×3 (or Canu) | miniasm sketch → Flye | multi-assembler consensus graph |
| Reconcile | **size-anchored, no operator size needed** | Trycycler (human-guided, auto-wired) | single path | compacted DBG, automated |
| Polish | Medaka | Medaka | Medaka (methylation-aware) | (polish separate) |
| Verdict without a reference | **yes (intrinsic)** | no (needs ref + thresholds) | no (delivers seq) | n/a (assembler) |
| Rotation | **reference-free (dnaapler)** | — | to origin | overlap-trim |
| Mixed-clone / SV verdict | **yes (read co-segregation)** | no | flags only | no |
| Report | rich HTML, per-base support | standard | standard | none |

**The strategic read:** our genuine differentiators are the **intrinsic, size-free verdict**
and the **rich per-base report**. The field's frontier is **ensemble assembly + move-table
polishing** (accuracy) and **nobody** does automated **mixed-clone / structural verdicts** —
the single biggest open gap and the most dangerous silent failure in cloning
([multiple-vector transformants, PMC2784458](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2784458/)).
To be "the pinnacle" we should (a) match the accuracy frontier, and (b) own the gaps no one
else fills.

---

## 1. Issues with the current pipeline

### 1.1 Reconcile out-voting — fixed for the common case, one residual hard case
The dominant benchmark failure was reconcile out-voting a correct assembly with a cluster of
slightly-short mis-assemblies (bc23/24/60 on the 96-set). The `tight_hits` fix (see
`reconcile.py`) makes proximity-to-prediction outrank vote count. **Confirmed end-to-end on
real reads (predicted-only)** in this review:

| barcode | subsample lengths | recovered (new) | EPI | verdict |
|---|---|---|---|---|
| bc04 | 6930, 6823, **7157**, 6919 | **7157** | 7157 | ✅ fixed (was 6919) |
| bc10 | **7221,7221**,6974,6875,7054,**7221**,6966,7098 | **7221** | 7221 | ✅ fixed (was 6971) |
| bc54 | 6110, 5992, **6162, 6162** | **6162** | 6162 | ✅ fixed (was 6109) |
| bc37 | 7108,**7365**,7249,6843,7350,7026,**7365**,7136 | **7365** (rep) | 7365 | ✅ recovered |
| **bc24** | 7065, 7088, 6868, **7221** | **7076** | 7220 | ❌ **still short** |
| bc75 | mostly 0 contigs; 2349 halves | `size_conflict` | 4527 | honest-fail ✅ |

**Residual issue (bc24):** the read-length prediction (~7150) runs ~1% below true (7221) and
lands *between* the short cluster (7076) and the correct 7221 — both within the 1.5% tight
band — so `tight_hits` ties and the 2-vote short cluster still wins. **Root cause: the
prediction's systematic downward bias** (measured ~0.5–1% low across all 96 samples), which
puts the anchor closer to short mis-assemblies than it should be.

### 1.2 Assembly failures are single-assembler and under-recovered
bc33/35/79 (96-set) and bc75 (16-set) produced no shippable plasmid. Our runs confirm the
mechanism: **Flye collapses structurally-hard plasmids** — bc75 returns *0 contigs* on 6/8
subsamples and a **half-length 2349** on the rest (a repeat it can't resolve), despite
10,000×+ available coverage. The single `--hard-retry` (more reads, longer-read bias) is not
enough. The field's answer is **ensembling assemblers** (Flye + Raven + miniasm), because
miniasm/minipolish circularises cleanly where Flye collapses
([Autocycler](https://academic.oup.com/bioinformatics/article/41/9/btaf474/8242761),
[Plasmidsaurus uses miniasm for the sketch](https://plasmidsaurus.com/plasmid)). We use only Flye.

### 1.3 Polish depends on a fragile bcftools/libgsl chain
In this review's env, **every Medaka polish failed** with
`bcftools: libgsl.so.25: cannot open shared object file`. Our own `variants.py` docstring
already notes bcftools/libgsl "env conflicts" and avoids it — yet polish still routes through
it. This is a robustness liability (a broken shared lib silently zeroes the final sequence).

### 1.4 Reorientation is reference-dependent — no size-free canonical output  ✅ IMPLEMENTED (Feature 05)
`reorient.py` rotates/strand-normalises **only against a supplied `--references`**. With no
reference (our headline use case), the emitted plasmid has an **arbitrary start and strand**.
The field standard for reference-free rotation is **dnaapler** (rotate to a start gene like
*repA*/*dnaA*, robust to the gene spanning the breakpoint)
([dnaapler](https://github.com/gbouras13/dnaapler)).

**Done:** `reorient.run_canonical` / `canonical_rotate_barcode` shell out to `dnaapler all`
(priority dnaA > repA > terL; MMseqs2 backend) when no `--references` is given, giving a
deterministic start/strand run-to-run with no operator input; the reference-based path is
unchanged when a reference exists. It is a pure rotation (no length change → benchmark
unaffected), gated by `canonical_rotation` (default on; `--no-canonical-rotation`, exposed in
the portal config). dnaapler absent / no start gene / failure → the assembly passes through
unchanged (never fabricated or dropped). `dnaapler>=0.8` added to `environment.yml`; unit tests
in `tests/test_reorient_canonical.py`. WSL acceptance (repeat-run determinism; length
unchanged on the 96-set) pending on install of dnaapler in the run env.

### 1.5 No breakpoint re-polish
`reorient` runs *after* `polish` (stage 10 after 09). The circular seam — the region at the
contig ends, which is exactly where indel error concentrates — is never re-polished after
rotation moves it internal. The "perfect bacterial genome" / Hybracter pattern is **rotate,
then polish again** ([Hybracter](https://pmc.ncbi.nlm.nih.gov/articles/PMC10760025/)).

### 1.6 The reference-comparison (variants) stage is thin
`variants.py` is circular-aware and correct, but it is **optional** and it lacks the things a
biologist trusts:
- **No variant-confidence context.** A SNP/indel on a homopolymer or a Dam/Dcm methylation
  motif (GATC, CC[AT]GG) is *probably an ONT artifact*, not a real mutation
  ([ONT error modes](https://plasmidsaurus.com/blog/oxford-nanopore-specific-error-modes)).
  We report it identically to a real one → false frameshift calls.
- **No both-strand support** requirement (ONT error is often strand-biased).
- **No frame consequence.** An indel in a CDS is catastrophic (frameshift) vs benign
  (in a spacer) — we don't say which.
- **No structural / recombination calls** (deletions, inversions, insertions vs design).

### 1.7 No mixed-clone / heterogeneity verdict *(biggest gap)*
A prep with two plasmid species is **averaged into one confident-but-wrong consensus** — the
retraction-grade silent failure ([PMC2784458](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2784458/)).
We already compute a per-base agreement track in `refine.py` and can see multimodal
read-length histograms in `predict.py` — the *signals* exist, but there is **no explicit
heterogeneity verdict or population-fraction estimate**. No competitor does this either; it's
ours to own.

### 1.8 Concatemers/contamination are handled but not *reported* as verdicts
`deconcat` collapses tandem concatemers and `qc.detect_tandem` flags k× repeats; `hostfilter`
can deplete host reads. But we don't surface the **multimer distribution** (monomer/dimer/
trimer %) or a **% host/contaminant** number, both of which Plasmidsaurus reports as
first-class outputs and which biologists use to judge a prep.

### 1.9 Feature-level pass/fail vs design is not formalised
We annotate (plannotate) and we call variants, but we don't produce the **per-feature status
table** a scientist actually reads — "promoter: intact / ori: intact / AmpR: 1bp indel
(frameshift) / insert: present, correct orientation, single copy". Annotation ≠ verification
of intent.

### 1.10 Minor / latent
- **`consensus_length` vs emitted `rep.length` mismatch.**  ✅ FIXED (Feature 14).
  `choose_consensus` now reports the **representative** member's length (the FASTA on disk),
  not the cluster median, and re-derives `size_ok` from that same length. Cluster/rep
  *selection* is untouched, so the emitted sequence is byte-identical (benchmark unaffected).
  96-replay guard: the reported length changed on 17 barcodes (median→emitted, e.g. bc14
  7210→7221, bc54 6106→6071) with **zero** ok/size_conflict verdict moves — confirmed by the
  copies/circular-independent invariant (every cluster member agrees with the median on
  `size_ok` on all 93 assembled barcodes). Unit tests in
  `tests/test_reconcile_consensus_length.py`.
- **Prediction bias** (~1% low) is uncorrected and, per 1.1, actively causes the bc24 miss.

---

## 2. Possible improvements & additions (prioritised)

**Tier 1 — accuracy & robustness frontier (match the field):**

1. **Ensemble assembly.** Add Raven and miniasm/minipolish alongside Flye and reconcile
   across *assemblers* as well as subsamples. Directly targets the bc33/35/79/75 failures
   (miniasm circularises where Flye collapses). This is the Autocycler/Trycycler philosophy:
   assembler choice is a variable to ensemble over, not commit to.
   - **[IMPLEMENTED — stage 1a, Feature 01]** miniasm+minipolish is wired as an on-failure
     *fallback* assembler in `adaptive.run_adaptive`: when Flye (even after the hard-retry)
     returns a `size_conflict` or no usable contig, one high-coverage subsample is assembled
     with miniasm+minipolish and its contig is fed through the same de-concat → reconcile
     path, so the size anchor can pick it. Gated by `--fallback-assembler`
     (default `miniasm`, `none` disables); fires only on failure, so the common Flye path is
     unchanged. Wrapper: `assembly.miniasm_minipolish_assemble` +
     `steps.assemble.assemble_barcode_fallback`; a missing tool is a non-fatal no-op. Deps
     added to `environment.yml` (`miniasm`, `minipolish`, `racon`). Tests:
     `tests/test_fallback_assembly.py` (12 unit/trigger tests, tool-free). **Still TODO:**
     stage 1b — the always-on multi-assembler `--ensemble` path (flag surfaced but not yet
     implemented) — and the WSL benchmark evidence on bc75/bc33/35/79 once the tools are
     installed in the run env.
2. **Two-pass "sketch → re-depth → assemble"** (Plasmidsaurus pattern): a cheap miniasm
   sketch gives a length estimate → re-subsample to a fixed ~100× of *that* length → final
   Flye. Makes coverage self-calibrating and helps repeats.
3. **Modern polishing.** Move to Medaka v2 methylation-aware models and/or **Dorado polish**
   with move-tables — the documented path from ~Q52 draft to ~Q60 consensus, closing
   homopolymer error ([Dorado polish](https://rrwick.github.io/2025/02/07/dorado-polish.html)).
   - **[IMPLEMENTED — Feature 02]** (a) **Methylation-aware option:** `--bacteria` routes
     Medaka through its bacterial methylation model (`config.medaka_bacteria`, surfaced on
     `auto`/`run-barcode`/`polish`); off by default until the 96-benchmark confirms no
     identity regression, then it can become the default. `environment.yml` bumped to
     `medaka>=2.0.0` (ships the model; keeps the `gsl=2.7` pin for `libgsl.so.25`).
     (b) **Fail-loud polish (fixes §1.3):** a Medaka failure — non-zero exit, missing, *or
     empty* `consensus.fasta` — no longer discards the assembly or ships a 0 bp final. It
     delivers the un-polished draft (seam-trimmed, labelled), marks `status="polish_failed"`
     with the Medaka error in a new `note` column, and QC raises a loud **WARN** ("delivering
     the un-polished draft - not final-polished quality") while still counting the sample
     assembled. `steps/polish.py` + `qc.py`. Tests: `tests/test_polish_failloud.py` (10
     tool-free tests). **TODO:** WSL confirmation of the exact `--bacteria` invocation on the
     installed Medaka, and the 96-benchmark identity check before flipping the default.
4. **Reference-free rotation** (dnaapler-style): rotate to a canonical start gene so the
   size-free output is deterministic and comparable run-to-run.
5. **Rotate-then-repolish** the breakpoint region.

**Tier 2 — own the gaps nobody fills (differentiate):**

6. **Mixed-clone / heterogeneity verdict.** Turn `refine`'s per-position agreement + the
   read-length histogram modality + assembly-graph bubbles into an explicit
   "homogeneous / mixed (N species, ~X% : Y%)" verdict with a **population-fraction estimate**.
   Full-length single-molecule ONT reads uniquely enable this.
7. **Structural-variant verdict vs design** (Sniffles2-style clustering of discordant/
   spanning reads): deletions, inversions, large insertions, recombination breakpoints — not
   just per-base SNPs.
8. **Feature-level validation report.** Map the design's annotated features onto the
   assembly, report each as present/absent, intact/mutated, and **in-frame/frameshifted**.
9. **Variant-confidence context.** Flag any variant on a homopolymer run or Dam/Dcm motif as
   *likely-artifact*, and require both-strand support. Turns raw diffs into trustworthy calls.
10. **Concatemer distribution + contamination %** as first-class report outputs.

**Tier 3 — polish the product:**

11. Insert-centric view (orientation + copy number as a headline, not a footnote — we already
    detect tandems in `qc`).
12. A machine-readable validation verdict (JSON) for LIMS/portal integration.

---

## 3. Concrete logic changes (specific, implementable)

### 3.1 Reconcile — finish the job on bc24-type ambiguity
The `tight_hits` fix is validated (0 regressions, recovers bc04/10/54/23/37).

- **[IMPLEMENTED — Feature 03] Asymmetric tie-break: prefer the longer cluster within the tight
  band.** Added as the key *after* `tight_hits`, *before* raw votes, gated on `tight_hits>0`
  (`reconcile.choose_consensus`; `med(cl) if tight_hits(cl) else 0.0`). **Replay-validated over
  all 93 replayable delivered barcodes (recorded subsample lengths + read predictions), direct
  baseline-vs-fix diff: 4 barcodes changed, ALL toward the EPI2ME truth, 0 regressions** — bc13
  6802/7067/7096/7222→**7222** (EPI 7221), bc60→**5927** (EPI 5891), bc76→**3312** (EPI 3312,
  exact), bc93→**4555** (EPI 4555, exact). bc24 was already correct (7218 via `tight_hits`, its
  short cluster sits just outside the tight band in the recorded data) and is unchanged. Test:
  `tests/test_reconcile_outvote.py` (7 tests incl. the both-in-tight-band scenario + the gating
  guard). The prediction-bias correction below is now unnecessary for these cases but remains an
  option; representative circularity tie-break not done.

Remaining (optional) follow-ups:

- **Correct the prediction bias.** `predict.py` runs ~1% low; a small calibrated up-shift (or
  better, use the *upper* edge of the read-length peak, since full-length reads define the top
  of the distribution and shorter fragments pull the centroid down) would move the anchor onto
  the true length and off the short cluster — directly fixing bc24. **Validate on all 96
  before shipping** (this is exactly where an earlier attempt regressed — the prediction is
  reliable for the *cluster* but easily over-trusted).
- **Asymmetric tie-break: prefer the longer candidate within the tight band.** Mis-assemblies
  err *short* (repeat collapse, dimer-halving); terminal redundancy errs slightly long but is
  trimmed. So when two clusters tie inside the tight band, the longer one is biologically the
  better bet. Add as the *next* key after `tight_hits`, before raw votes. Replay-validate.
- **Circularity as a tie-break** before monomer-ness in representative selection (a clean
  circle beats a linear contig of the same length).

### 3.2 Honest-fail escalation for `size_conflict` (bc75)  ✅ IMPLEMENTED (Features 01 + 13)
Today a `size_conflict` triggers one hard-retry then ships nothing. Escalate: on
`size_conflict`, **try a different assembler** (miniasm/Raven) and/or a **read-guided
consensus** (cluster full-length reads and take a spoa/abpoa consensus directly, bypassing the
collapsing assembler). bc75's reads *are* full-length (54%); the failure is Flye-specific.

**Done:** the assembler fallback (miniasm) is Feature 01. Feature 13 adds the read-guided
consensus as the LAST resort in the adaptive chain (`steps/read_consensus.py`): on a
persistent `size_conflict` it selects the full-length reads (within a window of the
`predicted` size), orients them to a seed frame (mappy vs the doubled seed, strand-normalise
+ rotate), takes an **abPOA** consensus (pyabpoa), trims the circular seam, and stages it as a
`read-poa` subassembly. That draft goes through the SAME reconcile → refine → Medaka → anchor
path, so it recovers the molecule (adopted only if on-anchor) or stays honestly
`size_conflict` — it never ships the collapsed length as confident. Default-on, gated by
`read_consensus_enabled` / `--no-read-consensus` and a full-length read count+fraction
threshold, exposed in the portal config. Unit tests in `tests/test_read_consensus.py`. WSL
acceptance (bc75 → ~4690 bp circle or honest-fail; no regression on the 41 IDENTICAL) pending.

### 3.3 Fix the `consensus_length`/`rep.length` inconsistency  ✅ IMPLEMENTED (Feature 14)
Make the reported consensus equal the emitted sequence's length once the representative is
chosen (and re-derive `size_ok` from that). Guard the change with the 96-replay so verdict
counts don't move. **Done:** see §1.10 — `consensus_length = rep.length`, `size_ok` derived
from it; 96-replay shows 17 length corrections, 0 verdict moves.

### 3.4 De-risk polishing
Pin/repair the bcftools/libgsl dependency (or route Medaka through its
non-bcftools consensus path), and **treat a polish failure as a hard error**, not a silent
zero-length final. A validation tool must never emit "no sequence" without a loud reason.

### 3.5 Variant post-filter (cheap, high-trust)
Post-process `variants.py` output: annotate each call with `on_homopolymer`, `on_dam_dcm`,
`strand_balance`, and `feature`/`frame_consequence`. Downgrade artifact-prone calls. This is
mostly a pure-Python pass over the existing VCF + sequence context — no new heavy deps.

### 3.6 Turn existing signals into a heterogeneity flag
`refine.py` already yields per-column agreement; add a check for **bimodal disagreement**
(positions where ~40–60% of reads support an alternate base cluster together across the
molecule → a second species, not random error) and emit a heterogeneity WARN with an
estimated fraction. Low cost, high differentiation.

- **[IMPLEMENTED — Feature 04]** `validation_engine/steps/heterogeneity.py` (stage `14_heterogeneity`,
  after support). One alignment pass over the reads vs the FINAL sequence builds per-position
  base counts + per-read mismatch sets, then a pure `classify`: find VARIABLE positions (a
  consistent alternate base held by `het_minor_lo..hi` (0.2–0.5) of ≥`het_min_depth` reads),
  then **phase** reads across them — a read carrying the alternate at ≥`coseg` (0.8) of the
  variable positions it covers is a minority-haplotype read. Call **mixed** only with
  ≥`het_min_variable` (3) such positions AND the minority ≥ `1 − het_purity` (0.10) of phased
  reads. **Co-segregation is the key**: random error scatters (no read carries ~all the alts),
  so clean clones stay homogeneous. Emits `homogeneous | mixed (~X% : Y%)` → `qc.py` WARN with
  the fraction (flows to the portal console pill via `verdict_reason`) + a report **mixed-clone
  banner** + checklist row. Read-length multimodality (`predict.find_candidate_peaks`) recorded
  as independent corroboration. Config-exposed (`het_enabled/het_purity/het_min_variable/…`, CLI
  `--no-heterogeneity/--het-purity/--het-min-variable`, portal config UI). Tests:
  `tests/test_heterogeneity.py` (9 tool-free, incl. the co-segregation gate: a scattered 30%
  minority stays homogeneous while a co-segregating one is flagged mixed). **TODO:** the WSL
  acceptance runs — a constructed mixed input (two barcodes' reads merged) → "mixed", and no
  false positives on the 41 IDENTICAL of comparison_96.

---

## Addendum — deep-research verification (2026-07-16)

A literature review of 24 primary sources sharpened and **fact-checked** the roadmap. Net:
the priorities hold, now with concrete tools/versions/numbers, plus two corrections.

**Confirmed with specifics:**

- **Ensemble assembly → Autocycler** (Wick 2025, *Bioinformatics* btaf474): the deterministic,
  automated successor to Trycycler. Runs ~8 assemblers (Canu, Flye, metaMDBG, miniasm, NECAT,
  NextDenovo, **Plassembler**, Raven) over read subsets → compacted De Bruijn graph → anchor
  consensus. **Lowest error count of any method (median 4, range 0–11)** and fixes exactly our
  failure modes: incomplete/overlapping circularization, missing small plasmids, duplicated
  ends. This is the concrete architecture to adopt for the bc33/35/79/75 failures. Long-read
  Flye recovers only **~79% of <10 kb plasmids** (Raven 39%); **Plassembler** (btad409) is the
  plasmid specialist (recovered down to 2,473 bp) — a good targeted fallback even short of full
  Autocycler. EPI2ME's own docs say Canu often beats Flye for **≤3 kb** plasmids.
- **Polishing (accuracy):** R10.4.1 **sup + one Medaka pass at ≥40× is enough** vs hybrid
  (Lerminiaux 2024, PMC11170131) — **but only with methylation-aware basecalling**. The
  residual errors are *systematic C→T/G→A miscalls at Dam/Dcm context* that more polishing
  cannot fix. Use **Medaka `--bacteria` (`r1041_e82_400bps_bacterial_methylation`)** or
  **`dorado polish --bacteria`** (they share weights; ~25–26 errors / Q62 across 10 genomes).
  **Do NOT use an old Medaka:** v1.12.1 made assemblies *worse than the draft* (C. lari 18→28
  errors); v2.0.0 fixed it (28→2). Order = **reconcile → polish** (polish the consensus, not
  each sub-assembly).
- **Reference-free rotation → dnaapler `all`** (dnaA>repA>terL priority; rotates plasmids to
  *repA*, no operator input), then **rotate-then-repolish** the old breakpoint (Hybracter).
- **Variant calling → Clair3, not Medaka.** ONT has **deprecated Medaka's diploid variant
  workflow**; Clair3/DeepVariant lead on bacterial ONT (indel F1 ~99.5–99.6%, SNP ~99.99% on
  R10.4.1 sup). Keep our pure-Python assembly-vs-ref diff for the no-dep path, but Clair3 is
  the read-level upgrade.
- **Mixed-clone / SV → borrow, don't invent.** Sniffles2 **mosaic mode** (5–20% VAF window,
  edit-distance read weighting; ~94% recall / 84% precision on spike-ins) and NGSEP-style
  **DBSCAN clustering of SV signatures**. Surface subpopulation events **in the read
  alignments, not the consensus** (OnRamp showed a subpopulation tandem-repeat deletion visible
  only in the pileup). **Concrete purity threshold found** (NAR e47-adjacent source): call a
  base "pure" when **≥5 reads with ≥90% each match the consensus at ≥90% identity**, and flag
  the clone **mixed below a purity score of 0.9** — a directly implementable starting rule for
  our heterogeneity verdict. Another source's reference-free rule: call a base only if
  **≥5× the next-most base AND ≥10% of reads**, "verified" only if **median per-base confidence
  >99.9%** — useful concrete thresholds for our QC.

**Corrections (adversarially refuted):**

- **dnaapler no longer depends on BLAST** — current versions default to **MMseqs2** (an earlier
  note in this document said BLAST). Doesn't change the recommendation, just the dependency.
- A specific per-assembler recovery table (Canu 96% / Flye 91% / …) was **refuted** (1-2) — the
  precise numbers don't hold; the *general* "assembler choice materially changes small-plasmid
  recovery" survived.

**Caveats the research flagged (don't over-read):** the small-plasmid recovery numbers are
R9-era (structural bias persists on R10.4.1, absolute % may shift); Sniffles2/NGSEP were
benchmarked on *human* genomes, so VAF windows need plasmid tuning; Medaka `rl` (read-level,
move-table) models are human-tuned — the `--bacteria` model is the plasmid-appropriate default;
tool versions drift fast (pin them).

## Appendix — evidence pointers
- Benchmark: scored by `validation_engine/benchmark.py`; headline results in the summary
  above. Raw run output is not distributed with this repository.
- Reconcile fix: `validation_engine/steps/reconcile.py` (`choose_consensus`, `tight_hits`).
- Real runs this review: comparison_16 bc04/10/24/54/37/75, predicted-only — recovered
  bc04→7157, bc10→7221, bc54→6162, bc37→7365; bc24→7076 (hard); bc75→size_conflict.
- Research (cited inline): EPI2ME wf-clone-validation, Trycycler/Autocycler, dnaapler,
  Plasmidsaurus, Medaka/Dorado-polish, Sniffles2, pLannotate, ONT error-mode & circular-
  comparison literature.

---

## Addendum — remaining roadmap features implemented (2026-07-22)

The seven remaining spec'd features (their per-feature `docs/specs/feature-*.md` prompts have
been removed now that they are in the tree) plus a rotation-correctness fix. All ship with
tool-free unit tests (the whole suite runs in <0.1 s with no bioinformatics stack). The heavy
paths (Flye/Medaka/Clair3/dnaapler) are covered by the injected-runner / pure-classifier test
seams; the live WSL/instrument acceptance runs remain the outstanding validation, as for
Features 01–05/13/14.

- **Feature 06 — context-aware variant confidence** (`steps/variants.py`, report). A pure
  post-pass (`annotate_variants`) tags each call `on_homopolymer` (≥4 bp run) / `on_dam_dcm`
  (GATC / CC[AT]GG) and, for indels, `frame_consequence` (in-frame vs frameshift by net %3);
  `likely_artifact` marks homopolymer/methylation-context calls as probable ONT miscalls.
  Surfaced in the VCF INFO, a `likely_artifact` count in `variant_summary.tsv`, and a report
  row/checklist. *Deferred:* both-strand `strand_balance` (needs per-strand support pileup +
  reference↔final coordinate translation) and feature-interval frame calls.
  Tests: `tests/test_variant_confidence.py`.
- **Feature 08 — rotate-then-repolish** (`pipeline.py`, `config.repolish`, `--no-repolish`).
  Additive `10b_polish` stage: a 2nd Medaka pass over the reoriented sequence repairs the old
  circular seam mid-contig; the final-sequence selectors now prefer `10b_polish > 10_reorient
  > 09_polish` (updated in all 5 readers). Fail-loud preserved (draft = reoriented seq).
  Tests: `tests/test_repolish_stage.py`.
- **Feature 09 — optional Clair3 read-level variant backend** (`config.variants_backend`,
  `--variants-backend clair3`). `call_variants_clair3` aligns reads → reference and runs
  Clair3, parsing its VCF into `Variant`s; **degrades to the pure-Python diff** on any missing
  tool / error (Clair3 is not installed by default). Default `python` path byte-unchanged.
  Tests: `tests/test_clair3_backend.py`.
- **Feature 10 — structural-variant verdict** (`steps/structural.py`, `config.structural_*`).
  Clusters large CIGAR indels across reads (aligned to the final sequence) and calls a
  subpopulation deletion/insertion with an approximate breakpoint + supporting fraction;
  QC WARN + report banner/checklist. Tests: `tests/test_structural.py`.
- **Feature 11 — two-pass sketch → re-depth** (`config.two_pass_sketch`, `--two-pass-sketch`).
  A cheap miniasm sketch sets the coverage BUDGET (re-depth to ~100× of the sketch length)
  while the read-length `predicted` size stays the reconcile/anchor prior. Opt-in (extra
  assembly). Flag-off path is byte-identical. Tests: `tests/test_two_pass_sketch.py`.
- **Feature 12 — concatemer distribution + contamination %** (`steps/hostfilter.py` now writes
  `hostfilter_summary.tsv`; report). Monomer/dimer/trimer read-population % estimated from the
  length histogram, plus the host-derived read %; both surfaced as report banners. *Note:* the
  read-population figure is a read-LENGTH estimate (Option B); a per-read tandem test (Option A)
  is the stricter upgrade. Tests: `tests/test_concatemer_contamination.py`.
- **Feature 15 — insert orientation + copy number headline** (report glance cards). Copy number
  (`tandem_copies`, always shown) and the orientation BASIS (reference / canonical start gene /
  as-assembled) promoted to first-class glance stats.
  Tests: `tests/test_insert_orientation.py`.
- **Rotation correctness fix (Feature 05 follow-up).** dnaapler ≥1.x writes a *passthrough*
  `<prefix>_reoriented.fasta` even on **0 gene hits** (common for engineered vectors — the
  bundled demo included), so `canonical_rotate_barcode` was mislabelling a no-gene no-op as
  `canonical`. It now reads dnaapler's `*_reorientation_summary.tsv` and reports `no_gene` when
  `Gene_Reoriented` is `No_MMseqs2_hits`. Confirmed live: the demo barcode01 now reports
  `no_gene` (was `canonical`), length preserved, deterministic run-to-run.
  Tests: `tests/test_reorient_canonical.py`.

**Dropped (no longer planned):** Feature 07 (feature-level pass/fail table) and Feature 16
(machine-readable JSON verdict) — specs removed.

---

## Addendum — FBC24981 re-benchmark and the fixes it drove (2026-07-24)

Re-ran the 96-plasmid FBC24981 benchmark **predicted-only** (no operator size, no reference)
against EPI2ME `wf-clone-validation` (which WAS given each plasmid's `approx_size`) and the
design references. Adjudicating every difference against the design (the true sequence, not
EPI2ME) drove three fixes:

- **Inverted-repeat orientation consensus** (`steps/reconcile.py` `reorient_representative`,
  wired in `adaptive.py`). barcode17 shipped a ~2.3 kb segment in the reverse orientation
  because `choose_consensus` picks its representative by length/monomer/circular only, so it
  can pick the lone odd-orientation subassembly. Now, when the winning length-cluster splits
  on orientation and the chosen representative is the minority, we swap to the majority.
  Reference-free, so it enforces *consistency*, not design-agreement: for a plasmid whose
  subassemblies are all inverted vs the design (barcode11/17 in a fresh run), the orientation
  is genuinely ambiguous and only a reference (`--references`) resolves it.
  Tests: `tests/test_reconcile_orientation.py`.
- **Methylation-aware polishing on by default** (`medaka_bacteria` default `True`, opt-out
  `--no-bacteria`). The bacterial model fixes single-base homopolymer indels (barcodes
  18/22/24/25) AND the Dam/Dcm miscalls, with **zero regressions** on any IDENTICAL/CLEANER
  sample in the 30-sample re-polish check.
- **Flye timeout** (`config.flye_timeout`, default 600 s; `steps/assemble.py` runs Flye in its
  own process group and kills the whole tree on timeout). A pathological read set wedged
  `flye-modules` for 9+ hours (barcode45), blocking the whole batch with no cap — the CLI
  `auto` path had no stall guard (the portal has `PLASVALIDATE_STALL_TIMEOUT`). barcode45 now
  falls through to the fallback assembler and recovers.

**Result (sup, predicted-only, vs the design):** 96/96 recovered, 89/96 correct-or-cleaner
(vs EPI2ME's 86/96 *with* the size), matches-or-improves on 94/96 per sample. The two
exceptions (barcode11/17) are the inverted-repeat orientation ambiguity above.

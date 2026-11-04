# Low depth on 1.3.0: the remade tiers, and the LOW DEPTH WARN (1.3.1)

**Status: both steps done. The director signed off step 2 on 5 Nov 2026 as proposed (the
change, 0.25, the reason text); it shipped in 1.3.1.** Measured 4 Nov 2026 on PlasValidate 1.3.0 (13b0885), Medaka on the CPU.

## What was run

- **Tiers:** `thin_reads.py --tiers 100,60,50,40,30,24,15 -j 8`, seed 20261104, on the sup reads
  of all four flow cells: 384 barcodes x 7 tiers. Reads over 4x the size don't count towards
  the depth. `manifest.tsv.gz` here is the manifest; `thin_reads.py --check` against it rebuilds
  every tier and compares the sha256 of each.
- **Runs:** `run_benchmark.py` of v1.3.0 on the full reads and on each tier, without and with the
  designs (`--references designs_by_barcode`, named by barcode), 8 then 16 workers.
- **Scoring:** `score_tiers.py`, tuning on FBC24981 and FBC27737, testing on FBC27807 and FBC27848,
  as fixed in [../README.md](../README.md#low-depth) before the test flow cells were scored.
  `tiers_summary.tsv`, `tiers_per_sample.tsv.gz` and `tiers.md` here are the R1 scoring at the
  chosen fraction.

## Exact sequences per tier (all four flow cells)

"Wrong" is a sequence delivered that is not the design; "no sequence" is a sample that didn't
assemble. Exact of 376 equals exact of 384 at every tier (barcodes 02 and 19 are never exact).

| tier | arm | exact /384 | no sequence | wrong | wrong PASS | wrong WARN | wrong FAIL | exact but FAIL |
|---|---|---|---|---|---|---|---|---|
| full | no design | 372 | 0 | 12 | 4 | 8 | 0 | 8 |
| full | design | 372 | 0 | 12 | 0 | 0 | 12 | 8 |
| 100x | no design | 360 | 0 | 24 | 0 | 17 | 7 | 4 |
| 100x | design | 360 | 0 | 24 | 0 | 3 | 21 | 4 |
| 60x | no design | 367 | 0 | 17 | 0 | 1 | 16 | 337 |
| 60x | design | 367 | 0 | 17 | 0 | 0 | 17 | 337 |
| 50x | no design | 365 | 0 | 19 | 0 | 0 | 19 | 365 |
| 50x | design | 365 | 0 | 19 | 0 | 0 | 19 | 365 |
| 40x | no design | 363 | 0 | 21 | 0 | 0 | 21 | 363 |
| 40x | design | 363 | 0 | 21 | 0 | 0 | 21 | 363 |
| 30x | no design | 365 | 0 | 19 | 0 | 0 | 19 | 365 |
| 30x | design | 365 | 0 | 19 | 0 | 0 | 19 | 365 |
| 24x | no design | 309 | 55 | 20 | 0 | 0 | 20 | 309 |
| 24x | design | 309 | 55 | 20 | 0 | 0 | 20 | 309 |
| 15x | no design | 1 | 380 | 3 | 0 | 0 | 3 | 1 |
| 15x | design | 1 | 380 | 3 | 0 | 0 | 3 | 1 |

- From 60x down, nearly every exact sequence FAILs: the 60x tier is 60x of the sheet's size in
  reads, and the read-anchored consensus depth comes out just under the 60x floor.
- No wrong sequence PASSes below full depth. At full depth the 4 wrong PASSes without a design
  are barcodes 02 and 19, right but off their published design; with the design all 12 FAIL.
- 24x is the assembly floor: 55 samples don't assemble there; at 15x, 380 of 384.

## How each wrong sequence was caught (WARN or FAIL)

A sample counts under every check that flagged it; "depth only" means the depth reasons were
all it had.

| tier | arm | wrong | reference | second plasmid | second version | mixed or minority clone | homopolymer | structural | size or assembly | depth only |
|---|---|---|---|---|---|---|---|---|---|---|
| full | no design | 12 | 0 | 0 | 4 | 0 | 4 | 0 | 0 | 0 |
| full | design | 12 | 12 | 0 | 4 | 0 | 4 | 0 | 0 | 0 |
| 100x | no design | 24 | 0 | 5 | 7 | 0 | 12 | 1 | 0 | 5 |
| 100x | design | 24 | 24 | 5 | 7 | 0 | 10 | 1 | 0 | 0 |
| 60x | no design | 17 | 0 | 2 | 4 | 0 | 8 | 0 | 0 | 5 |
| 60x | design | 17 | 17 | 2 | 4 | 0 | 8 | 0 | 0 | 0 |
| 50x | no design | 19 | 0 | 4 | 7 | 1 | 5 | 3 | 3 | 6 |
| 50x | design | 19 | 19 | 4 | 7 | 1 | 5 | 3 | 3 | 0 |
| 40x | no design | 21 | 0 | 2 | 7 | 0 | 10 | 1 | 0 | 5 |
| 40x | design | 21 | 21 | 2 | 7 | 0 | 9 | 1 | 0 | 0 |
| 30x | no design | 19 | 0 | 3 | 7 | 0 | 7 | 1 | 1 | 5 |
| 30x | design | 19 | 19 | 3 | 6 | 0 | 7 | 1 | 1 | 0 |
| 24x | no design | 20 | 0 | 0 | 8 | 0 | 10 | 0 | 0 | 5 |
| 24x | design | 20 | 20 | 0 | 9 | 0 | 10 | 0 | 0 | 0 |
| 15x | no design | 3 | 0 | 2 | 0 | 2 | 0 | 2 | 1 | 0 |
| 15x | design | 3 | 3 | 2 | 0 | 2 | 0 | 2 | 1 | 0 |

With a design, the reference check catches every wrong sequence at every tier. Without one,
5 or 6 per tier from 100x down are caught by nothing but depth.

## The rule without a design (R0) fails

R0 turns a FAIL whose only reasons are depth into a WARN, with no design needed. It would turn
amber 15 wrong sequences on the tuning flow cells and 11 on the test flow cells (no-design arm,
60x to 24x): 20 are barcode02 (right but off its published design), and 6 are one base off
the design (one base missing: 5,164 of 5,165 bp and 7,220 of 7,221 bp) with nothing else flagged: barcode90 on FBC24981 at 60x and 50x, barcode22 on
FBC27737 at 50x and 40x, on FBC27807 at 30x and on FBC24981 at 24x. These are the same clones
as the 1.2.0 cases, on other flow cells. So the rule needs a design, as the design said.

## The rule with a design (R1): tuning

R1 turns a FAIL into a WARN only when: the only failure is the consensus depth, on the default
floor (the target coverage), at a depth of at least the fraction of the floor, the supplied
design matches with no difference (whole design, not a region), and the only other reasons are
"low depth" and "low read diversity".

On the tuning flow cells (FBC24981, FBC27737), design arm, all tiers:

| fraction of the 60x floor | exact FAILs | recovered | wrong sequences | wrong turned amber | full-depth FAIL turned amber |
|---|---|---|---|---|---|
| 0.25 (15x) | 866 | **734** | 68 | 0 | 0 |
| 0.4 (24x) | 866 | 682 | 68 | 0 | 0 |
| 0.5 (30x) | 866 | 522 | 68 | 0 | 0 |
| 0.67 (40x) | 866 | 324 | 68 | 0 | 0 |

No fraction turns a wrong sequence or a full-depth FAIL amber, so the pre-registered choice is
the largest recovery: **0.25**. It differs from 0.4 only at the 24x tier (124 recovered against
72), where depths fall either side of 24x; nothing below 24x assembles, so 0.25 in practice
means "whenever it assembled". The design suggested 0.4; the tuning rule picked 0.25. The test
flow cells were scored once, at 0.25 only.

## The test: once, on FBC27807 and FBC27848, at 0.25

| tier | exact FAILs | of which only depth | recovered | wrong | wrong amber | full-depth FAIL amber |
|---|---|---|---|---|---|---|
| full | 4 | 0 | 0 | 6 | 0 | 0 |
| 100x | 2 | 0 | 0 | 11 | 0 | 0 |
| 60x | 170 | 150 | 150 | 8 | 0 | 0 |
| 50x | 185 | 161 | 161 | 7 | 0 | 0 |
| 40x | 182 | 159 | 159 | 10 | 0 | 0 |
| 30x | 184 | 155 | 155 | 8 | 0 | 0 |
| 24x | 155 | 120 | 120 | 9 | 0 | 0 |
| 15x | 0 | 0 | 0 | 2 | 0 | 0 |
| **all** | 878 | | **745** | 55 | **0** | **0** |

**The gate passes:** at every tier, no wrong sequence turned amber, no full-depth FAIL turned
amber, and at least half of the exact sub-60x FAILs recovered (from 77% at 24x to 88% at 60x).
0 of 55 wrong sequences turned amber: by the rule of three, the rate is under 5.5% (95%
confidence); with the tuning flow cells too, 0 of 123, under 2.4%.

- **The 1.2.0 cases.** In the new tiers barcode22 (FBC27848) is exact at every tier where it
  assembles, and barcode90 (FBC27737) at every tier from 60x down; at 100x barcode90 is wrong
  and caught (a homopolymer WARN without the design, the reference FAIL with it). FBC24981 barcode51 (the 70% one-base
  variant) is wrong at every tier and stays FAIL in both arms. The cases that would have
  passed are the R0 ones above, and R1 doesn't touch them.
- **Inside the test flow cells, designs with an odd md5** (since all four flow cells hold the same
  96 clones): 334 of 410 exact FAILs recovered, 0 of 30 wrong turned amber (under 10%).
- **Not recovered** (133 on the test flow cells) are exact sequences that also carry another
  reason: a possible second version, an uncertain homopolymer, "not a single plasmid", a size
  conflict. They stay FAIL.

## Proof that the prediction is the code

The offline prediction was checked against the proposed code itself. A copy of the 1.3.0 engine
with the change below (LOW_DEPTH_WARN_FRAC = 0.25) re-ran QC (`validation_engine qc --run`) on
all 64 tier runs:

- the unchanged engine's `qc --run` gives each run's own `qc_summary.tsv` byte for byte (64 of 64);
- with the change, the only verdicts that move are design-arm FAIL to WARN below 60x (297 at
  60x, 317 at 50x, 315 at 40x, 306 at 30x and 244 at 24x), each with the LOW DEPTH reason and
  nothing else changed;
- nothing moves at full depth or 100x, nor anywhere without a design;
- the patched verdicts equal the offline prediction for every sample (0 differences).

The existing QC, reference and threshold tests pass with the change applied, and its own
tests (below) pass.

## Step 2: the change (signed off, in 1.3.1)

`qc_low_depth.diff` here (`git apply scripts/benchmark/low_depth/qc_low_depth.diff`) adds:

- in `validation_engine/qc.py`, `LOW_DEPTH_WARN_FRAC = 0.25` beside `MIN_COVERAGE_WARN`; the
  depth FAIL kept as `depth_fail`; and, before the verdict:

  ```python
  if (depth_fail and fail == [depth_fail] and floor and floor[1] == "target coverage"
          and record.consensus_depth >= LOW_DEPTH_WARN_FRAC * floor[0]
          and record.ref_status in ("ok", "identical") and not record.ref_variants
          and not record.ref_described
          and all(w.startswith(("low depth ", "low read diversity:")) for w in warn)):
      fail.remove(depth_fail)
      warn.insert(0, f"LOW DEPTH, sequence likely right: read-anchored consensus depth "
                     f"{record.consensus_depth:.0f}x is below the {floor[0]:.0f}x target "
                     f"coverage, but the sequence matches the supplied design exactly and "
                     f"every other check passed; a second version or plasmid is harder to "
                     f"see at this depth")
  ```

- `tests/test_qc_low_depth.py`: WARN when it matches the design; FAIL with no design, with one
  difference, with an explicit `--min-consensus-depth`, below the fraction, with a repeat or a
  second-version warning, with the design checked as a region, and with a possible second
  plasmid; full depth unchanged;
- its row in `scripts/benchmark/lod/thresholds.tsv`, naming release 1.3.1 (so the 1.3.1
  CHANGELOG entry must exist, with the numbers above, in the same commit).

The reason keeps "consensus depth", so the report's checklist row turns amber with no change.
With 1.3.1's size WARN (over 30 kb), such a sample keeps its FAIL, since that warning is not
one the rule allows.

**Decisions for the director:** (1) the change at all; (2) the fraction, 0.25 as tuned or 0.4
as the design proposed (0.4 recovers 52 fewer on the tuning flow cells, all at 24x); (3) the
reason text above.

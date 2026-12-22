# Homopolymer run lengths: a rule set on planted errors (GitHub #8, 1.3.3)

On nanopore reads a long homopolymer can come out a base off. Up to 1.3.2 QC warns when another
length has at least 0.7 times the reads of the delivered length, on runs of 6 or more. This
folder sets a rule on one-base run-length errors planted where the truth is known, tuned on half
of the designs and tested once on the other half, as K1's low-depth rule was
([../low_depth/RESULTS.md](../low_depth/RESULTS.md)).

| File | What it is |
|---|---|
| `measure.py` | the harness: each sample's runs measured read by read, as delivered and with errors planted |
| `score.py` | the rules, the tuning grid, the pre-registered choice and the scoring |
| `engine_check.py` | the changed engine's own support step and QC against `score.py`'s prediction |

The rule chosen is in `validation_engine/qc.py` (`HOMOPOLYMER_LONGER`, `HOMOPOLYMER_SHORTER`,
`uncertain_homopolymers`); the support step measures runs from 4 and writes each run's
two-bases-wider stretch in `homopolymers.tsv`'s `wide_` columns (`steps/support.py`).

## The data

- **Reads**: Oxford Nanopore's `plasmid_2025.04` (the benchmark's 96 clones on four flow cells),
  sup and hac basecalls, kept as the trim step keeps them (mean quality 9 or more).
- **Delivered sequences**: hac from the 27 Oct 2026 run of f7a61ca (353 of 384 exact, the
  benchmark's hac figure); sup from 1.3.2's release run (c220b6a, 372 of 384). The run-length
  rule judges a sequence and its reads, so a run of an earlier engine serves as long as it
  delivered the benchmark's sequences.
- **Real engine errors**: the wrong sequences of those two runs, and of K1's 1.3.0 depth tiers
  at full depth and 100x (sup, no design). Below 100x a sample FAILs on depth without a design
  and a wrong one FAILs on the design with one, so a run-length rule can't change whether a
  wrong sequence passes there; those tiers are not scored. The tiers' exact sequences at 100x
  give the correct clones warned at 100x, reported beside the choice, not part of it.
- **Plants**: in every sequence exactly its design, up to three runs, one of 9-12, one of 7-8
  and one of 5-6 bases, at least 300 bp apart, each made one base longer or shorter (chosen by
  a seed fixed per sample: `md5("hp-<basecaller>-<flow cell>-<barcode>")`). The planted
  sequence is measured against the same reads, so its planted runs are wrong by one base with
  the reads' real error profile.
- Barcodes 02 and 19 are left out (their published designs differ from the clones), as in the
  published comparison.

**Measuring.** `measure.py` runs the support step's own pileup (`pileup_barcode`: 2,000x in hash
order, identity 0.7, 40% of the read aligned) with an observer of the same reads, which records
for every run of 4 or more, and for the stretches one and two bases wider either side, the
length each read shows between the bases either side (the support step's flank rule), forward
and reverse strand apart. Its totals are the support step's `homopolymers.tsv` exactly (checked
on FBC27737 barcode01 and barcode90: every row identical). A stretch's true length comes from
aligning the measured sequence with its design, so planted errors and the engine's own are
scored alike; a wrong run is one-base errors only (a run beside a large difference, such as a
collapsed repeat, is not one).

    python scripts/benchmark/homopolymer/measure.py --data $DATA --chem hac \
        --run $RUNS/head_hac --out $O/hac.jsonl --scratch $S -j 6
    python scripts/benchmark/homopolymer/measure.py --data $DATA --chem sup \
        --run $RUNS/rel132_bench2 --out $O/sup.jsonl --scratch $S -j 6
    for t in full x100; do                       # K1's tiers: the wrong sequences, then the rest
      python scripts/benchmark/homopolymer/measure.py --data $TIERS/$t --chem sup \
          --run $K1/runs/$t/nodesign --out $O/tiers_sup.jsonl --scratch $S --tag $t --wrong-only
    done
    python scripts/benchmark/homopolymer/measure.py --data $TIERS/x100 --chem sup \
        --run $K1/runs/x100/nodesign --out $O/tiers_sup.jsonl --scratch $S --tag x100 --no-plant

(`$TIERS/full` is the dataset itself.)

## The split

By design: designs whose barcode's md5 is even tune, odd ones are held out
(`paper_numbers.holdout_half`, the split the hac polishing rule was held out on). All four flow
cells hold the same 96 clones, so holding out designs is what keeps the test independent.
FBC27737 and FBC27848 barcode90, the case that prompted this (1.3.2's dropped draw-order change
delivered 5,164 of 5,165 bp with a PASS), was seen before the split; its design is in the test
half, and it is scored as a case of its own, not as a test sample.

## The candidates

Each rule looks at one stretch with at least 20 reads (`qc.HOMOPOLYMER_MIN_READS`) whose run is at
least `min` long (4, 5 or 6), at the pads it uses (the run alone; with the stretch two bases
wider; with one and two). `D` is the stretch's length in the sequence, `c[k]` the reads showing
length `k`.

| Family | Flags a stretch when |
|---|---|
| `today` | another length has `r` x `c[D]` reads or more (1.3.2: r = 0.7, min 6, the run alone) |
| `asym` | a longer length has `a` x `c[D]` or more, or a shorter one `b` x `c[D]` or more |
| `modal` | another length has more than (1 + m) x `c[D]` (the reads' modal length) |
| `strand` | `today`'s test holds on each strand (10 reads or more on each): a strand-aware vote |
| `lik` | the reads fit D - 1 or D + 1 better than D by more than `t` per read, under each run length's error profile (by basecaller, pad and run length, fit on the tuning half's exact sequences) |
| `today+lik`, `asym+lik` | `today` or `asym` on the runs 1.3.2 judges, or `lik` on the rule's stretches |

`score.py`'s `grid()` lists every setting tried.

**A re-call** (correcting the run instead of warning): change a run to D - 1 or D + 1 where the
reads fit it better than D by more than t per read (0.25, 0.5, 1.0) and each strand's reads
most often show it.

## Result (scored once on the held-out half, 7 Nov 2026)

    python scripts/benchmark/homopolymer/score.py --data $O/hac.jsonl $O/sup.jsonl \
        $O/tiers_sup.jsonl --set test --rule 'asym(a=0.7,b=0.9;min4;pad0+2)'

| held-out half | hac: correct clones warned | hac: wrong runs caught | sup: correct clones warned | sup: wrong runs caught |
|---|---|---|---|---|
| 1.3.2's rule | 23 / 193 | 260 / 350 (planted 251 / 341, real 9 / 9) | 9 / 200 | 255 / 364 (planted 254 / 360, real 1 / 4) |
| chosen | **16 / 193** | **350 / 350** (planted 341 / 341, real 9 / 9) | **8 / 200** | **362 / 364** (planted 360 / 360, real 2 / 4) |

**The gate passes** on both basecallers: more wrong runs caught, fewer correct clones warned, no
wrong run 1.3.2 caught is missed (0 lost), and no sequence is changed (the rule warns; the
re-call was not adopted). Over both halves, correct clones warned: hac **28 of 353** (1.3.2: 36),
sup **10 of 372** (18). At 100x (sup) 7 of 194 held-out correct clones warn (1.3.2: 12).

- **Planted**: 1.3.2's rule caught every planted run of 7 to 12 bar one (sup, a 7-8 run a base
  short), and none of the runs of 5 or 6 made a base short (it doesn't measure runs under 6:
  2 of 197 by a neighbour). The chosen rule catches all 701.
- **Real errors**: the 9 held-out hac errors are long C runs (barcodes 22, 23, 25 and 90) whose
  reads are split; both rules catch them. Of the 4 sup errors (100x), the new rule adds
  FBC27807 barcode90's ATCTCCCCCC delivered as ATTCCCCCC (on the wider stretch, 11:37 against
  10:31); both rules miss barcode22's C9 delivered as C8 on two flow cells, where the reads
  favour the wrong length (8:56, 9:23): no rule on these reads can see it.
- **The re-call** would have repaired 668 planted errors and one real one on the held-out half,
  changing no right run, but it repaired none of the engine's own on the tuning half, so as
  pre-registered it is not adopted.
- **barcode90** (the 1.3.2 candidate run, FBC27737 and FBC27848, 5,164 of 5,165 bp, PASS):
  caught on both. 1.3.2's rule sees nothing (the 6 C run reads `6:1611 7:191`); the 10 bases
  around it read `10:691 11:922` and `10:658 11:891`. Re-run through the changed engine (its
  support step and QC, in place on that run's barcode90), both are WARN: "homopolymer length
  uncertain at base 2,336: the sequence has 6 C, but the reads disagree on the bases around it
  (44% show the 10 bases from 2,334 as 11, 33% as 10)".

**The engine gives the offline prediction.** `engine_check.py` runs the changed support step and
QC's `uncertain_homopolymers` on every sample of hac FBC27807 and sup FBC27848 (both halves), as
delivered and planted: 373 sequences, the runs flagged identical to `score.py`'s in every one.

**CPU.** Measuring runs from 4 and the wider stretches adds 2-4% to the support pileup (best of
three, four hac samples of FBC27807: 5.98 to 6.13 s, 11.21 to 11.66 s, 14.99 to 15.28 s, 15.13 to
15.62 s), under 1% of a sample.

## Repeated on 1.3.5 (21 Dec 2026)

The held-out half was measured again with 1.3.5 (engine 7ef043b) on the sequences 1.3.5 delivered: hac
and sup at full depth, and the 100x sup tier. The rule was not changed. **Every count is the same**:

| held-out half | hac | sup |
|---|---|---|
| wrong runs caught | 350 / 350 (planted 341 / 341, real 9 / 9) | 362 / 364 (planted 360 / 360, real 2 / 4) |
| correct clones warned | 16 / 193 | 8 / 200 |

At 100x (sup) 7 of 194 correct clones warn, as before. The two runs missed are the same two, barcode22's
C9 delivered as C8. `qc.uncertain_homopolymers` of 1.3.5, on the support step's own tables, flags the runs
`score.py` flags in all 993 sequences. The tuning half was not measured again.

## Pre-registration

Fixed before the test half is scored (`score.py --set test` refuses to run until this file is
committed unchanged).

**Choice, on the tuning half.** A rule qualifies when, on hac and on sup separately:

1. it warns no more correct clones (full-depth sequences exactly their design) than 1.3.2's rule;
2. it loses none of the wrong runs 1.3.2's rule catches, even with its thresholds 10% harder to
   reach (`score.looser`), so a threshold isn't set at the edge of one tuning error.

Of the rules that qualify: the one that catches the most wrong runs (planted and real, hac and
sup together); then one without the fitted error model (`lik` needs a table per basecaller,
shipped and refit, so it must catch more, not only warn less); then the fewest correct clones
warned; then the simpler family (today, asym, modal, strand, lik, today+lik, asym+lik), the
fewer pads, the higher run minimum.

**The re-call** is adopted only if, on the tuning half, it changes no right run in any
sequence and repairs at least one of the engine's own wrong runs (one that repairs only planted
errors fixes nothing the engine delivers); then on the test half it must change no right run.

**The gate, on the test half, scored once with the chosen rule.** On hac and on sup:

1. it catches more wrong runs than 1.3.2's rule (planted and real together);
2. it warns no more correct clones than 1.3.2's rule (the coordinator's reference: 36 of 353
   hac clones over both halves);
3. it loses none of the wrong runs 1.3.2's rule catches (no wrong run passes that 1.3.2 caught);
4. it turns no right sequence wrong (a warning can't; a re-call must change no right run);

and barcode90's case (FBC27737 and FBC27848 in the 1.3.2 candidate run) is caught or repaired.
Then the engine's own QC, on support-step tables written by the changed code, must give the
offline prediction.

**Tuning result** (`score.py --set tune --tune`): the choice is
`asym(a=0.7,b=0.9;min4;pad0+2)`: a run of 4 or more, or the stretch two bases wider either
side, is flagged when a longer length has 0.7 times the delivered length's reads or more, or a
shorter length 0.9 times or more.

| tuning half | hac: correct clones warned | hac: wrong runs caught | sup: correct clones warned | sup: wrong runs caught |
|---|---|---|---|---|
| 1.3.2's rule | 13 / 160 | 227 / 308 (real 11 / 12) | 9 / 172 | 239 / 328 |
| chosen | **12 / 160** | **308 / 308** (real 12 / 12) | **2 / 172** | **328 / 328** |

The 81 hac and 89 sup runs 1.3.2's rule misses are runs of 5 or 6 planted a base short (it
doesn't measure runs under 6), and one real hac error, FBC27737 barcode91's G7 delivered as G6 (`6:910 7:529`), caught
on the wider stretch (`10:785 11:563`). At 100x (sup) the chosen rule warns 5 of 166 correct
clones, 1.3.2's 10. The re-call repairs 594 planted errors and changes no right run, but repairs
none of the engine's own: at every real error the reads are split (hac barcode18's C9 delivered as
C10 has `9:560 10:560`), so it is not adopted.

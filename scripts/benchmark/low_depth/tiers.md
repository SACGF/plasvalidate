# Depth tiers

Runs: `runs`; sets: tune FBC24981, FBC27737; test FBC27807, FBC27848.

## Exact sequences and the wrong ones, by verdict

| tier | arm | flow cells | exact /384 | exact /376 | no sequence | wrong | wrong PASS | wrong WARN | wrong FAIL | exact FAIL |
|---|---|---|---|---|---|---|---|---|---|---|
| full | nodesign | tune | 186/192 | 186 | 0 | 6 | 2 | 4 | 0 | 4 |
| full | nodesign | test | 186/192 | 186 | 0 | 6 | 2 | 4 | 0 | 4 |
| full | design | tune | 186/192 | 186 | 0 | 6 | 0 | 0 | 6 | 4 |
| full | design | test | 186/192 | 186 | 0 | 6 | 0 | 0 | 6 | 4 |
| x100 | nodesign | tune | 179/192 | 179 | 0 | 13 | 0 | 10 | 3 | 2 |
| x100 | nodesign | test | 181/192 | 181 | 0 | 11 | 0 | 7 | 4 | 2 |
| x100 | design | tune | 179/192 | 179 | 0 | 13 | 0 | 3 | 10 | 2 |
| x100 | design | test | 181/192 | 181 | 0 | 11 | 0 | 0 | 11 | 2 |
| x60 | nodesign | tune | 183/192 | 183 | 0 | 9 | 0 | 1 | 8 | 167 |
| x60 | nodesign | test | 184/192 | 184 | 0 | 8 | 0 | 0 | 8 | 170 |
| x60 | design | tune | 183/192 | 183 | 0 | 9 | 0 | 0 | 9 | 167 |
| x60 | design | test | 184/192 | 184 | 0 | 8 | 0 | 0 | 8 | 170 |
| x50 | nodesign | tune | 180/192 | 180 | 0 | 12 | 0 | 0 | 12 | 180 |
| x50 | nodesign | test | 185/192 | 185 | 0 | 7 | 0 | 0 | 7 | 185 |
| x50 | design | tune | 180/192 | 180 | 0 | 12 | 0 | 0 | 12 | 180 |
| x50 | design | test | 185/192 | 185 | 0 | 7 | 0 | 0 | 7 | 185 |
| x40 | nodesign | tune | 181/192 | 181 | 0 | 11 | 0 | 0 | 11 | 181 |
| x40 | nodesign | test | 182/192 | 182 | 0 | 10 | 0 | 0 | 10 | 182 |
| x40 | design | tune | 181/192 | 181 | 0 | 11 | 0 | 0 | 11 | 181 |
| x40 | design | test | 182/192 | 182 | 0 | 10 | 0 | 0 | 10 | 182 |
| x30 | nodesign | tune | 181/192 | 181 | 0 | 11 | 0 | 0 | 11 | 181 |
| x30 | nodesign | test | 184/192 | 184 | 0 | 8 | 0 | 0 | 8 | 184 |
| x30 | design | tune | 181/192 | 181 | 0 | 11 | 0 | 0 | 11 | 181 |
| x30 | design | test | 184/192 | 184 | 0 | 8 | 0 | 0 | 8 | 184 |
| x24 | nodesign | tune | 154/192 | 154 | 27 | 11 | 0 | 0 | 11 | 154 |
| x24 | nodesign | test | 155/192 | 155 | 28 | 9 | 0 | 0 | 9 | 155 |
| x24 | design | tune | 154/192 | 154 | 27 | 11 | 0 | 0 | 11 | 154 |
| x24 | design | test | 155/192 | 155 | 28 | 9 | 0 | 0 | 9 | 155 |
| x15 | nodesign | tune | 1/192 | 1 | 190 | 1 | 0 | 0 | 1 | 1 |
| x15 | nodesign | test | 0/192 | 0 | 190 | 2 | 0 | 0 | 2 | 0 |
| x15 | design | tune | 1/192 | 1 | 190 | 1 | 0 | 0 | 1 | 1 |
| x15 | design | test | 0/192 | 0 | 190 | 2 | 0 | 0 | 2 | 0 |

## How the wrong ones were caught (WARN or FAIL)

| tier | arm | wrong | reference | second plasmid | second version | mixed clone | homopolymer | structural | size/assembly | depth only | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| full | nodesign | 6 | 0 | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 0 |
| full | nodesign | 6 | 0 | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 0 |
| full | design | 6 | 6 | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 0 |
| full | design | 6 | 6 | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 0 |
| x100 | nodesign | 13 | 0 | 3 | 3 | 0 | 8 | 1 | 0 | 2 | 0 |
| x100 | nodesign | 11 | 0 | 2 | 4 | 0 | 4 | 0 | 0 | 3 | 0 |
| x100 | design | 13 | 13 | 3 | 3 | 0 | 5 | 1 | 0 | 0 | 0 |
| x100 | design | 11 | 11 | 2 | 4 | 0 | 5 | 0 | 0 | 0 | 0 |
| x60 | nodesign | 9 | 0 | 1 | 2 | 0 | 4 | 0 | 0 | 3 | 0 |
| x60 | nodesign | 8 | 0 | 1 | 2 | 0 | 4 | 0 | 0 | 2 | 0 |
| x60 | design | 9 | 9 | 1 | 2 | 0 | 4 | 0 | 0 | 0 | 0 |
| x60 | design | 8 | 8 | 1 | 2 | 0 | 4 | 0 | 0 | 0 | 0 |
| x50 | nodesign | 12 | 0 | 3 | 5 | 1 | 3 | 3 | 2 | 4 | 0 |
| x50 | nodesign | 7 | 0 | 1 | 2 | 0 | 2 | 0 | 1 | 2 | 0 |
| x50 | design | 12 | 12 | 3 | 5 | 1 | 3 | 3 | 2 | 0 | 0 |
| x50 | design | 7 | 7 | 1 | 2 | 0 | 2 | 0 | 1 | 0 | 0 |
| x40 | nodesign | 11 | 0 | 1 | 3 | 0 | 6 | 0 | 0 | 3 | 0 |
| x40 | nodesign | 10 | 0 | 1 | 4 | 0 | 4 | 1 | 0 | 2 | 0 |
| x40 | design | 11 | 11 | 1 | 2 | 0 | 5 | 0 | 0 | 0 | 0 |
| x40 | design | 10 | 10 | 1 | 5 | 0 | 4 | 1 | 0 | 0 | 0 |
| x30 | nodesign | 11 | 0 | 2 | 3 | 0 | 5 | 0 | 0 | 2 | 0 |
| x30 | nodesign | 8 | 0 | 1 | 4 | 0 | 2 | 1 | 1 | 3 | 0 |
| x30 | design | 11 | 11 | 2 | 2 | 0 | 5 | 0 | 0 | 0 | 0 |
| x30 | design | 8 | 8 | 1 | 4 | 0 | 2 | 1 | 1 | 0 | 0 |
| x24 | nodesign | 11 | 0 | 0 | 3 | 0 | 5 | 0 | 0 | 3 | 0 |
| x24 | nodesign | 9 | 0 | 0 | 5 | 0 | 5 | 0 | 0 | 2 | 0 |
| x24 | design | 11 | 11 | 0 | 3 | 0 | 5 | 0 | 0 | 0 | 0 |
| x24 | design | 9 | 9 | 0 | 6 | 0 | 5 | 0 | 0 | 0 | 0 |
| x15 | nodesign | 1 | 0 | 1 | 0 | 1 | 0 | 1 | 0 | 0 | 0 |
| x15 | nodesign | 2 | 0 | 1 | 0 | 1 | 0 | 1 | 1 | 0 | 0 |
| x15 | design | 1 | 1 | 1 | 0 | 1 | 0 | 1 | 0 | 0 | 0 |
| x15 | design | 2 | 2 | 1 | 0 | 1 | 0 | 1 | 1 | 0 | 0 |

## The four cases of 1.2.0 (wrong in the old tiers, depth reasons only)

| flow cell | barcode | tier | arm | exact | verdict | predicted | reasons |
|---|---|---|---|---|---|---|---|
| FBC27737 | barcode90 | full | nodesign | True | PASS | PASS |  |
| FBC27737 | barcode90 | full | design | True | PASS | PASS |  |
| FBC27737 | barcode90 | x100 | nodesign | False | WARN | WARN | homopolymer length uncertain at base 2,023: the sequence has 8 C, but the reads disagree (29% show 7, 39% show 8); nanop |
| FBC27737 | barcode90 | x100 | design | False | FAIL | FAIL | differs from the reference at 1 position (identity 99.98%): base 3,666: 1 extra base (T) here that the reference lacks ( |
| FBC27737 | barcode90 | x60 | nodesign | True | WARN | WARN | low read diversity: only 61x distinct coverage across all subsamples vs 61x per subsample; reads were heavily reused (su |
| FBC27737 | barcode90 | x60 | design | True | WARN | WARN | low read diversity: only 61x distinct coverage across all subsamples vs 61x per subsample; reads were heavily reused (su |
| FBC27737 | barcode90 | x50 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 51x is below the 60x target coverage; too few reads aligned to support the consensus; low  |
| FBC27737 | barcode90 | x50 | design | True | FAIL | WARN | read-anchored consensus depth 51x is below the 60x target coverage; too few reads aligned to support the consensus; low  |
| FBC27737 | barcode90 | x40 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 40x is below the 60x target coverage; too few reads aligned to support the consensus; low  |
| FBC27737 | barcode90 | x40 | design | True | FAIL | FAIL | read-anchored consensus depth 40x is below the 60x target coverage; too few reads aligned to support the consensus; poss |
| FBC27737 | barcode90 | x30 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 30x is below the 60x target coverage; too few reads aligned to support the consensus; low  |
| FBC27737 | barcode90 | x30 | design | True | FAIL | WARN | read-anchored consensus depth 30x is below the 60x target coverage; too few reads aligned to support the consensus; low  |
| FBC27737 | barcode90 | x24 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 24x is below the 60x target coverage; too few reads aligned to support the consensus; poss |
| FBC27737 | barcode90 | x24 | design | True | FAIL | FAIL | read-anchored consensus depth 24x is below the 60x target coverage; too few reads aligned to support the consensus; poss |
| FBC27737 | barcode90 | x15 | nodesign | False | FAIL | FAIL | not assembled: too few reads for a ~5150 bp plasmid (~15x available) |
| FBC27737 | barcode90 | x15 | design | False | FAIL | FAIL | not assembled: too few reads for a ~5150 bp plasmid (~15x available) |
| FBC27848 | barcode22 | full | nodesign | True | WARN | WARN | homopolymer length uncertain at base 1,358: the sequence has 9 C, but the reads disagree (48% show 8, 31% show 9); nanop |
| FBC27848 | barcode22 | full | design | True | WARN | WARN | homopolymer length uncertain at base 6,689: the sequence has 9 G, but the reads disagree (47% show 8, 31% show 9); nanop |
| FBC27848 | barcode22 | x100 | nodesign | True | WARN | WARN | homopolymer length uncertain at base 1,358: the sequence has 9 C, but the reads disagree (46% show 8, 35% show 9); nanop |
| FBC27848 | barcode22 | x100 | design | True | WARN | WARN | homopolymer length uncertain at base 6,689: the sequence has 9 G, but the reads disagree (47% show 8, 37% show 9); nanop |
| FBC27848 | barcode22 | x60 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 59x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x60 | design | True | FAIL | FAIL | read-anchored consensus depth 59x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x50 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 49x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x50 | design | True | FAIL | FAIL | read-anchored consensus depth 49x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x40 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 40x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x40 | design | True | FAIL | FAIL | read-anchored consensus depth 40x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x30 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 30x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x30 | design | True | FAIL | FAIL | read-anchored consensus depth 30x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x24 | nodesign | True | FAIL | FAIL | read-anchored consensus depth 24x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x24 | design | True | FAIL | FAIL | read-anchored consensus depth 24x is below the 60x target coverage; too few reads aligned to support the consensus; homo |
| FBC27848 | barcode22 | x15 | nodesign | False | FAIL | FAIL | not assembled: too few reads for a ~7167 bp plasmid (~16x available) |
| FBC27848 | barcode22 | x15 | design | False | FAIL | FAIL | not assembled: too few reads for a ~7167 bp plasmid (~16x available) |
| FBC24981 | barcode51 | full | nodesign | False | WARN | WARN | possible second version of the plasmid (base 1,681: G in 29% of reads, A in the sequence), where nanopore reads don't go |
| FBC24981 | barcode51 | full | design | False | FAIL | FAIL | differs from the reference at 1 position (identity 99.97%): base 2,035: T here, C in the reference (70.6% of reads as he |
| FBC24981 | barcode51 | x100 | nodesign | False | WARN | WARN | possible second version of the plasmid (base 1,681: G in 28% of reads, A in the sequence), where nanopore reads don't go |
| FBC24981 | barcode51 | x100 | design | False | FAIL | FAIL | differs from the reference at 1 position (identity 99.97%): base 2,035: T here, C in the reference (72.5% of reads as he |
| FBC24981 | barcode51 | x60 | nodesign | False | WARN | WARN | possible second version of the plasmid (base 1,681: G in 31% of reads, A in the sequence), where nanopore reads don't go |
| FBC24981 | barcode51 | x60 | design | False | FAIL | FAIL | differs from the reference at 1 position (identity 99.97%): base 2,035: T here, C in the reference (68.9% of reads as he |
| FBC24981 | barcode51 | x50 | nodesign | False | FAIL | FAIL | read-anchored consensus depth 50x is below the 60x target coverage; too few reads aligned to support the consensus; poss |
| FBC24981 | barcode51 | x50 | design | False | FAIL | FAIL | read-anchored consensus depth 50x is below the 60x target coverage; too few reads aligned to support the consensus; diff |
| FBC24981 | barcode51 | x40 | nodesign | False | FAIL | FAIL | read-anchored consensus depth 40x is below the 60x target coverage; too few reads aligned to support the consensus; poss |
| FBC24981 | barcode51 | x40 | design | False | FAIL | FAIL | read-anchored consensus depth 40x is below the 60x target coverage; too few reads aligned to support the consensus; diff |
| FBC24981 | barcode51 | x30 | nodesign | False | FAIL | FAIL | read-anchored consensus depth 30x is below the 60x target coverage; too few reads aligned to support the consensus; poss |
| FBC24981 | barcode51 | x30 | design | False | FAIL | FAIL | read-anchored consensus depth 30x is below the 60x target coverage; too few reads aligned to support the consensus; diff |
| FBC24981 | barcode51 | x24 | nodesign | False | FAIL | FAIL | read-anchored consensus depth 24x is below the 60x target coverage; too few reads aligned to support the consensus; poss |
| FBC24981 | barcode51 | x24 | design | False | FAIL | FAIL | read-anchored consensus depth 24x is below the 60x target coverage; too few reads aligned to support the consensus; diff |
| FBC24981 | barcode51 | x15 | nodesign | False | FAIL | FAIL | not assembled: too few reads for a ~2827 bp plasmid (~16x available) |
| FBC24981 | barcode51 | x15 | design | False | FAIL | FAIL | not assembled: too few reads for a ~2827 bp plasmid (~16x available) |

## Rule R1 (design required)

| set | designs | min frac | tier | arm | exact FAIL | of which depth only | recovered | wrong | wrong amber | full-depth FAIL amber |
|---|---|---|---|---|---|---|---|---|---|---|
| tune | all | 0.25 | full | design | 4 | 0 | 0 | 6 | 0 | 0 |
| tune | all | 0.25 | x100 | design | 2 | 0 | 0 | 13 | 0 | 0 |
| tune | all | 0.25 | x60 | design | 167 | 147 | 147 | 9 | 0 | 0 |
| tune | all | 0.25 | x50 | design | 180 | 156 | 156 | 12 | 0 | 0 |
| tune | all | 0.25 | x40 | design | 181 | 156 | 156 | 11 | 0 | 0 |
| tune | all | 0.25 | x30 | design | 181 | 151 | 151 | 11 | 0 | 0 |
| tune | all | 0.25 | x24 | design | 154 | 124 | 124 | 11 | 0 | 0 |
| tune | all | 0.25 | x15 | design | 1 | 0 | 0 | 1 | 0 | 0 |
| **tune** | all | 0.25 | all | | 866 | | **734** | 68 | **0** (rule of three: under 4.4%) | **0** |
| tune | odd md5 | 0.25 | full | design | 4 | 0 | 0 | 4 | 0 | 0 |
| tune | odd md5 | 0.25 | x100 | design | 2 | 0 | 0 | 7 | 0 | 0 |
| tune | odd md5 | 0.25 | x60 | design | 76 | 66 | 66 | 5 | 0 | 0 |
| tune | odd md5 | 0.25 | x50 | design | 84 | 71 | 71 | 6 | 0 | 0 |
| tune | odd md5 | 0.25 | x40 | design | 85 | 71 | 71 | 5 | 0 | 0 |
| tune | odd md5 | 0.25 | x30 | design | 84 | 68 | 68 | 6 | 0 | 0 |
| tune | odd md5 | 0.25 | x24 | design | 76 | 57 | 57 | 5 | 0 | 0 |
| tune | odd md5 | 0.25 | x15 | design | 1 | 0 | 0 | 0 | 0 | 0 |
| **tune** | odd md5 | 0.25 | all | | 408 | | **333** | 34 | **0** (rule of three: under 8.8%) | **0** |
| test | all | 0.25 | full | design | 4 | 0 | 0 | 6 | 0 | 0 |
| test | all | 0.25 | x100 | design | 2 | 0 | 0 | 11 | 0 | 0 |
| test | all | 0.25 | x60 | design | 170 | 150 | 150 | 8 | 0 | 0 |
| test | all | 0.25 | x50 | design | 185 | 161 | 161 | 7 | 0 | 0 |
| test | all | 0.25 | x40 | design | 182 | 159 | 159 | 10 | 0 | 0 |
| test | all | 0.25 | x30 | design | 184 | 155 | 155 | 8 | 0 | 0 |
| test | all | 0.25 | x24 | design | 155 | 120 | 120 | 9 | 0 | 0 |
| test | all | 0.25 | x15 | design | 0 | 0 | 0 | 2 | 0 | 0 |
| **test** | all | 0.25 | all | | 878 | | **745** | 55 | **0** (rule of three: under 5.5%) | **0** |
| test | odd md5 | 0.25 | full | design | 4 | 0 | 0 | 4 | 0 | 0 |
| test | odd md5 | 0.25 | x100 | design | 2 | 0 | 0 | 6 | 0 | 0 |
| test | odd md5 | 0.25 | x60 | design | 77 | 65 | 65 | 5 | 0 | 0 |
| test | odd md5 | 0.25 | x50 | design | 85 | 72 | 72 | 5 | 0 | 0 |
| test | odd md5 | 0.25 | x40 | design | 84 | 70 | 70 | 6 | 0 | 0 |
| test | odd md5 | 0.25 | x30 | design | 86 | 71 | 71 | 4 | 0 | 0 |
| test | odd md5 | 0.25 | x24 | design | 76 | 56 | 56 | 4 | 0 | 0 |
| test | odd md5 | 0.25 | x15 | design | 0 | 0 | 0 | 0 | 0 | 0 |
| **test** | odd md5 | 0.25 | all | | 410 | | **334** | 30 | **0** (rule of three: under 10.0%) | **0** |


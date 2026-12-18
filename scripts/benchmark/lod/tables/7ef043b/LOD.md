# Limits of detection, engine 7ef043b

Engine per kind: control 7ef043b; del10 7ef043b; ins1k 7ef043b; mixed3 7ef043b; plasmid 7ef043b; shared 7ef043b; snp 7ef043b; sv500 7ef043b.
Medaka: cpu. Runs: 5130, errors: 0.

Real FBC24981 reads of three clean clones (barcode55 2.7 kb, barcode88 5.2 kb, barcode09 7.2 kb), with a known share of reads replaced or edited; 5 seeds x 3 clones = 15 runs per cell. A run is caught when the check named in brackets flags it (WARN or FAIL). LoD = the lowest share caught in >= 95% of runs at that share and every share above it. 15 of 15 has a Clopper-Pearson lower 95% bound of 78%.

## Second plasmid (unrelated)  (check: second_plasmid)

| reads | depth | 0.5% | 1% | 2% | 5% | 7% | 10% | 12% | 15% | 20% | 30% | 50% | LoD |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sup | 100x | 0/15 | 0/15 | 0/15 | 1/15 | 4/15 | 7/15 | 11/15 | 14/15 | 15/15 | 15/15 | 15/15 | 20% |
| sup | 500x | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 8/15 | 12/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15% |
| sup | 2000x | 0/15 | 0/15 | 0/15 | 0/15 | 1/15 | 9/15 | 13/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15% |
| hac | 100x | 0/15 | 0/15 | 0/15 | 0/15 | 1/15 | 10/15 | 12/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15% |
| hac | 500x | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 9/15 | 13/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15% |
| hac | 2000x | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 8/15 | 13/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15% |

At 20%: 90 runs; flagged as second_plasmid 90, second_version 6

At 50%: 90 runs; flagged as second_plasmid 90, second_version 29, mixed_clone 6, structural 17, minority_clone 12
Delivered sequence not clone A: 10% 1, 12% 1, 50% 59

## Second plasmid sharing 74% (backbone)  (check: second_plasmid or structural)

| reads | depth | 10% | 15% | 20% | 30% | 40% | 50% | LoD |
|---|---|---|---|---|---|---|---|---|
| sup | 100x | 0/5 | 4/5 | 4/5 | 5/5 | 5/5 | 5/5 | 30% |
| sup | 500x | 0/5 | 2/5 | 5/5 | 5/5 | 5/5 | 5/5 | 20% |
| sup | 2000x | 0/5 | 3/5 | 5/5 | 5/5 | 5/5 | 5/5 | 20% |
| hac | 100x | 0/5 | 5/5 | 5/5 | 5/5 | 5/5 | 5/5 | 15% |
| hac | 500x | 0/5 | 5/5 | 5/5 | 5/5 | 5/5 | 5/5 | 15% |
| hac | 2000x | 0/5 | 4/5 | 5/5 | 5/5 | 5/5 | 5/5 | 20% |

At 20%: 30 runs; flagged as second_plasmid 29, second_version 2, structural 4

At 50%: 30 runs; flagged as second_plasmid 22, second_version 1, structural 28
Delivered sequence not clone A: 50% 8

## Second version: one-base substitution  (check: second_version or mixed_clone)

| reads | depth | 0.5% | 1% | 2% | 5% | 10% | 15% | 20% | 22% | 25% | 30% | 50% | LoD |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sup | 100x | 0/15 | 0/15 | 0/15 | 1/15 | 0/15 | 0/15 | 5/15 | 15/15 | 14/15 | 15/15 | 15/15 | 30% |
| sup | 500x | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 15/15 | 15/15 | 15/15 | 15/15 | 22% |
| sup | 2000x | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 15/15 | 15/15 | 15/15 | 15/15 | 22% |
| hac | 100x | 2/15 | 0/15 | 1/15 | 0/15 | 1/15 | 3/15 | 6/15 | 13/15 | 15/15 | 15/15 | 15/15 | 25% |
| hac | 500x | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 2/15 | 15/15 | 15/15 | 15/15 | 15/15 | 22% |
| hac | 2000x | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 0/15 | 15/15 | 15/15 | 15/15 | 15/15 | 22% |

At 20%: 90 runs; flagged as second_version 13, structural 1

At 50%: 90 runs; flagged as second_version 90, structural 1
Delivered sequence is the minority version: 50% 50 (of 90 per share)

## Second version: 10 bp deletion  (check: second_version or mixed_clone)

| reads | depth | 10% | 15% | 20% | 22% | 25% | 30% | 50% | LoD |
|---|---|---|---|---|---|---|---|---|---|
| sup | 100x | 0/15 | 0/15 | 1/15 | 4/15 | 12/15 | 14/15 | 15/15 | 50% |
| sup | 500x | 0/15 | 0/15 | 0/15 | 3/15 | 13/15 | 15/15 | 15/15 | 30% |
| sup | 2000x | 0/15 | 0/15 | 0/15 | 2/15 | 10/15 | 15/15 | 15/15 | 30% |
| hac | 100x | 0/15 | 3/15 | 6/15 | 10/15 | 14/15 | 15/15 | 15/15 | 30% |
| hac | 500x | 0/15 | 0/15 | 0/15 | 4/15 | 12/15 | 15/15 | 15/15 | 30% |
| hac | 2000x | 0/15 | 0/15 | 0/15 | 4/15 | 10/15 | 15/15 | 15/15 | 30% |

At 20%: 90 runs; flagged as second_version 7, minority_clone 1

At 50%: 90 runs; flagged as second_version 90
Delivered sequence is the minority version: never

## Mixed clone: three substitutions together  (check: mixed_clone or second_version or minority_clone)

| reads | depth | 0.5% | 1% | 2% | 5% | 10% | 15% | 20% | 22% | 25% | 30% | 50% | LoD |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sup | 100x | 0/15 | 0/15 | 0/15 | 0/15 | 3/15 | 6/15 | 14/15 | 15/15 | 15/15 | 15/15 | 15/15 | 22% |
| sup | 500x | 0/15 | 0/15 | 2/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 5% |
| sup | 2000x | 0/15 | 0/15 | 2/15 | 14/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 10% |
| hac | 100x | 5/15 | 1/15 | 3/15 | 3/15 | 7/15 | 10/15 | 14/15 | 15/15 | 15/15 | 15/15 | 15/15 | 22% |
| hac | 500x | 0/15 | 0/15 | 1/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 5% |
| hac | 2000x | 0/15 | 0/15 | 1/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 5% |

At 20%: 90 runs; flagged as second_version 48, mixed_clone 20, minority_clone 59

At 50%: 90 runs; flagged as second_version 80, mixed_clone 21, minority_clone 49
Delivered sequence is the minority version: 50% 20 (of 90 per share)

## Subpopulation: 500 bp deletion  (check: structural or second_version)

| reads | depth | 10% | 15% | 20% | 25% | 30% | 40% | 50% | LoD |
|---|---|---|---|---|---|---|---|---|---|
| sup | 100x | 0/15 | 0/15 | 14/15 | 15/15 | 15/15 | 15/15 | 15/15 | 25% |
| sup | 500x | 0/15 | 2/15 | 10/15 | 15/15 | 15/15 | 15/15 | 15/15 | 25% |
| sup | 2000x | 0/15 | 2/15 | 12/15 | 14/15 | 15/15 | 15/15 | 15/15 | 30% |
| hac | 100x | 0/15 | 2/15 | 13/15 | 15/15 | 15/15 | 15/15 | 15/15 | 25% |
| hac | 500x | 0/15 | 2/15 | 12/15 | 15/15 | 15/15 | 15/15 | 15/15 | 25% |
| hac | 2000x | 0/15 | 3/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 20% |

At 20%: 90 runs; flagged as second_version 20, structural 72

At 50%: 90 runs; flagged as second_version 90, structural 90
Delivered sequence is the minority version: never

## Subpopulation: 1.3 kb insertion  (check: structural or second_version)

| reads | depth | 10% | 15% | 20% | 25% | 30% | 40% | 50% | LoD |
|---|---|---|---|---|---|---|---|---|---|
| sup | 100x | 2/15 | 14/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 20% |
| sup | 500x | 1/15 | 14/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 20% |
| sup | 2000x | 4/15 | 12/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 20% |
| hac | 100x | 2/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15% |
| hac | 500x | 6/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15% |
| hac | 2000x | 7/15 | 11/15 | 15/15 | 15/15 | 15/15 | 15/15 | 15/15 | 20% |

At 20%: 90 runs; flagged as second_version 1, structural 90

At 50%: 90 runs; flagged as second_version 61, structural 90
Delivered sequence is the minority version: 50% 6 (of 90 per share)

## Clean controls (0%): false flags

| reads | depth | runs | second plasmid | second version | mixed clone | structural | any WARN/FAIL |
|---|---|---|---|---|---|---|---|
| sup | 100x | 15 | 0 | 0 | 0 | 0 | 15 |
| sup | 500x | 15 | 0 | 0 | 0 | 0 | 0 |
| sup | 2000x | 15 | 0 | 0 | 0 | 0 | 0 |
| hac | 100x | 15 | 0 | 2 | 0 | 0 | 15 |
| hac | 500x | 15 | 0 | 0 | 0 | 0 | 0 |
| hac | 2000x | 15 | 0 | 0 | 0 | 0 | 0 |

Possible minority clone in a clean control: 0.

## LoD summary

| check | sup 100x | sup 500x | sup 2000x | hac 100x | hac 500x | hac 2000x |
|---|---|---|---|---|---|---|
| Second plasmid (unrelated) | 20% | 15% | 15% | 15% | 15% | 15% |
| Second plasmid sharing 74% (backbone) | 30% | 20% | 20% | 15% | 15% | 20% |
| Second version: one-base substitution | 30% | 22% | 22% | 25% | 22% | 22% |
| Second version: 10 bp deletion | 50% | 30% | 30% | 30% | 30% | 30% |
| Mixed clone: three substitutions together | 22% | 5% | 10% | 22% | 5% | 5% |
| Subpopulation: 500 bp deletion | 25% | 25% | 30% | 25% | 25% | 20% |
| Subpopulation: 1.3 kb insertion | 20% | 20% | 20% | 15% | 15% | 20% |

## LoD summary, FAIL only

| check | sup 100x | sup 500x | sup 2000x | hac 100x | hac 500x | hac 2000x |
|---|---|---|---|---|---|---|
| Second plasmid (unrelated) | 30% | 20% | 15% | 30% | 20% | 20% |
| Second plasmid sharing 74% (backbone) | 30% | 20% | 30% | 30% | 20% | 20% |
| Second version: one-base substitution | >50% | >50% | >50% | >50% | >50% | >50% |
| Second version: 10 bp deletion | >50% | >50% | >50% | >50% | >50% | >50% |
| Mixed clone: three substitutions together | >50% | >50% | >50% | >50% | >50% | >50% |
| Subpopulation: 500 bp deletion | 30% | 30% | 30% | 40% | 40% | 40% |
| Subpopulation: 1.3 kb insertion | 20% | 25% | 25% | 30% | 20% | 25% |

## Wrong sequence and PASS

0 of 4140 runs (every kind but the unrelated second plasmid) delivered a sequence that is neither clone A nor the edited version and PASSed.

## Command line against in-process

60 runs both ways: the same verdict in 60, the same sequence in 60, the same checks flagged in 60.

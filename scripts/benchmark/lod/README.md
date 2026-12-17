# Limits of detection

How small a share of a second plasmid, or of a second version of the plasmid, PlasValidate
detects. Each run mixes real nanopore reads of a clean clone with a known share of something
else, runs the engine on the mixture and records what QC said. The paper reports the 5,130 runs
on PlasValidate 1.3.5 (engine 7ef043b, 15 December 2026): Supplementary Tables S3 and S6. Their
results are committed in `archive/7ef043b.jsonl.gz` and scored in `tables/7ef043b/`. Two earlier
engines are kept beside them: 13b0885 (1.3.0, the same 5,130 runs) and 995edd2 (the first 4,410).

| File | What it is |
|---|---|
| `mix.py` | the inputs, the edits and the mixtures (the seeds are the original harness's) |
| `run_lod.py` | the grid and the runner: one JSON line per run |
| `score_lod.py` | the scorer: `lod_cells.tsv`, `lod95.tsv` and `LOD.md` |
| `archive/<engine>.jsonl.gz` | every run's result, per engine (no paths in them) |
| `expected_<engine>.tsv` | each archive's cells, which `score_lod.py --check` and the tests compare with |
| `tables/<engine>/` | the scored tables of an archived engine |
| `thresholds.tsv` | the QC thresholds behind these limits, checked against the code by a test |

## The data and the mixtures

Oxford Nanopore's `plasmid_2025.04` dataset, laid out as for the benchmark
([../README.md](../README.md)). The reads are FBC24981's sup and hac reads of three clones that
are exact and PASS on every flow cell: barcode55 (2.7 kb), barcode88 (5.2 kb) and barcode09
(7.2 kb).

| Kind | What is admixed |
|---|---|
| `plasmid` | a share of the reads from an unrelated clean clone (barcode01 or barcode43) |
| `shared` | the same from barcode60, which shares 74% of barcode55's sequence (its backbone) |
| `snp` | a one-base substitution in a share of the reads covering the site |
| `del10` | 10 bases missing from a share of the reads covering the site |
| `mixed3` | three substitutions together, in a share of the molecules |
| `sv500` | 500 bases missing from a share of the reads |
| `ins1k` | a 1.3 kb insertion, with nanopore-like errors, in a share of the reads |
| `control` | nothing admixed |

The edits are made in the reads themselves, on both strands, away from homopolymers and
Dam/Dcm sites. The shares run from 0.5% to 50%, at 100x, 500x and 2,000x, with 5 seeds, so a
cell (kind, reads, depth, share) is 15 runs (5 for `shared`).

A run's reads depend only on its id (`<clone>-<kind>-<share>-<depth>-<reads>-<seed>`): its draw
is seeded by the md5 of the id, the insertion by `ins-<clone>` and its errors by the read's
name. So a rerun on a new engine uses the same reads, and only the engine differs.

## Running it

    python scripts/benchmark/lod/run_lod.py pilot     --data $DATA --out $O --engine-root $E -j 8
    python scripts/benchmark/lod/run_lod.py release   --data $DATA --out $O --engine-root $E -j 8
    python scripts/benchmark/lod/run_lod.py extension --data $DATA --out $O --engine-root $E -j 8
    python scripts/benchmark/lod/run_lod.py cli-check --data $DATA --out $O --engine-root $E \
        --via-cli --results $O/results_cli.jsonl
    python scripts/benchmark/lod/run_lod.py second-version --data $DATA --out $O --engine-root $E -j 8
    python scripts/benchmark/lod/score_lod.py --results $O/results.jsonl --cli $O/results_cli.jsonl

- `release` is the first 4,410 runs: the clean controls, every share of the unrelated
  second plasmid, and the other kinds from 10% up. `extension` is `snp` and `mixed3` at 0.5% to
  5% (720 runs), where the minority-clone check works. `pilot` is the first 48 release runs, for
  timing. `second-version` (1.3.4) is the release runs of the five edited kinds (`snp`, `del10`,
  `mixed3`, `sv500`, `ins1k`) from 15% up: 2,700 runs, 540 a seed. The results file is resumable.
- From 1.3.4 every run also records the second version the engine built: whether
  `barcode01.second_version.fasta` was written (`second_version_file`), its status and share,
  and whether it is exactly the other version (`second_version_exact`: the edit when the
  delivered sequence is the clone, the clone when it is the edit; empty when it is neither).
- `--engine-root` is the checkout whose `validation_engine` runs (default: this one), for
  example a worktree at a release tag: `git worktree add --detach <dir> v1.3.0`. The engine runs
  in-process (`pipeline.run_barcode` and `qc.run`, which leave out the run-level cross-check);
  `cli-check` runs 60 of the release runs through `python -m validation_engine -p 1 auto`
  instead, to show the two agree.
- Medaka runs on the CPU (`CUDA_VISIBLE_DEVICES` is emptied; `--allow-gpu` leaves it): twelve
  Medakas on an 8 GB GPU ran out of its memory, and the CPU gives the same sequences.
- `--seeds 0-9` adds seeds; `--scratch` is where each run's working folder goes.
- Each result records the engine (`engine`, `engine_commit`, `engine_dirty`, `engine_version`),
  `medaka_backend` and the route, and which checks flagged the run: from 1.3.0 on also at FAIL
  level (`*_fail`).

The 1.3.5 run (5,130 runs, Medaka on the CPU, 14 processes) took 5 h 25 min: 4 h 38 min for
`release` and 41 min for `extension`, then 5 min for `cli-check`. All 42 limits, at WARN and at
FAIL, are those of 1.3.0; the caught count moved in 14 of the 360 cells, all below their limit.
It also records the second version each run delivered: 2,088 of the 3,870 edited-clone runs wrote
one, and where the delivered sequence was one of the two versions (2,004) it was exactly the
other in 1,899.

The 1.3.0 rerun (5,130 runs, Medaka on the CPU) took 97.5 run-hours: 29, 68 and 108 s a run
at 100x, 500x and 2,000x, 130 s for a mixed clone (its co-segregation test), so about 6 hours
on 16 processes. 995edd2's 4,410 runs, with Medaka on a GPU, took 33.6 run-hours.

`second-version` on 1.3.4 (1c5bfdd, seed 0, 540 runs, 18 Nov 2026): every verdict, reason and
delivered sequence is as on 1.3.3. A second version is written in 410 runs. Where the delivered
sequence is one of the two versions (389), it is exactly the other in 372, and 16 of the 17
misses are on HAC reads; from 25% to 40% of the molecules it is exact in 201 of 216 runs. In the
other 21, mostly mixed clones at 50%, the delivered sequence is itself neither version (20
FAIL). At 15% few runs are flagged, so few are built, except the 1.3 kb insertion (16 of 18);
the one-base change is seldom built below 22% and the 10 bp deletion below 25%.

## Scoring

A run is caught when a check relevant to its kind flags it, as a WARN or a FAIL:

| Kind | Checks |
|---|---|
| `plasmid` | second plasmid |
| `shared` | second plasmid or structural |
| `snp`, `del10` | second version (or most reads disagree) or mixed clone |
| `mixed3` | mixed clone, second version or possible minority clone |
| `sv500`, `ins1k` | structural or second version |

The checks are read from each run's reasons, so every engine's results are read the same way.
LoD95 is the lowest share caught in at least 95% of the runs there and at every higher share
tested: with 15 runs that is 15 of 15, whose Clopper-Pearson lower 95% bound is 78%. The FAIL
column counts only checks that FAIL the run (n/a for 995edd2, which didn't record them).

    python scripts/benchmark/lod/score_lod.py --results archive/7ef043b.jsonl.gz \
        --out /tmp/lod --check expected_7ef043b.tsv

reproduces the paper's limits and exits 1 on any difference; `tests/test_lod_harness.py` does the same for
every archive.

## Where the limits are used

`validation_engine/limits.py` holds the ranges of LoD95 for a second plasmid and for a second
version, from the latest engine's `lod95.tsv`, and the sentence every report's methods carries.
`tests/test_limits.py` checks the two agree. A change to a threshold in `thresholds.tsv` follows
[docs/accuracy.md](../../../docs/accuracy.md), "Changing a threshold".

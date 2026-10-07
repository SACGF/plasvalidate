# Accuracy

Ease of use is worth nothing if the answer is wrong, so PlasValidate was scored on Oxford
Nanopore's public `plasmid_2025.04` dataset: 96 designs, each sequenced on four `sup` flow
cells, 384 clones in all, against each clone's design sequence and against EPI2ME `wf-clone-validation`'s published
outputs for the same reads. A clone counts as exact only if the delivered sequence **is** the
design: same length, no substitution, no insertion or deletion, judged circularly so the start
position and strand don't matter.

**EPI2ME was given each plasmid's expected size** (the sample sheet's `approx_size`), because
that is the input it expects. **PlasValidate was given none of it**, because that is the goal:
hands-free validation from the long reads alone, with no command line, no reference, no expected
size, nothing to supply. The two are not run on equal footing, and that is the point, to show
what PlasValidate recovers with none of the design information EPI2ME is handed. Even so, it
matches the design on more plasmids than the size-guided EPI2ME:

| 384 clones, 4 flow cells | Exact to the design | All four flow cells, 12 CPUs | CPU time |
|---|---|---|---|
| PlasValidate (reads only) | **372/384** (372/376) | **20.8 min** | **3.4 CPU-hours** |
| EPI2ME, published configuration (given the size) | 348/384 | 5.6 hours | 16.7 CPU-hours |

Per clone, PlasValidate is exact on every clone EPI2ME gets exactly right, and on 24 more.
EPI2ME's published outputs for these reads, as released by Nanopore, reproduce 345; its current
default workflow (Flye in place of Canu) reproduces 292.
On the same reads basecalled with the faster `hac` model, PlasValidate reproduces 353 clones
and EPI2ME's published outputs 332 (27 clones only PlasValidate gets exact, 6 only EPI2ME;
McNemar p = 0.0003 over clones; counting each design once, PlasValidate is exact on more flow
cells for 16 designs and EPI2ME for 4, sign test p = 0.012), in 20.7 minutes. PlasValidate recognises `hac` reads from their headers,
polishes them with both Medaka's `hac` model and its bacterial model, and where the two differ
lets the reads decide, strand by strand. It also warns where the reads don't settle a
homopolymer's length. For the most exact sequences, basecall with `sup`.

Every sample got a sequence: the read-guided consensus was needed for one clone (barcode75, a
plasmid built from two identical 2,325 bp copies) and the Flye fallback for one run of it.

The 12 clones it did not reproduce are barcodes 02, 19 and 51 on each flow cell. On all 12 its
sequence is byte-identical to EPI2ME's and differs from the published design by a single base.
For barcodes 02 and 19 nearly every read carries the difference. We did not make or sequence
these clones, so we cannot say whether the clone or the published design is wrong; the 376 basis leaves those 8 clones out, for both
tools. barcode51 is a mixture: about 70% of its reads carry the variant and 30% the design's
base, so the design is the minority version; PlasValidate flags it (below) and counts as
missing it, leaving 372 of 376. Supplied with the design
(`--references`), it fails each of them and lists the difference with the reads behind it:
barcode02's base is carried by 99.7% of reads, barcode19's shorter run by 97% (a homopolymer,
which the report marks as a place nanopore reads can miscount), and barcode51's variant by 68%,
with 31% carrying the design's base.

The 372 include barcodes 11 and 17, which are mixtures on every flow cell: about 30-55% of
their plasmid-length reads come from a different plasmid. PlasValidate delivers the majority
plasmid, which is the design, and fails both samples as "not a single plasmid". It warns about
three samples holding a second version of the same plasmid in 28-32% of their reads, the same
on both strands and on every flow cell: barcode51 (a single-base variant), barcode69 (a 10 bp
deletion) and barcode30 (a 3 bp deletion); for 69 and 30 the delivered majority is the design.
Six other designs (barcodes 20, 21, 22, 24, 25 and 91; 18 clones) warn on some flow cells for a homopolymer length
the reads disagree on. barcode68 carries barcode69's deletion in 16-20% of its reads, just
under the line, and passes.

Times are wall-clock on one 8-core (16-thread) Xeon w3-2435 with 12 CPUs per run, nothing else
running: PlasValidate took 20.8 minutes for all 384 (three timed runs of 1,243-1,247 s, with
byte-identical output), about 16 times faster than EPI2ME with a fifth of its CPU time. On ELP
p12, a 22 kb repeat array outside the benchmark, on the same 4 CPUs, EPI2ME took 8.1
hours and delivered a sequence 302 bp short of the design as "Completed successfully";
PlasValidate took 93 minutes and delivered it exactly.
PlasValidate's polishing used the machine's GPU and EPI2ME's the CPU, and CPU-hours leave GPU
time out; on 3 hac samples, Medaka on the CPU gave the same sequence in about the same time
(8-11 s per sample either way).
EPI2ME is its published configuration (Canu, M13 primers, expected sizes) rerun on the
same machine with the same 12 CPUs on all four flow cells: 85, 86, 89 and 88 of 96, 5.6 hours
in all. Each
PlasValidate barcode is its own job, so a sample's report is ready when that sample is, not
when the run is.

## Known limits

- **Tested on** Oxford Nanopore R10.4.1 reads of plasmids grown in E. coli. R9.4.1 reads and plasmids grown in other hosts are untested.
- **Minorities have a floor.** Measured on mixtures of real sup and hac reads of three plasmids of 2.7 to 7.2 kb at 100x to 2,000x (15 runs per setting, 5 for the plasmid sharing the backbone), a minority under these shares of the molecules can pass: an unrelated second plasmid 15-20%, a second plasmid sharing the backbone 15-30%, a one-base second version 22-30%, a 10 bp deletion 30% (50% on sup at 100x), a mixed clone 22-25%, a 500 bp deletion 25-40% and a 1.3 kb insertion 20%.
- **Small plasmids.** On plasmids under about 4 kb, a deletion of about 0.6 to 1.3 kb or an insertion of about 0.8 kb carried by a minority of the molecules can be missed.
- **Below 60x** consensus depth every sample FAILs, right or wrong, and a second plasmid seen in fewer than 25 plasmid-length reads is not failed.
- **Without a design**, a clone whose reads all agree passes even if it differs from its design.
- **Repeat-rich plasmids** can gain or lose a repeat unit with only a WARN, and large tandem repeats are slow (a 22 kb one took 93 minutes on 4 CPUs); the same reads always give the same sequence and verdict.
- **Mixtures are failed, not separated**: you get the majority plasmid and the reason. The cross-check only knows the plasmids of the same run.

The full list, with the evidence for each, is in the [CHANGELOG](../CHANGELOG.md).

An older 3-subsample setting saved little time with miniasm, because the default usually stops
after 4, and reproduced fewer designs, so PlasValidate ships one configuration. Results are reproducible: on sup reads all 96 barcodes came out byte-identical across
the four flow cells (85 of 96 on hac).

To reproduce, with the dataset laid out as Oxford Nanopore publishes it (see
[scripts/benchmark/README.md](../scripts/benchmark/README.md)):

```bash
python scripts/benchmark/run_benchmark.py --data <plasmid_2025.04 root> --out <out dir>
```

`--preset thorough_legacy` and `--preset fast_legacy` reproduce the settings published before
1.0.

Sequencing data for this comparison is published by Oxford Nanopore at
<https://epi2me.nanoporetech.com/plasmid_2025.04/>. Raw reads, EPI2ME outputs and benchmark
results are not distributed with this repository.

## Related tools

| | PlasValidate | EPI2ME wf-clone-validation | Plasmidsaurus | Autocycler |
|---|---|---|---|---|
| Verdict without a reference | yes (intrinsic) | no (needs reference and thresholds) | no (delivers sequence) | n/a (assembler) |
| Reconcile | size-anchored, no operator size needed | Trycycler, automated (given the size) | single path | compacted DBG |
| Rotation | to origin, reference-free | not applicable | to origin | overlap-trim |
| Mixed-clone verdict | yes (read co-segregation, second plasmid) | no | flags only | no |
| Report | HTML, per-base support | standard | standard | none |
| Assembly | miniasm × N subsamples, adaptive, Flye fallback | Flye × 3 (or Canu) | miniasm sketch → Flye | multi-assembler consensus |

These are all good tools, and each does its own job well. What none of them offer is the whole path from a folder of reads to a
finished, shareable answer without the user assembling that path themselves. The automated
mixed-clone and structural verdict is the one analysis gap not otherwise filled.

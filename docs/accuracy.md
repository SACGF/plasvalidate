# Accuracy

Ease of use is worth nothing if the answer is wrong, so PlasValidate was scored on Oxford
Nanopore's public `plasmid_2025.04` dataset: the same 96 clones sequenced on four flow cells
(384 samples), basecalled with the `sup` (SUP) and `hac` (HAC) models, each clone with its
published design. A sample counts as exact only if the delivered sequence **is** the design:
same length, no substitution, no insertion or deletion, compared circularly so the start
position and strand don't matter. No design or expected size was given to PlasValidate, so
every verdict below comes from the reads alone; the designs were used only afterwards, to
score agreement.

**Barcodes 02 and 19 count as non-matches** on all four flow cells (8 samples per basecall
model). For these, 99.7% and 97% of the reads agree with PlasValidate's sequence, EPI2ME's
published outputs give the same sequence, and it differs from the published design at one
position. We did not make or sequence these clones, so we cannot say whether the clone or the
published design is wrong. All 384 samples are scored, and no tool matches the published
design for these 8, so every count below is the same with or without them.

PlasValidate was developed on this dataset, including its QC thresholds. The repeat-rich
plasmids from another laboratory (below) are its only external test.

## Against EPI2ME wf-clone-validation

**EPI2ME was given each clone's expected size** (the sample sheet's `approx_size`), because
that is the input it expects. **PlasValidate was given only the reads.** The two are not on
equal footing, and that is the point: to show what PlasValidate recovers without the design
information EPI2ME is given. Given the same sizes, PlasValidate delivered byte-identical
sequences, so its lead does not come from working without them.

| 384 samples, SUP | Exact to the design | Wall time, all 384 samples | CPU time |
|---|---|---|---|
| PlasValidate, from the reads alone | **372** (96.9%) | **17.6 min** | **3.3 CPU-hours** |
| EPI2ME v1.8.4, published configuration (Canu, given each size) | 346 (90.1%) | 5.3 hours | 16.3 CPU-hours |
| EPI2ME, Oxford Nanopore's published outputs (v1.7.3) | 345 (89.8%) | - | - |
| EPI2ME v1.8.4, default configuration (Flye, given each size) | 270 (70.3%) | 7.0 hours | - |
| Autocycler 0.6.3 (given each size) | 349 (90.9%) | 11.3 hours | 55.8 CPU-hours |
| PlasCAT pipeline on Unicycler 0.5.1 (given each size) | 224 (58.3%) | 2.7 hours | 12.6 CPU-hours |
| PlasCAT pipeline on Unicycler 0.4.8, the version it specifies | 0 | 2.5 hours | 10.9 CPU-hours |

Autocycler ran three samples at a time on four threads each, the fewest at which Canu, one of its
assemblers, will run. A stall rule in our run script stopped 48 assembler jobs in 43 samples; it
completed every sample from its other assemblies.
It has no polishing step and is scored as delivered.

PlasValidate was exact on every sample EPI2ME matched, and on 26 more, from 11 clones. Each
clone was seen on four flow cells, and those are not independent replicates, so the two are
compared per clone, counting the flow cells on which each matched the design: PlasValidate
matched on more flow cells than EPI2ME for 11 of the 96 clones, and EPI2ME on more for none
(two-sided sign test, P = 0.001). Against Autocycler it matched on more for 9 clones and
Autocycler for none (P = 0.004). With Flye as its first assembler, PlasValidate matched 371 of
384; the sample that changed (FBC27737 barcode89) was FAILed.

On the same reads basecalled with the faster HAC model, PlasValidate matched 353 of 384 (91.9%)
and EPI2ME's published outputs 332 (86.5%). PlasValidate alone matched 27 samples and EPI2ME
alone 6; per clone, PlasValidate matched on more flow cells for 16 clones and EPI2ME for 4
(sign test, P = 0.012). It recognises HAC reads from their headers, polishes them with both
Medaka's HAC model and its bacterial model, and where the two differ lets the reads decide,
strand by strand. That rule was chosen on half of the designs and then scored once on the other
half: all seven samples it gained over the HAC model alone are in the half it was chosen on,
and on the 200 held-out samples the two gave the same sequences. It also warns where the reads don't settle a
homopolymer's length. For the most exact sequences, basecall with SUP.

Every sample got a sequence. The read-guided consensus was needed for one clone (barcode75, a
plasmid built from two identical 2,325 bp copies), and the Flye fallback for one of its
samples.

## Verdicts

Agreement with the design and the verdict are separate outcomes:

| Basecalls | Agreement with the design | PASS | WARN | FAIL | Total |
|---|---|---|---|---|---|
| SUP | exact | 346 | 18 | 8 | 372 |
| SUP | differs | 7 | 5 | 0 | 12 |
| HAC | exact | 310 | 36 | 7 | 353 |
| HAC | differs | 4 | 26 | 1 | 31 |

The only assemblies that differed from the published design and received a PASS are barcodes
02 and 19 (7 on SUP, 4 on HAC), whose reads support the delivered sequence. No other assembly
that differed from its design received a PASS. The
counts are samples, not independent clones, and agreement with the design is not ground truth
for sample purity, so this is not a diagnostic confusion matrix.

The other 4 SUP samples that differed from the design are barcode51 on each flow cell, a mixed prep
in which about 70% of the reads carry a one-base variant and 30% the design's base.
PlasValidate delivers the majority version, as EPI2ME does (the two sequences are
byte-identical), and WARNs on all four, naming the position. Given the design (**Validate
against a design** in the portal, or `--references` on the command line), each of these
samples' Validation is DIFFERS (a FAIL before 1.3.5, when the design counted in the QC verdict),
and it lists the difference with the reads behind it: 68% of reads carry barcode51's
variant and 31% the design's base. From 1.3.4 it also delivers the other version, built from
the reads that carry it (`<alias>.second_version.fasta`): on all four it is exactly the design.
Against their designs, barcode02's base is carried by 99.7% of reads, and barcode19's shorter
run by 97% (a homopolymer, which the report marks as a place nanopore reads can miscount).

Flags also fall on assemblies that match the design, which adds review work. On SUP, 26 of the
372 (7%) were flagged: 16 for mixtures and second versions present in their reads, and 10 for
homopolymer lengths the reads disagree on (barcodes 22 and 25 on every flow cell, 91 on two).
On HAC, 43 of the 353 (12%) were flagged, 28 of them for homopolymer lengths. 1.3.3's
homopolymer rule flags fewer correct clones than 1.3.2's did (18 on SUP and 35 on HAC;
`scripts/benchmark/homopolymer/`). The match counts, verdicts and timings on this page are
1.3.5's (engine 7ef043b, the runs of 9 to 15 December 2026).

Some benchmark preparations show a second plasmid or version that a single consensus can hide.
What each sample truly holds isn't known independently, so these are examples, not a measure of
sensitivity, which was measured on controlled mixtures (`scripts/benchmark/lod/`):

- **A second plasmid.** Barcodes 11 and 17 hold a second plasmid in 31-53% of their
  plasmid-length reads on every flow cell. PlasValidate delivers the majority plasmid, which
  is the design, and FAILs both as "not a single plasmid". The run cross-check identifies
  matching samples: barcode17's additional plasmid matches barcode24's (30-33% of its
  plasmid-length reads), and barcode11's match barcode21's (31-33%) and barcode09's (17-19%).
  A match shows that another sample of the run holds the same plasmid, not where it came from.
- **A second version.** Barcodes 30 and 69 WARN for a 3 bp and a 10 bp deletion in 28-30% of
  their reads, the same on both strands and on every flow cell; the delivered majority is the
  design. barcode68 carries barcode69's deletion in 16-20% of its reads, just under the line,
  and passes.

Across the 384 SUP samples, a median of 6% of the reads checked barely aligned to the plasmid
(range 1-50%), and a median of 1.4% were E. coli (0-20%). Neither changes the verdict.

## Speed

Times are wall-clock on one workstation (an 8-core, 16-thread Xeon w3-2435) with nothing else
running, each tool on the same 12 CPU threads. PlasValidate took 17.6 minutes and 3.3 CPU-hours
for all 384 SUP samples (the mean of three timed runs, 1,053 to 1,057 s, with byte-identical
output). Each flow cell started from an empty annotation cache, so every sample was annotated
afresh, and the times include the step the portal runs as each sample finishes: export, the
kept read support and the self-contained HTML report (about 1 s per flow cell). EPI2ME, v1.8.4
in Oxford Nanopore's published configuration (Canu, M13 primers, expected sizes), rerun once on
all four flow cells, took 5.3 hours and 16.3 CPU-hours: about 18 times longer, with about five
times the CPU. It matched 86, 87, 84 and 89 of each flow cell's 96.

PlasValidate's polishing used the workstation's GPU, and EPI2ME ran without one, so
PlasValidate's CPU-hours leave GPU time out. Without the GPU, PlasValidate took 17.8 minutes
for the 384 (one run, the same settings), about 18 times faster than EPI2ME, and every sequence
and verdict was the same as with it.

Each PlasValidate barcode is its own job, so a sample's report is ready when that sample is,
not when the run is. On 12 CPU threads, one flow cell of 96 SUP samples gave its first report
in about 34 seconds, a sample took a median of 29 seconds (11-99 s), and all 96 were done in
4.2 minutes (each sample annotated afresh).

## Other data

- **Internal hold-out.** On 200 HAC samples from the half of the designs held out from
  choosing the HAC polishing rule, 193 matched the design, and all seven that differed WARNed
  for homopolymer lengths. This tests the HAC polishing rule only: the rest of the engine was
  shaped by the whole benchmark.
- **Repeat-rich plasmids from another laboratory.** Of eight elastin-like polypeptide (ELP)
  plasmids of 4.5 to 22 kb (BioProject PRJNA1372713), six matched the design, including p07 and
  p12, 22,256 bp of which 82% is repeat. All eight WARN because their reads name no basecaller
  model, so Medaka used its default model. p11, mostly another sample's plasmid, FAILs as a
  mixture at 5x depth. p10 delivered one 240 bp repeat unit more than its design and WARNs:
  none of the 50 reads across the array carries the delivered 33 copies, and 60% carry the
  design's 32. p07's subsample assemblies came out at two lengths that fit the read-length peak
  equally well, and the reads choose the design's (1.3.4; 1.3.3 kept the longer, delivered a
  sequence one 46 bp repeat unit longer than the design, which none of the 280 reads spanning
  the array carries, and FAILed it).
- **A run can complete and still not match the design.** On p12, on 4 CPU threads each (the
  fewest Canu accepts; PlasValidate can run on one), EPI2ME in its published configuration took
  6.4 hours and delivered 20,332 bp, 1,924 bp short of the design (eight 240 bp repeat units
  missing, two small deletions and two substitutions), under the status "Completed
  successfully". PlasValidate delivered the design exactly on 4 threads, in 55 min, and on one,
  in 2 h 47 min. Autocycler returned an empty consensus, and the PlasCAT pipeline, which caps
  reads at 20 kb, no assembly.
- **Lower depth.** At 100x, 360 of 384 sequences were exact and none that differed from the
  design passed. At 50x and 30x (367 and 365 exact) every sample FAILed on depth.
- **Reproducibility.** The three timed runs gave byte-identical sequences for all 384 samples.
  Across the four flow cells, each of the 96 clones came out byte-identical on SUP reads (85 of
  96 on HAC).

## Known limits

- **One benchmark.** It is one dataset of four flow cells of the same 96 clones, so its
  samples are replicates, not independent clones, and the QC thresholds were set on it. We did
  not make or sequence these clones.
- **Tested on** Oxford Nanopore R10.4.1 reads of plasmids grown in E. coli. R9.4.1 reads and
  plasmids grown in other hosts are untested.
- **Size.** Tested on plasmids up to 22 kb (p12, 22,256 bp); a larger sample WARNs (above 30 kb before 1.3.5), since
  every check leans on reads that span the whole plasmid, and those are fewer on a large one.
- **Without a design**, a sample whose reads all agree passes even if its sequence differs
  from the published design, as barcode02 does. Only supplying the design reports the
  difference.
- **Minorities have a floor.** A second plasmid in fewer than about 15-30% of the molecules,
  or a second version of this plasmid in fewer than about 15-50%, may not be detected; a
  single-base difference needs about 22-30% (measured on mixtures of real nanopore reads at
  100x to 2,000x). Measured on 1.3.5 in 5,130 runs on
  mixtures of real SUP and HAC reads of three plasmids of 2.7 to 7.2 kb (15 runs per setting,
  5 for the plasmid sharing the backbone), a minority under these shares of the molecules can
  pass: an unrelated second plasmid 15-20%, a second plasmid sharing the backbone 15-30%, a
  one-base second version 22-30%, a 10 bp deletion 30% (50% on SUP at 100x), a mixed clone
  5-10% from 500x and 22% at 100x (the minority-clone WARN: 59 of 60 runs at 5% from 500x,
  6 of 60 at 2%, no clean control flagged), a 500 bp deletion 20-30% and a 1.3 kb insertion
  15-20%. Most are WARNs: the FAIL alone starts higher (the table below). A second version near
  20% of the reads sits on the line, as barcode68 shows.
- **Small plasmids.** On plasmids under about 4 kb, a deletion of about 0.6 to 1.3 kb or an
  insertion of about 0.8 kb carried by a minority of the molecules can be missed.
- **HAC homopolymers.** On HAC reads, homopolymer lengths are flagged, not corrected, and a
  one-base HAC error in a homopolymer is not always flagged at its own run.
- **Repeat copy number** can be missed when too few reads span the whole repeat structure, as
  with p10 above.
- **Below 60x** consensus depth every sample FAILs, most of them correct, and a second plasmid
  seen in fewer than 25 plasmid-length reads is not judged. Below about 120x of plasmid-length
  reads every sample WARNs for low read diversity, as the 60x replicate assemblies must reuse
  reads, so aim for at least 120x.
- **Mixtures are failed, and both plasmids delivered**: you get the majority plasmid and the
  reason. Over the 10% line the reads the majority plasmid leaves are assembled too, and the
  reason says what they make and which of the run's plasmids (or, with `--references`, which
  design) it matches. A second version of the plasmid is built from the reads that carry it
  (1.3.4). Each comes as its own file beside the deliverables; neither changes the verdict. The
  cross-check only knows the plasmids of the same run.
- **Linearisation** (1.3.4, information only) is measured only while the cut plasmid still
  assembles across its site: on reads cut in silico the assembly broke there from about 90% cut
  on the rapid kit and 99% on the ligation kit, and no share was given. Not yet validated on
  laboratory mixes of cut and uncut plasmid.
- **Large tandem repeats are slow.** p12 took 55 min on 4 CPU threads and 2 h 47 min on one,
  within the server's 4-hour limit per sample. The same reads always give the same sequence
  and verdict.

Limits of detection (LoD95: the lowest share of the molecules flagged in 15 of 15 runs there
and at every higher share), the range over SUP and HAC reads at 100x, 500x and 2,000x. 995edd2
is the first engine measured (4,410 runs). 1.3.5 is the same runs, on the same reads, with 720
more for a mixed clone and a one-base change at 0.5-5%: the 5,130 runs the paper reports. 1.3.0
gave the same limits as 1.3.5 in every row. ">50%" means not at every share up to 50%.

| Minority | 995edd2, WARN or FAIL | 1.3.5, WARN or FAIL | 1.3.5, FAIL |
|---|---|---|---|
| Second plasmid, unrelated | 15-20% | 15-20% | 15-30% |
| Second plasmid sharing 74% (backbone) | 15-30% | 15-30% | 20-30% |
| One-base second version | 22-30% | 22-30% | >50% |
| 10 bp deletion | 30-50% | 30-50% | >50% |
| Mixed clone (three changes together) | 22-25% | 5-22% | >50% |
| 500 bp deletion | 25-40% | 20-30% | 30-40% |
| 1.3 kb insertion | 20% | 15-20% | 20-30% |

Every cell, the false flags in the clean controls and the runs through the command line are in
[scripts/benchmark/lod/tables/7ef043b/LOD.md](../scripts/benchmark/lod/tables/7ef043b/LOD.md).

The full list, with the evidence for each, is in the [CHANGELOG](../CHANGELOG.md).

PlasValidate ships one configuration: an older 3-subsample setting saved little time with
miniasm, because the default usually stops after 4, and matched the design less often.

## Reproducing the benchmark

With the dataset laid out as Oxford Nanopore publishes it (see
[scripts/benchmark/README.md](../scripts/benchmark/README.md)):

```bash
python scripts/benchmark/run_benchmark.py --data <plasmid_2025.04 root> --out <out dir>
python scripts/benchmark/run_benchmark.py --data <plasmid_2025.04 root> --out <out dir> --basecalls hac
```

The scripts score all 384 samples. Barcodes 02 and 19 count as non-matches for every tool;
leaving them out (the 376 basis of earlier versions of this page) changes no count. `--preset thorough_legacy` and
`--preset fast_legacy` reproduce the settings published before 1.0.

Sequencing data for this comparison is published by Oxford Nanopore at
<https://epi2me.nanoporetech.com/plasmid_2025.04/>. Raw reads, EPI2ME outputs and benchmark
results are not distributed with this repository.

The limits of detection are reproduced from the repository too
([scripts/benchmark/lod/](../scripts/benchmark/lod/README.md)): each engine's results are
committed, and the scorer gives the tables above from them exactly.

## Changing a threshold

The thresholds behind the verdicts and the limits above are listed, with their values, in
[scripts/benchmark/lod/thresholds.tsv](../scripts/benchmark/lod/thresholds.tsv), and a test
checks the code against it. A change to any of them needs, in one commit:

1. **A hold-out.** Tune on part of the data and test once on the rest: on two clones and test
   on the third, on seeds 0-4 and test on 5-9, or on two flow cells and test on the other two.
   Then the full-depth 384, with every verdict that changed listed.
2. **A CHANGELOG entry** with the reason and the numbers.
3. **Its row in `thresholds.tsv`** changed, naming that release.

## Related tools

What each tool asks of the user, and what it assesses automatically:

| Tool | Needs the design? | Needs a size? | Interface | Automated assessment | Mixtures or contamination |
|---|---|---|---|---|---|
| OnRamp (Mumm et al., Genome Res 2023) | yes | no | web app | score against the design | not in the consensus; the user views the reads |
| Edinburgh Genome Foundry pipeline (Vegh et al., ACS Synth Biol 2024) | yes | no | command line (Nextflow) | pass, warning, fail or low coverage, against the design | listed as future work |
| SAVEMONEY (Uematsu and Baskin, eLife 2025)<sup>a</sup> | yes (plasmid maps) | no | Google Colab | none | separates barcode-free pools, against the maps |
| Brown et al. (BMC Bioinformatics 2023) | yes | no | command line (Snakemake, GPU cluster) | none | a contamination metric for the user to check |
| EPI2ME wf-clone-validation (v1.8.4)<sup>b</sup> | no (optional, for comparison) | no (7 kb default) | command line or desktop app | assembly success or failure; a tick or cross only when a design is given | "no way of reporting contaminants" (its README) |
| PlasCAT (Peccoud et al., Bioinformatics 2024) | no | no (5 kb default) | cloud web app | none; quality judged by the user | none |
| Circuit-seq (Emiliani et al., ACS Synth Biol 2022)<sup>a</sup> | no | no | command line (Nextflow) | none | contamination level estimated; no threshold |
| R2C2 with Chopper (Schimke and Vollmers, PLoS One 2026)<sup>a</sup> | no | no | command line (GPU, Linux) | none | none |
| **PlasValidate** | **no** (optional) | **no** | **web** | **PASS, WARN or FAIL with the reason, each measured value beside its threshold** | **FAIL above 10% of plasmid-length reads from a second plasmid; deletions and insertions in part of the molecules flagged; both versions delivered** |

<sup>a</sup> Needs its own library preparation: SAVEMONEY planned barcode-free pools of known
plasmids, Circuit-seq its own tagmentation barcodes, and R2C2 with Chopper rolling-circle
reads. The other tools take a standard barcoded Nanopore run.

<sup>b</sup> From the wf-clone-validation README at the revision benchmarked.

Each of these tools does its own job well. PlasValidate's aim is the whole path from a folder
of reads to an explained verdict for every sample, in a browser, without a design or an
expected size.

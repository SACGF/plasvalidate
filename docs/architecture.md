# Architecture and pipeline

Two cooperating Python packages:

- **`validation_engine`** is the analysis pipeline. Its own methods decide the answer:
  size prediction from the read lengths, size-anchored reconciliation of independent
  assemblies, read-anchored refinement at repeats and seams, the whole-sample checks (a second
  plasmid, a mixed clone, a deletion or insertion in part of the molecules) and the QC
  verdict. Established tools (miniasm, Flye, Medaka, pLannotate, minimap2) do the steps the
  field has already solved, run as subprocesses or libraries.
- **`plasvalidate`** is the web portal that runs the engine as a multi-user service:
  uploads, a job queue, a live console, per-user results, share links and report delivery.
  Its module map is in [plasvalidate/README.md](../plasvalidate/README.md).

**Stack.** FastAPI, Jinja templates, SQLAlchemy and Redis with RQ for the job queue.
Pipeline tools are installed from bioconda: miniasm and minipolish (with racon), Flye,
Medaka, pLannotate and minimap2 (via `mappy`).

## Pipeline

Each barcode is its own job, so each sample's report is ready as soon as its own analysis
ends. It runs in an isolated folder (`barcodes/<barcode>/`), and its results are then
published into the run's top-level folders:

```
01_concat → 02_filter (host, optional) → 03_trim → 04_predict (size from read lengths)
  → 05_subsample → 06_assemble (miniasm, Flye fallback) → 07_deconcat
  → 08_reconcile (size-anchored) → 08b_refine (read-anchored consensus) → 09_polish (Medaka)
  → 10_reorient (to the origin of replication, or to the design: 10a_reference holds the
    design each barcode is checked against, the closest of several with --reference-match closest)
  → 10b_polish (a second Medaka pass, only with --repolish)
  → 11_annotate (pLannotate) → 12_variants (comparison with the design, only with --references)
  → 12b_inserts (each primer pair's insert, only with --primers)
  → 13_support (per-base pileup) → 14_heterogeneity (mixed-clone and second-plasmid checks)
  → 15_structural (deletions and insertions in part of the molecules, circularity)
  → 16_second (a sample over the 10% second-plasmid line: the reads left over, assembled;
    a sample holding a second version: that version, built from the reads that carry it)
```

Reads are sampled by a hash of their identifier, not by file order, so the same reads give
the same answer in any order. Stages worth knowing about:

- **Adaptive subsampling** (`adaptive.py`) draws the full candidate pool up front, then
  assembles lazily, best batch first, stopping as soon as one length cluster wins a
  majority *and* matches the size evidence. Assembly dominates runtime, so the common case
  does the least work.
- **Size-anchored reconcile** (`steps/reconcile.py`) clusters replicate assemblies and
  ranks them against the size anchors, discarding fragments and collapsed multimers.
  Mis-assemblies mostly err short, so closeness to the read-length prediction outranks a raw
  vote count, and between two clusters equally close the longer wins; when that passes over a
  cluster with more members, the reads decide (`read_vote`, 1.3.4). With no anchors it falls
  back to the best-supported cluster, which is what lets it work without an expected size.
- **Read-anchored refine** (`steps/refine.py`) realigns a subsample of the reads to the
  draft, whole-plasmid reads first, in a fixed random order (a hash of the read ID), about
  600x from each strand by default (`refine_strand_x`). Each position, including insertions
  and deletions, takes the majority call, so the consensus can grow or shrink to what the
  reads support before Medaka runs.
- **Polishing the reads can overrule** (`steps/polish.py`). Medaka polishes with its
  bacterial methylation model by default. Where Medaka substitutes a base and at least 90% of
  20 or more reads support the base it replaced, the reads win. `hac` reads are polished with both Medaka's `hac` model
  and its bacterial model, and where the two differ the reads decide, strand by strand.
- **Mixed-clone detection** (`steps/heterogeneity.py`) finds variable positions, then tests
  whether the same reads carry the alternate base across many of them. Random basecalling
  error scatters; a genuine second version travels together on the same reads, and the sample
  fails. A position counts only when both strands carry the alternate, so a methylation
  miscall that reads of one strand make at every motif is not taken for a second clone. It
  also places every plasmid-length read on the delivered sequence: reads it does not explain
  but that overlap one another are a second plasmid, and above 10% of those reads the sample
  fails. A second version at only one or two positions, which this test can't see, is flagged
  from the base-support pileup (`split_sites.py`), when both strands carry it at about the
  same share (a read error is often far commoner on one). Where more than half the reads disagree
  with the delivered sequence, the reads do not support the sequence there, and the sample
  fails.
- **Cross-check** (`crosscheck.py`) runs once every barcode of a run has finished. Each
  sample's unexplained plasmid-length reads are matched against every other sample's
  delivered plasmid. A matching sample is named (**MIX**) when its plasmid makes up 2% or more
  of the plasmid-length reads, from at least three reads, and above the run's background (three
  times the median share across the run; a run of fewer than five samples has no background,
  so nothing is named). A match shows that another sample of the run holds the same plasmid,
  not where the contamination came from. Samples that delivered the same plasmid, at most 0.1%
  different, are labelled **SAME**. Both are labels: they change no verdict, a MIX can appear
  below the 10% FAIL, and a FAIL need not match any sample. They are written to
  `run_crosscheck.tsv` and `run_same_plasmid.tsv`, the `second_plasmid_source` and
  `same_plasmid_as` QC columns, and the portal's run page; `--no-crosscheck` turns them off.
  A second plasmid assembled in `16_second` is matched to every delivered plasmid here too
  (`run_second_plasmid.tsv`). A blank well (the sheet's `type` column; `steps/control.py`) stops
  after trim: its reads of 1 kb or more are kept in `14_heterogeneity`, matched here like a
  sample's unexplained reads, left out of the bleed level, and judged by
  `crosscheck.control_verdict` against the run's median plasmid-length reads.
  The same pass splits the non-plasmid reads into E. coli (the bundled K-12 genome) and
  other DNA, for information only; `--no-ecoli-split` turns that off.
- **Two built-in configurations.** Default, the engine's own values: up to 12 subsamples per
  barcode, assembled once a barcode has 24x of plasmid-length reads. An A/B of every setting
  found nothing that beat it at full depth. Fast (1.3.1, `validation_engine.config.PRESETS`,
  `--preset fast`) trades some accuracy for speed: 3 subsamples first, about half the reads
  for refine and the read checks, pLannotate's fast mode, and no minority-clone test or
  second-plasmid assembly. It keeps every check that decides whether the sequence is right and
  the mixed-clone FAIL. The checks it skips are recorded (`qc_config.json`'s `not_run`) and
  shown as "not run (Fast)" in the report, `qc_summary.tsv` and the run page; they are never
  verdict reasons. The portal keeps Fast as a row owned by no one (`configuration.builtin`)
  so samples can point at it, and always runs it with the engine's values.
- **Fallbacks** fire only when miniasm's replicates fail or conflict with the size the reads
  show: Flye assembles a fresh draw, and if that fails too, a read-guided abPOA consensus is
  built from full-length reads (`steps/read_consensus.py`). The read-guided consensus also
  runs when most replicates collapse a long repeat to one copy, or when no two replicates
  agree on a length (1.3.4). Both are re-checked against the size anchor.
- **Annotation cache** (`annotate_cache.py`). The same sequence gives the same annotation, so a
  plasmid already annotated by the same pLannotate, databases and options is copied from a
  cache instead of annotated again (6-9 s a barcode). The key is the sequence's bases (not the
  barcode or FASTA header, so the same plasmid on another barcode or flow cell is a hit), the
  pLannotate install and databases, and its options. On the command line the cache is
  `~/.cache/plasvalidate/plannotate`, capped at 2 GB with the least recently used entries going
  first; `--no-annotate-cache` turns it off and `--annotate-cache-dir` / `--annotate-cache-gb`
  move and size it. `annotation_summary.tsv` says where each annotation came from: `source`
  is `cache` when the cache held it before the run began, and `plannotate` when pLannotate
  made it in this run, for that sample or an identical one whose entry it then took. So two
  identical samples read the same whichever ran first, and a run's file is the same between
  runs that start from the same cache (from 1.3.2; before, the one that ran second read `cache`).
- **Provenance** (`pipeline._write_provenance`, 1.3.1). Each barcode's subtree holds
  `provenance.json`, written as the barcode starts (so an errored sample has it too), and
  export delivers it as `<alias>.provenance.json`. Schema 1:

  | Key | What |
  |---|---|
  | `schema_version` | 1. Adding a key keeps it; renaming or removing one moves it to 2. A file without it was written before 1.3.1 and is delivered as it is |
  | `plasvalidate` | the version of the code that ran |
  | `barcode` | the barcode |
  | `python` | the Python version |
  | `tools` | `{tool: version}` for the tools this machine has (minimap2, Medaka, pLannotate, ...) |
  | `intermediates` | `plain` or `gzip`: what `compress` came to |
  | `disk_used_pct` | how full the subtree's filesystem was at the start |
  | `config` | the primary and fallback assemblers (the report labels the assembly from them) |
  | `settings` | every pipeline setting as given, except `annotate_cache_dir`, `annotate_cache_scope` (an owner) and `medaka_cmd`; a model file by its name only. So a file downloaded through a share link names no server path or account |
- **Read-support quality** (`support_quality.py`, 1.3.1). A per-base quality for the delivered
  sequence from PlasValidate's own pileup on it (`13_support/<bc>.base_support.tsv`), written
  as `<alias>.final.fastq` and given as a mean in the report. At each base, with `d` the depth
  (reads with A, C, G, T or a deletion there), `s` the reads with the delivered base and `x` the
  reads with extra bases after it: `e = (d - s) + x`, `p = min(1, (e + 1) / (d + 2))`,
  `Q = clamp(round(-10 log10 p), 0, 60)`, and Q0 where there are no reads or the base isn't A,
  C, G or T. The +1 and +2 cap Q at `10 log10(d + 2)`: Q13 at 20 reads and Q33 at the 2,000x the
  pileup samples to; with `--support-max-depth 0` (every read) the ceiling rises with the
  depth. The mean is taken over error probabilities, as for the reads. It is not Medaka's
  quality, so it can't be compared number for number with EPI2ME's mean quality. The FASTQ is
  written only when the track is of the delivered bases and the support step used reads.
- **Kept read alignments** (`read_alignments.py`, #7). The support pileup also writes where
  each read it used aligned to the delivered sequence (start on the doubled sequence, strand,
  CIGAR; no bases) as `13_support/<bc>.read_alignments.tsv.gz`, about 0.1 MB a sample at the
  2,000x the pileup samples to (with `--support-max-depth 0`, the first 2,000x of reads). The
  portal keeps it in the deliverables' `support/`, so it counts in the owner's disk use and
  goes with the run's results. A design given after the run (the portal's Validate, the
  command line's `validate`) and Compare measure an insertion or deletion from it by the
  run's own rule: its length in each read between the bases either side of all of the
  stretch it could sit at (`reference_support.indel_spans`), so the share is the one the
  same design given with the run reports. A sample run before it was kept has none: its
  insertions and deletions outside a measured run show no share.
- **Origin rotation** (`steps/reorient.py`) starts each plasmid at its highest-ranked origin
  of replication on the forward strand, found with pLannotate, or in a fixed sequence-based
  frame when no origin is recognised. With `--references` it rotates to the design instead:
  `reference_match.py` picks it first (the one named for the barcode, or the closest of a
  set: fewest differences, whole designs before inserts) and writes it to `10a_reference/`, so
  reorient and variants use the same one. `reference_validation.run_summary` gives a sample's
  check against it (design, identity, differences, verdict) to the report, the portal's run
  page and the command line alike.

## The verdict

Each sample gets PASS, WARN or FAIL, and every report shows each measured value beside its
threshold. The checks look at the whole sample, not the assembly subsamples: each takes reads
from across the whole read file, in the hash order above, up to a fixed depth (200x for
deletions and insertions, 300x for a second plasmid or a mixed clone, 2,000x for per-base
support).

| Check | FAIL | WARN |
|---|---|---|
| Second plasmid | more than 10% of the plasmid-length reads, clearly (the low end of the share's 95% interval is above 10%) | more than 10%, but not clearly (from 25 plasmid-length reads; under 25 it is not judged) |
| Mixed clone | 3 or more positions whose alternate bases travel together on the same reads | |
| Minority clone | | the exact co-segregation test (`steps/coseg.py`): p of 0.001 or less, 2 or more sites, 3% or more of the molecules |
| Second version | | one position (outside a homopolymer or a Dam or Dcm site) where 20% or more of the reads carry another base |
| Deletion or insertion in part of the molecules | carried by 20% or more of the reads that could show it, 10 or more, with each strand carrying a fifth | from 15% |
| Reads disagree with the sequence | more than half the reads | |
| Homopolymer of 4 or more, alone or with two bases either side | | a longer length has at least 0.7 times the reads of the delivered one, or a shorter length 0.9 times |
| Repeat artefact (copies within 5 bases or 0.1%) | a concatemer, or copies no full-length read confirms | at least 5 reads run across the whole molecule and agree with it |
| Depth | below 60x consensus depth (the target coverage) | |

Further checks cover circularity, the share of consensus positions the reads agree with, the
delivered length against the size the reads show, and, with an expected size, a size window.
A design, given as FASTA or GenBank, is compared with the finished plasmid circularly and is
never used to build it. From 1.3.5 the comparison is the sample's Validation
(`reference_validation.validation`), apart from the QC verdict: MATCH, DIFFERS for any difference
the reads back (each listed with the feature it falls in), PARTIAL, NO MATCH or NOT COMPARED. A long
run's length the reads don't settle (a run of 8 or more of one base where at least 15% of the reads
show the design's length) and a change of a few bases where reads often go wrong that fewer than
90% of the reads carry are noted on a MATCH, not counted.
Without a design, the verdict comes from the reads alone, so a PASS means the reads support
the sequence, not that it is the intended design. The thresholds that can be changed, and
their ranges, are in [Pipeline settings](pipeline-settings.md).

## External tools

Driven as subprocesses: **miniasm** and **minipolish** (assembly), **Flye** (fallback
assembly), **Medaka** (polishing) and **pLannotate** (annotation, and the origin each plasmid
starts at). **minimap2** (through `mappy`) and **abPOA** (through `pyabpoa`) are used as
libraries. Gzipped read files are read and written through **ISA-L** (`python-isal`, about
2.5 times faster than Python's own gzip); without it the pipeline falls back to Python's gzip
and gives the same results. Each tool's licence is in
[THIRD-PARTY-NOTICES.md](../THIRD-PARTY-NOTICES.md).

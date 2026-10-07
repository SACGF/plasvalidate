# Architecture and pipeline

Two cooperating Python packages:

- **`validation_engine`** is the analysis pipeline. Its own methods decide the answer:
  size prediction from the read lengths, size-anchored reconciliation of independent
  assemblies, read-anchored refinement at repeats and seams, the mixed-clone test on
  co-segregating reads, and the QC verdict. Established tools (miniasm, Flye, Medaka,
  pLannotate, minimap2) do the steps the field has already solved, run as subprocesses.
- **`plasvalidate`** is the web portal that runs the engine as a multi-user service:
  uploads, a job queue, a live console, per-user results and report delivery.

**Stack.** FastAPI, Jinja templates, SQLAlchemy and Redis with RQ for the job queue.
Pipeline tools are installed from bioconda: miniasm and minipolish, Flye, Medaka, pLannotate
and minimap2 (via `mappy`).

## Pipeline

Each barcode is processed in an isolated stage subtree, then published into the canonical
run layout:

```
01_concat → 02_filter (host, optional) → 03_trim → 04_predict (size from read lengths)
  → 05_subsample → 06_assemble (miniasm, Flye fallback) → 07_deconcat
  → 08_reconcile (size-anchored) → 08b_refine (read-anchored consensus) → 09_polish (Medaka)
  → 10_reorient (to the origin of replication)
  → 10b_polish (a second Medaka pass, only with --repolish)
  → 11_annotate (pLannotate) → 12_variants (optional, requires --references)
  → 13_support (per-base pileup) → 14_heterogeneity (mixed-clone and second-plasmid verdict)
  → 15_structural (structural-variant verdict, circularity)
```

Stages worth knowing about:

- **Adaptive subsampling** (`adaptive.py`) draws the full candidate pool up front, then
  assembles lazily, best batch first, stopping as soon as one length cluster wins a
  majority *and* matches the size evidence. Assembly dominates runtime, so the common case
  performs the minimum work.
- **Size-anchored reconcile** (`steps/reconcile.py`) clusters replicate assemblies and
  ranks them against the size anchors, discarding fragments and collapsed multimers.
  Mis-assemblies err short, so proximity to the read-length prediction outranks raw vote
  count. With no anchors available it falls back to the best-supported cluster, which is
  what makes a size-free verdict possible.
- **Read-anchored refine** (`steps/refine.py`) realigns a subsample of the reads to the
  draft, whole-plasmid reads first, in a fixed random order (a hash of the read ID), about
  600x from each strand by default (`refine_strand_x`), and majority-calls with indels, allowing the consensus to grow or
  shrink to what the reads support before Medaka runs.
- **Mixed-clone detection** (`steps/heterogeneity.py`) identifies variable positions, then
  tests whether the same reads carry the alternate base across many of them. Random
  basecalling error scatters; a genuine second version co-segregates, and the sample fails. A
  position counts only when both strands carry the alternate, so a methylation miscall that
  reads of one strand make at every motif is not taken for a second clone. It
  also places every plasmid-length read on the delivered sequence: reads it does not explain
  but that overlap one another are a second plasmid, and above 10% of those reads the sample
  fails. A second version at only one or two positions, which this test can't see, is flagged
  from the base-support pileup (`split_sites.py`). Where more than half the reads disagree with
  the delivered sequence instead, the sequence is likely wrong there, and the sample fails.
- **Cross-check** (`crosscheck.py`) runs once every barcode of a run has finished: each
  sample's unexplained plasmid-length reads are matched against every delivered plasmid in the
  run, and a sample holding 2% or more of another sample's plasmid is named as a mix
  (`run_crosscheck.tsv`, the `second_plasmid_source` QC column, and the portal's run page).
  Labels only; `--no-crosscheck` turns it off. The same pass splits the non-plasmid reads into
  E. coli (the bundled K-12 genome) and other DNA; `--no-ecoli-split` turns that off.
- **One configuration.** PlasValidate ships a single default, called Default in the portal: up
  to 12 subsamples per barcode, assembled once a barcode has 24x of plasmid-length reads. An
  A/B of every setting found nothing worth a second preset: at full depth nothing beat the
  defaults, and more subsamples or more coverage bought no accuracy: with miniasm the default
  usually stops after 4 subsamples anyway, and on the benchmark capping it at 3 took as long
  and reproduced four fewer clones.
- **Fallbacks** fire only when miniasm's replicates fail or conflict with the size the reads
  show: Flye assembles a fresh draw, and if that fails too, a read-guided abPOA consensus is
  built from full-length reads (`steps/read_consensus.py`). The read-guided consensus also
  runs when most replicates collapse a long repeat to one copy. Both are re-checked against
  the size anchor.
- **Annotation cache** (`annotate_cache.py`). The same sequence gives the same annotation, so a
  plasmid already annotated by the same pLannotate, databases and options is copied from a cache
  instead of annotated again (6-9 s a barcode). The key is the sequence's bases (not the
  barcode or FASTA header, so the same plasmid on another barcode or flow cell is a hit), the
  pLannotate install and databases, and its options. On the command line the cache is
  `~/.cache/plasvalidate/plannotate`, capped at 2 GB with the least recently used entries going
  first; `--no-annotate-cache` turns it off and `--annotate-cache-dir` / `--annotate-cache-gb`
  move and size it. `annotation_summary.tsv` says where each annotation came from.
- **Origin rotation** (`steps/reorient.py`) starts each plasmid at its highest-ranked origin
  of replication on the forward strand, found with pLannotate, or in a fixed sequence-based
  frame when no origin is recognised. With `--references` it rotates to the reference instead.

External tools driven as subprocesses: **miniasm** and **minipolish** (assembly), **Flye**
(fallback assembly), **Medaka** (polishing) and **pLannotate** (annotation, and the origin
each plasmid starts at). **minimap2** (through `mappy`) and **abPOA** (through `pyabpoa`) are
used as libraries. Gzipped read files are read and written through **ISA-L** (`python-isal`,
about 2.5 times faster than Python's own gzip); without it the pipeline falls back to Python's
gzip and gives the same results.

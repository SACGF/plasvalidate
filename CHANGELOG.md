# Changelog

## 1.0.0

The first release. Everything below is measured on the public `plasmid_2025.04` dataset
(4 sup flow cells, 96 barcodes each, 384 clones) unless stated otherwise. "Correct" means the
assembly reproduces the design sequence exactly: same length, no substitutions, no indels, no
missing or extra bases, judged circularly so rotation and strand don't matter.

### Accuracy

**A scoring bug hid real errors.** The benchmark scorer counted only bases that our assembly
had and the design didn't, never the other way round, so an assembly *missing* design bases
scored as a perfect match. The same comparison backs the portal's reference validation, which
therefore told users a truncated clone matched their design "base for base". Both now count
missing sequence as the deletion it is.

With that fixed, three real defects surfaced and were fixed:

- **The polish seam trim cut real bases.** Any exact start/end match down to 1 bp was treated
  as circular redundancy and removed, but a clean circle repeats its first and last few bases
  by chance about a third of the time. It now requires 20 bp, the same floor the assembly
  reconciler already used. Over 761 benchmark consensuses this turned 213 truncated sequences
  into exact ones, and none the other way.
- **Refine could not restore a block the reads clearly carried.** It only inserted a segment
  when 60% of reads carried the *identical* string; nanopore errors make every copy of a long
  insertion different, so blocks of 100-270 bp that Flye dropped at a contig junction stayed
  missing (barcode23: 586 of 729 reads carried a ~250 bp insertion, as 290 distinct strings).
  Long insertions now go through an abPOA consensus of the reads' own segments.
- **Medaka could overrule the reads.** At two clones it substituted a base against >99% read
  support (1,912 of 1,930 reads), and both were wrong. A Medaka *substitution* is now reverted
  when the reads behind it were >=90% at >=20x. Across 384 barcodes Medaka makes 6
  substitutions, so this fires twice; its indel corrections are untouched.

- **The read-guided consensus built its draft from chimeras.** It took the 60 longest reads
  in a 0.85-1.5x window, which on a clone with a long read tail are the chimeras at the top of
  that window, not the molecule. On barcode75 (4,690 bp) that gave 5,979-6,601 bp drafts on all
  four flow cells, and it is where two of Flye's four wrong barcode75 answers (6,008 and
  7,700 bp) came from. It now takes the reads nearest the full-length peak, and the draft
  refines to the exact design on all four.
- **A doubled repeat collapse no longer passes as the molecule.** When most replicates collapse
  a long repeat to one copy (their length is 1/2, 1/3 or 1/4 of the size the reads show), an
  on-size replicate is usually that copy doubled, with every repeat junction the same sequence,
  which nothing downstream can undo. The read-guided consensus now runs in that case too and
  is preferred when it is on size. Across the benchmark the signal fires on barcode75 alone,
  for both assemblers.
- **Medaka misplaced reads on a long repeat.** It aligns reads to the draft as a linear
  sequence, so a read that starts part-way round the circle can only align in two pieces. On
  barcode75, built from two identical 2,325 bp copies, the aligner instead took one longer
  alignment shifted by a whole copy, which put about half of each junction's reads on the
  other junction. Every clone Medaka made worse in either benchmark was barcode75, including
  two where refine had already produced the exact design. Reads that run across the origin
  are now cut there first, placed on the doubled draft as refine places them. barcode75 is
  now exact after Medaka on all four flow cells, and the six clones Medaka usually fixes
  (barcodes 20, 22, 24, 25, 90, 91) stay exact on all four.
- **A plasmid with a long direct repeat was failed as a concatemer.** The tandem check calls
  any sequence of near-identical halves a self-ligated dimer and names the half as the true
  size, and the portal then re-ran the sample at that size and ranked it first. barcode75's
  exact design is such a sequence, while its reads peak at the full 4,690 bp. The check now
  defers to the reads: a concatemer is one whose full-length read peak sits at the unit.
- **A read-guided draft is called circular when its reads wrap the circle.** Its ends overlap
  by only a few bases, because the reads were rotated to one frame first, so the 20 bp seam
  test never fired and barcode75 WARNed "not circularised" with the exact sequence. Full-length
  reads of a circular plasmid start anywhere round it, while a linear molecule's reads all
  start at one end, so the draft is now circular when most of its reads needed rotating.
  barcode75 now PASSes, exact, on all four flow cells.

Two further recoveries:

- **Fragment-heavy libraries are no longer skipped.** When short junk outnumbers the plasmid's
  own reads, the size prediction collapsed below the 1 kb gate and the barcode produced
  nothing. The size peak is now re-picked by sequence mass in that case (the plasmid always
  dominates the bases), which takes size prediction from 381 to 384 of 384 within 15% of
  design and recovers three clones that previously produced no assembly at all.
- **`--max-subsamples 3` really means 3.** It was `max(subsamples, max_subsamples)`, so the
  documented "fast" preset quietly assembled 4.

### Speed

- **Giant reads no longer wedge the assembler.** A single 50-200 kb artefact (poly-G, or an
  irregular concatemer) could eat a subsample's coverage budget and hang Flye until its 600 s
  timeout; those timeouts were about a third of all compute. Reads longer than 4x the predicted
  size are kept out of the assembly draws only (refine, polish and the viewer still use every
  read). On the affected barcodes: timeouts 50 -> 6, compute -63%, same accuracy.
- **The base-support viewer is capped at 2000x** (configurable, 0 = unlimited) using an even
  sample across the run, and its counting is vectorised. On six barcodes no called base
  changed and agreement moved by at most 1.5 points, while the step fell from 20-92 s to
  4-9 s. The viewer says when it is showing a sample.
- **Medaka polishes on a 400x sample, not every read.** A plasmid run carries thousands of x
  over a few kb (44,903x on one benchmark barcode), and Medaka's consensus is a per-position
  pileup call that stops moving far below that, so the surplus was minimap2 and feature
  generation for nothing. Polish now hands it an even every-k-th sample of the reads
  (`--medaka-max-depth`, 0 = every read), and the report says when it did. Across 32 barcodes
  the delivered sequence was unchanged on 30, and polish fell from 37.0 s to 18.9 s per
  barcode. Of the two that moved, the sample matched the design where the full pileup carried
  a SNP, and the full pileup matched where the sample carried a 3 bp indel: Medaka's call at a
  knife-edge homopolymer is not monotonic in depth, so neither is a systematic effect.
- **A single-chunk barcode is no longer copied.** Concatenation is the point where a barcode's
  reads are gathered into one file, but a web upload is usually already one FASTQ per barcode,
  so the "concatenation" was a byte-for-byte copy of a few hundred MB. It is now a hardlink
  when the one chunk is already in the container we want, falling back to copying across
  filesystems (which is what the portal does, its scratch being tmpfs).
- **Memory per running barcode roughly halved**: subsampling holds only the reads it draws
  (~380 MB -> ~30 MB), Medaka's alignment files are freed once the consensus is out, each
  stage's read copy is freed when the next stage has consumed it, and finished candidates in
  the multi-size fan-out are pruned. This is what bounds how many barcodes a server runs at
  once, since scratch is RAM.

Measured against EPI2ME `wf-clone-validation` on the same machine, same 12 workers, same flow
cell, with PlasValidate given only the reads and EPI2ME given every clone's expected size:
**91/96 in 35.8 min (thorough) and 89/96 in 20.4 min (fast), against 87/96 in 82 min.**

### The web server

- **No-login runs work end to end.** An upload of up to 96 barcodes now lands on its own
  shareable run page listing every sample with live status, instead of returning only the
  first barcode's report (the rest were unreachable without an account).
- **Retention** is now 7 days of raw reads and 30 days of results for signed-in users, and
  24 hours / 7 days without an account. One policy drives the deletion jobs, the countdown
  clocks and the wording, so they cannot drift apart.
- **Capacity guards:** no-login uploads pause at 75% disk and signed-in uploads at 90%, with
  the reason shown; the per-user quota (now 50 GB) is enforced on every write rather than only
  when an upload starts; one no-login run per IP at a time, released when it finishes or fails.
- **Safety caps on every job:** a 30 minute Medaka timeout (the longest pass on the benchmark
  took 116 s) and a 16 GB Flye memory cap (one benchmark barcode drove Flye to ~46 GB). A
  configuration can still set its own memory cap. The CLI keeps both off, so its output is
  unchanged.
- **Scale fixes:** the console poll went from 492 queries to 5, the retention sweeps from
  ~9,700 queries and 1.7 s per minute to one query, SQLite runs in WAL mode (it was taking an
  exclusive lock that blocked every reader), `sample.run_id` is indexed, the console is
  paginated, exports stream instead of buffering, and uploads no longer block the event loop.
- **Privacy:** the lab/customer autocomplete listed every user's labels; it is scoped to the
  viewer's own.
- **Reports:** the base viewer shows each base's percentage and deletions on click, and the
  live view waits for the support track instead of finishing without it.

### Tried and rejected

Kept here so they aren't re-tried. All were measured on real data, not reasoned about.

- **Starting the adaptive assembler with 3 subsamples instead of 4** (same pool of 12). On the
  32 hard-weighted clones it used 24% fewer Flye runs for 9% less compute, and lost two
  clones: a 2-of-3 size majority is too easily won by two drafts that are merely within
  tolerance of each other (7,222 and 7,226 bp outvoting the correct 7,221 the 4th draft finds).
- **Cutting Flye's per-subsample coverage below 60x.** Not a safe dial in either direction: on
  one barcode 60x and 20x both gave the right length and the 30x draw in between assembled a
  7,363 bp contig for a 6,361 bp plasmid.
- **Giving Flye more threads.** Byte-identical assemblies three times faster in wall-clock, but
  the CPU cost is unchanged (~14 core-seconds either way), so it buys nothing when every core
  is already running a barcode. Making it depend on how busy the server is would also make a
  result depend on when it was submitted, which is not something a validation tool should do.
- **Pinning Medaka's model instead of letting it auto-select.** No saving: Medaka unpacks the
  model tarball seven times per pass either way, and that (not the read depth) is what is left
  of its runtime once the depth cap is in.
- **Vectorising the per-read mean quality in trim.** 0.8 s per barcode, but it moves the
  computed quality by ~1e-12, which could flip a read sitting exactly on the quality threshold.

### Known limits

- **Long homopolymers.** Where reads split roughly evenly on the length of a run of 10 or more
  identical bases, no Medaka model tested (bacterial methylation, sup v5.0, sup v5.2) recovers
  the right length. Three clones.
- **Large invertible segments.** The orientation cannot be determined from reads alone; we and
  EPI2ME produce locally identical sequences that differ from the published design in
  arrangement. Two clones.
- **The design is not always right.** On 12 of 384 clones our sequence is byte-identical to
  EPI2ME's and differs from the published design by a single base: the clone itself differs.
  Scoring "vs design" counts these against both tools.

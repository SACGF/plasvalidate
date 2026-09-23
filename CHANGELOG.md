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
- **Scale fixes:** the console poll went from 492 queries to 5, the retention sweeps from
  ~9,700 queries and 1.7 s per minute to one query, SQLite runs in WAL mode (it was taking an
  exclusive lock that blocked every reader), `sample.run_id` is indexed, the console is
  paginated, exports stream instead of buffering, and uploads no longer block the event loop.
- **Privacy:** the lab/customer autocomplete listed every user's labels; it is scoped to the
  viewer's own.
- **Reports:** the base viewer shows each base's percentage and deletions on click, and the
  live view waits for the support track instead of finishing without it.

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

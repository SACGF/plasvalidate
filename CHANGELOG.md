# Changelog

## 1.3.5

- **The published numbers are 1.3.5's, on all 384 samples** (17 Dec 2026). No engine code changes: a run
  gives the same sequences and verdicts as before.
  - Every benchmark figure in the README, `docs/accuracy.md`, the guide, the landing page and
    `plasvalidate/headline.py` is from the 1.3.5 runs of 9 to 15 December 2026 (engine 7ef043b): 372 of 384
    exact on SUP against 346 for EPI2ME's rerun, 353 against 332 on HAC, 17.6 min and 3.3 CPU-hours against
    5.3 h and 16.3. They were 1.3.4's.
  - Barcodes 02 and 19 are counted as non-matches for every tool, not left out, so the basis is 384, not 376.
    No count of exact matches changes, since no tool matches those 8 samples. Seven of the 8 PASS on SUP and
    4 on HAC, because the reads back the delivered sequence; they are the only assemblies that differ from
    their published design and PASS.
  - The limits of detection are measured on 1.3.5: the 5,130 runs are archived
    (`scripts/benchmark/lod/archive/7ef043b.jsonl.gz`) with their tables, and `validation_engine/limits.py`
    names that release. All 42 limits are those of 1.3.0, so the sentence in every report is unchanged.
  - `scripts/benchmark/paper/`: `expected.tsv` quotes the manuscript of 17 Dec 2026 (69 numbers, all
    matching), the tables and the provenance manifest are rebuilt from the 1.3.5 runs, and
    `paper_numbers.py` also gives each tool's exact matches as a share of all 384 (`*.exact.pct_all`) and
    the differing samples' verdicts over all 384 (`*.differs_all.pass_warn_fail`).
  - Autocycler was rerun on 18 Dec 2026 with three samples at a time on four threads each: 349 of 384 exact,
    11.3 h and 55.8 CPU-hours. In its run of 9 December each sample had two threads, at which Canu, one of
    its four assemblers, does not start (342, 5.9 h and 35.9). PlasValidate still matches every sample it
    does, and 23 more, from 9 clones.
  - `docs/accuracy.md` no longer says an 800 bp deletion was found 0 of 3 times: no run on file backs the
    count. The limit on small plasmids stays. The README's graphical abstract has the numbers above.
  - `CITATION.cff` and `.zenodo.json` (now at the repository root) carry the paper's title and its eight
    authors. The release is archived as https://doi.org/10.5281/zenodo.25378418, from the tag `v1.3.5-paper`.
- **The homopolymer rule's held-out test was repeated on 1.3.5** (21 Dec 2026), with every count the same:
  350 of 350 wrong runs caught on HAC and 362 of 364 on SUP (`scripts/benchmark/homopolymer/README.md`).
  `docs/accuracy.md` no longer says every mixed benchmark sample was flagged: what each sample truly holds
  isn't known independently. Both are later than the `v1.3.5-paper` tag, and no code changes.
- **The report and the guide give the homopolymer check's real rule.** The report's checklist said every run
  of 6 or more is backed by the reads, and the guide described the rule up to 1.3.2. Runs have been judged
  from 4 since 1.3.3, with 0.7 for a longer length and 0.9 for a shorter one. Only the wording changes.
- **The weekly regression check on GitHub compares the circle, not where it starts.** Its machine has no
  pLannotate database, so no origin of replication is found and the same sequence is delivered from another
  base. That alone had failed it every week since 2 Nov 2026. `golden.tsv` has a `circle_sha256` column, the
  checksum of the circle in a fixed frame, and `--sequence-only` compares that. The full panel still checks
  the start base.
- **The pre-commit hook could write into the repository it was checking.** Git gives a hook its repository in
  the environment, and `tests/test_redeploy_requested.py` makes a throwaway checkout with `git init` and
  `git commit`: run from the hook, those put empty commits on the branch being committed and set `core.bare`.
  The test now drops git's repository variables first, and runs a second time under a hook's environment.
- **QC and Validation, each on its own** (Ashi, 28 Nov and 29 Nov). The QC verdict no longer counts
  the design: it says whether the sample is sound (reads, assembly, consensus, one plasmid in one
  version, annotation). How the plasmid compares with its design is the new **Validation**: MATCH,
  DIFFERS, PARTIAL, NO MATCH or NOT COMPARED (`reference_validation.validation`). A clone made to
  carry a variant against a baseline design was a FAIL; it is now QC PASS with Validation DIFFERS,
  in blue, which the user reads against what they meant to make. There is no overall verdict.
  - DIFFERS counts only differences the reads back. A change of a base or a few where nanopore reads
    often go wrong, which fewer than 90% of the reads carry, is a possible read error, and a long
    run's length the reads don't settle is unresolved: both leave a MATCH, with a note.
  - A sample named for one design but closest to another is NO MATCH (a swapped tube can match the
    wrong design perfectly). A design marked as an insert is MATCH or DIFFERS "(insert)", not PARTIAL.
    A design that leaves part of the plasmid out is PARTIAL, as is a plasmid covering only part of it.
  - The run page: a **QC** column (the verdict with a ring of its five steps) and a **Validation**
    column (the state above the design, identity and coverage; sorted MATCH, DIFFERS, PARTIAL,
    NO MATCH, NOT COMPARED), in place of Status and
    Reference. The Validation column shows only for a run with designs. The line above the table
    counts the Validation; the run summary's QC tally counts QC alone. The share page is the same.
  - The ring and the Validation open a popover on hover, keyboard focus or a tap (so they work on a
    phone; a tap keeps it open, Escape or a tap elsewhere closes it). The ring's gives each step,
    its state and why. The Validation's gives the design, identity and coverage and a table of the
    differences (base, change, where, the share of reads carrying it), with possible read errors and
    unresolved run lengths marked, and a link to the report. The run summary keeps the table
    (`diff_table`, up to 12 differences); a sample checked before this lists its differences instead.
  - `validation-engine validate` prints a report instead of one PASS/FAIL line: the QC verdict and
    each QC step with why, then the Validation with the identity, coverage of the design and of the
    plasmid, the lengths, and each difference with the share of reads carrying it. The validation
    report (HTML, from the command line and the portal) gives the QC step by step too.
  - Fixed: `validate` on a batch run didn't find the reads' support, which a batch run keeps in
    each barcode's own folder, so its report had no read shares and a change at a site where
    reads often go wrong counted as a possible read error even when every read carried it.
  - A change at such a site is no longer labelled "may be a read error" when 90% or more of the
    reads carry it, as the Validation counts it then.
  - The report shows the Validation beside the QC verdict; its QC checklist no longer has a
    "Matches the reference" row. The validation report's chip is the Validation.
  - **Changed for scripts:** `qc_summary.tsv` gains `validation` and `validation_reason`; the results
    CSV gains the same two columns, and `reference_summary.tsv` and its CSV a `validation` column.
    The API's samples gain `qc_verdict` and `validation` (and `qc_steps` for one sample). `verdict`
    is now the QC verdict alone and stays, the same as `qc_verdict`, for this release. A script that
    read a design difference from `verdict` FAIL must read `validation` instead. The
    `reference_check` column of the results CSV, `reference_summary.tsv` and its CSV keeps the old
    PASS/WARN/FAIL design verdict (a DIFFERS clone reads FAIL there) for this release and is
    **deprecated**: it goes in the next release; read `validation`. The differences CSV gains
    `counts` ("yes", or why not: a possible read error, a run length unresolved).
  - A design and a plasmid that each cover under 80% of the other share only part of their
    sequence (a backbone): NO MATCH, not PARTIAL (Ashi, 2 Dec). "Validate against a design" and
    `validate --references` say NO MATCH for a sample named for another design of the set than
    its closest, as the run's own check does. Shares near a line are rounded down, so 94.96%
    identity never reads "95.0%" and 99.5% of reads never "100%".
  - The validation report says why in the Validation's words (a MATCH no longer lists a possible
    read error as a difference), its Methods describe the Validation, and "Validate against a
    design" lists each run's Validation. The sample report's Differences cell counts as the
    Validation does, and a report validated after the run shows its Validation.
  - The popovers follow a cell the page redraws, open on a mouse's hover only (a tap opens and
    keeps them, and a tap outside closes them, on iPhones too), reach their report link by Tab,
    and say when the table stops at 12 differences. A re-run clears the old Validation at once;
    an errored or finished sample without a check says "not compared", and blank wells are left
    out of the tally. The QC column sorts by verdict, not by its text. `validate` reads the run's
    sample sheet (or `--sample-sheet`) for the QC by step, and the `run` commands print the
    Validation tally.
  - Samples that finished before 1.3.5 keep the verdict they were given, which counted the design,
    and have no ring, until they are run again. The QC rule that a sample below the depth target
    WARNs, not FAILs, when it is its design base for base (1.3.1 K1) still uses the design.
  - The run-finished email gives the QC tally, then the Validation tally.
- **A WARN above 22,256 bp, the largest plasmid tested** (ELP p12), in place of 30 kb, so a plasmid
  of 22 to 30 kb is no longer untested without a warning. No sample in the 1.3.4 benchmark, ELP or
  PICARD-seq outputs (4,437 samples) is longer than 22,256 bp, so no verdict there changes.
- **The guide's depth advice is 120x.** Below 60x a sample FAILs on depth, and below about 120x of
  plasmid-length reads every sample WARNs for low read diversity (the 60x replicate assemblies must
  reuse reads), so the guide, README and docs/accuracy.md now say to aim for 120x, and the guide's
  pooling calculator takes 120x as its lowest depth.
- **Batch identity, in place of Cross-contamination** (Ashi, 28 Nov). The run page's card shows how a run's
  samples relate (another sample's plasmid in a sample's reads, samples with the same plasmid, second
  plasmids, blank wells), not only contamination, so it is named for that. Samples with the same plasmid now
  say "barcode01 and barcode03 have 100% identity (6,361/6,361 bp)", or "have 99.91% identity (6,355/6,361
  bp): possibly the same plasmid, or a mix-up between wells", in place of "have identical plasmids" and
  "differ by only 6 bases (99.91% identical)"; a group gives "at least" for the most any two differ by. The
  SAME label's hover says it the same way. Plasmids the reads can't tell apart are "too alike for the reads
  to tell apart", not "near-identical". A label stored without the plasmid's length keeps the old words.
- **Identity with coverage against a reference** (Ashi, 28 Nov). The identity is of the aligned part only,
  so a small plasmid that covers a fifth of its reference read 100% (and FAILed for the coverage, which the
  run page didn't show). The Reference column, the shared run page and the report now give "100% identity /
  20% coverage" over "213/3,434 bp", the coverage in red when the plasmid doesn't cover the whole reference.
  Neither rounds to 100% while a base differs or is missing. The reference summary keeps the reference's
  coverage (`ref_covered`) to make it; results stored before 1.3.5 show the identity alone until re-run.
- **IUPAC codes in a reference** (checked, 28 Nov). An N in a design already matched any base, and every
  other IUPAC code the bases it stands for (W is A or T), with no difference counted; a code that excludes
  the plasmid's base is a difference. A test now covers it end to end. Turning a sequence round now
  complements every IUPAC code (R to Y, K to M, B to V, D to H), not only ACGTN: no reference comparison
  turned a design round, but a design's codes now keep their meaning wherever one is.
- **Plate is gone** (Ashi, 28 Nov). The run page's 96-well plate view showed each well's QC verdict as its
  colour, so a well read FAIL with no clue that it was a QC FAIL; it confused more than it helped.

## 1.3.4

- **A draft from the reads when no two assemblies agree** (fixes ELP p12 on 4 threads). On 4 CPU
  threads miniasm finished on 8 of p12's 12 subsamples, from 19.6 to 44 kb, no two of them
  agreeing, and the size anchors chose a 44 kb dimer halved to 22,096 bp: 22,012 bp was
  delivered and FAILed (most reads disagree). On one thread every assembly timed out and the
  read-guided consensus, exact, was the draft. When three or more assemblies produce a contig
  and no two agree on a length, the read consensus is now built once the pool is assembled, and
  taken when it passes its usual gates and lands on size. Across every 1.3.3 benchmark run this
  holds only on p12 at 4 threads and on p11, which already takes the read consensus. p12 is now
  exact on 4 threads (56 min) as on one (2 h 48 min).
- **The reads decide a draft the length rules tie on.** When two length clusters are as close to
  the size anchors on both tests, the rules take the longer one, as mis-assemblies mostly err
  short; they can err long. ELP p07 (4,976 bp) in 1.3.3 drew a lone 5,089 bp assembly over three
  agreeing at 4,976-4,984 bp, and delivered 5,022 bp, one 46 bp repeat unit longer than the
  design, which none of the 280 reads spanning the array carries (FAIL, most reads disagree).
  When the longer one wins over a cluster with more members, up to 200 reads (in a fixed order,
  by the md5 of their names) are mapped to both, and the one more of them match better is the
  draft; fewer than 20 reads that tell the two apart, or a tie, keep the rules' choice. p07 is
  now exactly its design (172 of the 178 reads that tell the two apart), on 1 and 4 threads.
  Re-reconciling every 1.3.3 benchmark output (3,465 barcodes) finds the tie twice: p07, and
  FBC27737 barcode17 at 30-fold, where the reads back the rules' choice (22 to 3) and it stands.
- **Both versions of a mixed clone are delivered.** A sample whose reads hold a second version
  of its plasmid (a possible second version, a site most reads disagree with, a mixed clone, or
  a deletion or insertion in part of the molecules) was flagged, but only the majority version
  was delivered. The other is now built from the reads that carry it: those with the other
  allele at most of the flagged sites they cover, refined on the delivered sequence with their
  change made at each site, and polished with the same Medaka model. Its share is the reads that
  match it better, of those that match either version better. It is delivered as
  `<alias>.second_version.fasta`, whose header names the share, with
  `support/second_version_summary.tsv` (the sites, the reads used, the share, and why none was
  delivered: identical to the delivered sequence, or fewer than 10 reads). The report's Second
  version panel gives each version's share, the file, and where the two differ, in the
  design-differences table's form. On the benchmark it builds one for barcodes 30, 51 and 69 on
  every flow cell, SUP and HAC (bases 2,602-2,604 and 834-843 deleted in barcodes 30 and 69,
  base 1,681 G in barcode51; 28-32% of the reads), and for barcode11, a mixture, on one HAC flow
  cell. barcode51's design is its minority version, and on all eight its second version is
  exactly the design. Of the eight ELP plasmids only p10 gets one, without the base after a Dam
  (GATC) site that 31% of its reads lack on both strands, which may be a read error rather than
  a second clone; its share is in the file. A sample no check flags gets no files and no extra
  run time. No verdict, QC reason or existing file changes. `run_lod.py second-version` runs the
  limits-of-detection mixtures behind it: on its 540 runs (the five edited kinds from 15% to 50%
  of the molecules, at 100-, 500- and 2,000-fold, SUP and HAC, one seed) every verdict, reason
  and delivered sequence is 1.3.3's. A second version is written in 410; where the delivered
  sequence is one of the two versions (389 runs), it is exactly the other in 372, and 16 of the
  17 misses are on HAC reads. From 25% to 40% of the molecules it is exact in 201 of 216 runs.
  In the other 21, mostly mixed clones at 50:50, the delivered sequence is itself neither
  version, and 20 of them FAIL.
- **Linearisation at a cut site, information only** (#43). Give a cut site and PlasValidate says
  how much of the sample was cut there: `--cut-site` on the command line, a sample sheet's
  `cut_site` column (EPI2ME's; it wins for its sample), or "Linearisation: cut site or enzyme"
  in a portal configuration. The value is an enzyme's name (BsaI, EcoRI; its site from the
  engine's table) or 5-30 bases. The site is found on the delivered sequence, on both strands
  and across base 1. Only the reads the read support uses are counted, so host DNA and short
  fragments are left out. A cut molecule gives two read ends at the site whichever kit was used,
  and an uncut one a read running through it, so the share is (ends / 2) / (ends / 2 + through),
  with a 95% interval. A site that is absent or repeated gives no number, and the outputs say
  which. The result goes to a Linearisation section in the report, a % linearised column on the
  run page, the results CSV, `<alias>.linearisation.tsv` and provenance.json. No verdict
  changes, and a run without a cut site writes every output as before. On FBC24981 barcode01's
  reads cut in silico at EcoRI, the share came within 0.6 points of the truth while the plasmid
  still assembled (rapid kit 50-80% cut, ligation 50-95%). Cut more heavily, the assembly often
  broke at the site (rapid from 90%, ligation at 99-100% and once at 80%); the sample then
  failed or warned on its own checks, and nothing was measured. Not yet validated against
  laboratory mixes of cut and uncut plasmid.
- **The same results, sooner, at the end of a run** (#53). Three changes that leave every
  delivered file byte-identical (gzip files carry the time they were written, as before). The
  run-level cross-check, which mapped on one thread after the last sample while the run's other
  cores sat idle, now maps on all of them (`-p` x `--threads`): on FBC24981 47 s became 9 s.
  Once no sample is left to start, the samples still running take the idle workers' threads for
  the support pileup and pLannotate's searches (diamond, blastn, and cmscan with Rfam), whose
  output is the same at any thread count; Flye, miniasm and Medaka keep `--threads`, and
  provenance.json still records `--threads`. Of the 12 subsamples drawn up front, only those
  assembled are written: 774 fewer files and 0.2 GB less on FBC24981. Each sample's share of the
  cross-check is not mapped as it finishes: minimap2 weighs a read against all the run's
  plasmids at once, and mapping a sample alone changed a count on ELP.
- **A whole-sized reference marked as an insert is the whole design** (#61). A reference marked
  as an insert was checked as a region whatever its length, so an exact clone checked against
  its full design WARNed "covers the whole plasmid, checked as an insert". Within 5% of the
  plasmid's own length it is now compared as the whole plasmid: an exact clone PASSes, extra
  plasmid sequence FAILs as it would unmarked, and the closest-reference ranking follows.
  Shorter marked inserts are checked as regions, as before.
- **A report on a command-line run is complete.** `generate_report --run` on an `auto -o` folder
  now reads each barcode's base support, settings and timings from `barcodes/<bc>/`, so the
  base-support panel, the read-support FASTQ and the timeline are no longer missing.
- **Browser tab titles start with "PlasValidate"**, as NAR's Web Server issue asks.
- **Tooling.** `run_benchmark.py --reports N` times the portal's per-sample report step inside
  each flow cell's wall time, and `--annotate-cache-root DIR` gives every flow cell its own
  empty annotation cache.

Benchmark (timed runs on a quiet machine): 372 of 376 exact on SUP and 353 on HAC, as 1.3.3,
every HAC verdict and reason unchanged, and no sequence that differs from its design passes.
Three timed SUP runs, each flow cell from an empty annotation cache with every sample's report
built: 17.9 min (1,070-1,073 s) and 3.4 CPU-hours, every output byte-identical; without the GPU
18.1 min, the same outputs. EPI2ME took 5.6 h: about 19 times longer (18 without PlasValidate's
GPU). Per flow cell of 96, the first report came after 34 s and all were done after 4.2 min.
With expected sizes given, every sequence is byte-identical to the reads-only run's (SUP
384/384, HAC 384/384); Flye first 371 exact, every sequence as 1.3.3's; 100x, 50x and 30x 360,
367 and 365 of 384 exact, as 1.3.3. ELP: 6 of 8 exact (1.3.3: 5), p07 and p12 among them; p12 on
4 threads exact in 56 min. The regression panel matches its golden file (26 of 26).

## 1.3.3

- **A misjoined assembly is no longer the draft for being the right length** (fixes a 1.3.2
  regression). The draft was chosen by length alone; on FBC24981 barcode34 (hac) one of three
  on-size assemblies began with 305 bp of the plasmid's other strand from elsewhere, and once
  1.3.2's measured-period cut moved another assembly out of the group it was chosen, leaving
  2 bp wrong (FAIL; exact in 1.3.1). When most of the group leave 50 bp or more of the choice
  uncovered, the member they agree with best is used. Of the 768 benchmark samples it changes
  two drafts: barcode34, exact and PASS again, and FBC24981 barcode37 (hac), the same sequence.
- **Homopolymer lengths are judged from runs of 4, and with the bases around them** (#8). A run's
  length is uncertain (WARN) when a longer length has 70% of the delivered length's reads or more,
  or a shorter one 90% (reads undercount runs, so a shorter length needs more reads to say the run
  is too long); before, one 70% either way, and only runs of 6 or more. A run and the 2 bases
  either side are also measured as one stretch, so a length miscalled across the run's edge is
  seen: FBC27807 barcode90's ATCTCCCCCC, delivered as ATTCCCCCC and passed by 1.3.2, now WARNs.
  Set on one-base errors planted in the benchmark's runs, chosen on one half of the samples and
  scored once on the other (`scripts/benchmark/homopolymer/`): on the held-out half, wrong runs
  caught 260 → 350 of 350 on hac and 255 → 362 of 364 on sup, correct clones warned 23 → 16 of
  193 (hac) and 9 → 8 of 200 (sup); none 1.3.2 caught is missed. Over both halves, correct
  clones warned: hac 28 of 353 (1.3.2: 36), sup 10 of 372 (18). The rule warns; no sequence is
  changed. Still missed: barcode22's C9 delivered as C8, where the reads favour the wrong length.
  On the 384 benchmark samples, 372 (SUP) and 353 (HAC) are exact, as before, and no wrong
  sequence passes; correct clones flagged fall from 34 to 26 of 372 (SUP) and 53 to 43 of 353
  (HAC). PICARD-seq: 24 of 25 exact, as before.
- **A possible second version needs both strands** (#6). A site where 20-50% of reads carry
  another base is no longer called a possible second version when its weaker strand holds under
  0.75 of the pooled share and a two-sided Fisher exact test puts the strands' difference at
  p < 0.01 (both strands with 20 or more reads). Read errors that follow one strand, such as the
  T after a GATC site, no longer warn: ELP p08 matched its design but warned at two (33% of
  reverse reads, 14% of forward); both are gone, and four other ELP plasmids lose one false flag
  each. No verdict or sequence changed on the eight ELP plasmids or FBC24981's 96, and the
  one-base limits of detection are unchanged (sup 100x 30%, 500x 22%; hac 100x 25%, 500x 22%).
  By chance it drops about 0.4% of real second versions at 100x and 0.2% at 500x.
- **Each sample keeps its read alignments** (#7), as `support/<alias>.read_alignments.tsv.gz`
  (start, strand and matched stretches of each read, no bases; about 0.1 MB a sample). A design
  given after the run (a reference validation, Compare or the command line's `validate`) now
  reports each insertion's and deletion's read share by the run's own rule, as the same design
  given with the run would. Samples run before 1.3.3 show no share, as before, and say why.
- **An insertion or deletion in a short repeat is measured over every place it could sit** (CAT
  into TCATC), so reads the aligner placed elsewhere in the repeat count: a design where a quarter
  of the reads carried one read 0%. A design on the plasmid's other strand no longer misplaces its
  edge indels, and Compare finds the shares when sample B runs the other way round.

## 1.3.2

- **A repeat plasmid's multimer is cut at its real period.** A multimer contig is now cut at the
  period measured between its own copies instead of at its length divided by a whole number: on a
  plasmid with a long direct repeat, miniasm builds spiral contigs whose turns hold different
  numbers of copies (1.8 copies, or an extra repeat copy), and the old cut gave units hundreds of
  bases off that still counted as votes (47 of 78 such cuts in the 1.3.1 benchmark runs; within 1%
  of the consensus 107 of 116 now, against 48 of 104). FBC27737 barcode34 now needs 5 assemblies
  instead of 12, and is still exact. On the four flow cells' 384 samples, 372 are exact as before,
  no verdict changed and no wrong sequence passes; PICARD-seq's 25 plasmids with sizes, 24 exact as
  before.
- **A collapsed repeat goes to the read consensus at once.** When the first batch of assemblies
  all collapse to one repeat unit (a unit 2, 3 or 4 times over makes the reads' length, and few
  reads are unit-length, so it isn't a second molecule), the read consensus is built straight away
  and, if it meets its usual rules, ships, instead of after the rest of the pool, the hard retry
  and Flye. FBC27737 barcode75 (a 2,345 bp unit in two copies) now needs 4 assemblies instead of
  14 and 52 CPU-s instead of 188, with the same sequence; on the 384 benchmark samples it fires
  only on barcode75, where the read consensus shipped anyway.
- **Junk reads no longer stall an assembly.** A read carrying kilobases of (GA)n, (GT)n or poly-A
  from basecalling, after its plasmid, passes the quality filter and the length cap, and when a
  subsample draw picks it up, minimap2's all-against-all overlap step aligns it with itself at
  every shift of the repeat: one overlap step took 79 CPU-s against 0.6 s for the others
  (FBC27737 barcode56). Runs of a 1-6 bp unit 500 bp or longer are now masked in the copy of the
  reads that step uses; miniasm and minipolish still read the reads as they are. A repeat that 20%
  or more of a draw's reads carry is never masked, since it belongs to the plasmid.
  `PLASVALIDATE_AVA_MASK=0` turns it off. The delivered sequences are unchanged. FBC27737 barcode56 went from 109 to 23 CPU-s, barcode53 from 80 to 22, barcode31
  from 106 to 63 and barcode37 from 128 to 86, every delivered file the same.
- **Rfam is left out of the annotation by default** (`--rfam`, or the configuration setting
  "Annotation: Rfam RNA search", searches it). pLannotate's Rfam search kept no feature on the
  benchmark's clones (its one hit, RNAI, always loses to SnapGene's ori) yet cost about 11-13% of
  a run, and up to a minute on an insert that folds into hairpins. The annotations were the same
  on 102 of 102 distinct plasmids. The choice is in the annotation cache's key, so cached
  annotations made with Rfam are not reused; the methods text says when Rfam was left out.
- **Faster read checks, the same results.** The mixed-clone check counts its k-mer overlaps with
  numpy; reads mapped one by one reuse one mappy buffer; the second plasmid takes its reads'
  placements from the support pass instead of mapping them again, and its 600x early stop works
  from disk too, above the 150 Mb held in memory; refine maps its reads across `--threads` in the
  same order. Every delivered file is the same, on mixtures (FBC24981 barcodes 11 and 17,
  FBC27737 barcode11), a clean sample and hac reads.
- **One timeout per assembly.** The miniasm path's 600 s timeout applied to each of its three
  tools, so one assembly could run 30 minutes (two FBC27737 samples took about 28 in the 1.3.0
  benchmark); it is now one budget across the three. Logs no longer call miniasm the fallback.
- **Fast annotates a design as it annotates the samples.** With `--preset fast` and a FASTA
  design, the design was annotated in full (SwissProt and Rfam), a second search that never hit
  the samples' cache entry: about 50 CPU-s more per sample with a design.
- **The run page's Reference column counts the differences by kind**: "99.97% · 0 ins · 1 sub ·
  1 del", before the differences in words, on the owner's page, its live poll and the shared run
  page. A 10-base deletion counts once. A check stored before 1.3.2 keeps its old line.
- **A long insertion near the design's base 1 reads as an insertion** with its position and
  length (#4), not "the assembly does not cover the whole reference". Still a FAIL.
- **A repeat array's WARN says the copy number the whole reads support**, with their share (#10).
- **The dot plot as a file**: `<alias>.dotplot.svg` among the deliverables (#49).
- **`host_reference` per sample on the command line** (#42): the sample sheet's genome wins over
  `--host-reference` for that barcode. The portal still uses the bundled E. coli K-12.
- **The ⋯ menu on the run page is whole** on short runs and last rows (#60): it opens upward when
  there is more room above.
- **The plasmid map is the same file in every run** (#56): its element ids come from its content.
- **Annotation summaries mark `source=cache` only for entries the cache held when the run began**
  (#57), so the column no longer depends on the order samples ran.
- **Tooling.** `run_benchmark.py` runs the engine of its own checkout and logs its commit (#58);
  the portal tests pass whatever the developer's disk holds (#55); the paper's Table 3 row points
  at the LoD scorer now in the repository (#52); stage timings count the Medaka and pLannotate
  helpers' CPU; de-concatenated read copies follow `--compress` and are freed after assembly.

## 1.3.1

- **The Fast preset.** `--preset fast` on `auto` and `run-barcode`, and a built-in, read-only **Fast**
  configuration offered to everyone after Default in each configuration picker on the portal. Fast draws 3
  subsamples first (more when they disagree), builds the consensus from 300x per strand rather than 600x,
  runs the base-support viewer and the read checks to 1,000x rather than 2,000x, runs pLannotate in its own
  fast mode (no SwissProt or Rfam names, so Cas9, luciferase or groEL go unnamed). It skips two checks, the
  minority-clone test (a WARN only) and the second plasmid's own assembly (labels only), and says so
  everywhere: the report header names the preset, the checklist shows each as a grey "not run (Fast)" row
  not counted among the checks ("15 / 15 QC checks · 2 not run (Fast)"), the note beside the verdict says
  so, the run page marks the sample FAST with the skipped checks in its tip, and `qc_config.json`,
  `provenance.json` and `qc.json` name the preset and what it did not run. `qc_summary.tsv` gains `preset`
  and `not_run` columns for a preset run only, so a Default run's files are as before. A skipped check is
  never a verdict reason: a Fast PASS stays a PASS, but is not a Default one. Everything else is Default's:
  Medaka at 400x (at 200x one benchmark clone, FBC27848 barcode18, came out with 10 C where the reads and
  the design have 9), the hac strand hybrid, the structural and seam checks, the mixed-clone FAIL and the
  cross-check. On 480 benchmark samples (four sup flow cells and one hac) Fast delivered the same sequence
  as Default for every one, so 461 of 480 matched the design either way, and on a quiet machine took about
  38% less time and 42% less CPU (FBC24981, 12 workers, CPU only: 195 s against 313 s, 1,979 against 3,391
  CPU-s, the means of two runs each). 5 verdicts moved, all borderline read shares at the halved read-check
  depth: 4 PASS to WARN (an uncertain homopolymer, or a possible second version in 20% of the reads) and 1
  WARN to PASS (a run of 6 G with 38% of reads showing 5 against 54% showing 6); no FAIL changed. Barcodes
  11 and 17 lose their "the reads this sequence leaves assemble into a 7,222 bp plasmid" label and keep
  their mixed-clone FAIL. Any flag given still wins; `--coseg`, `--second-plasmid` and `--no-annotate-fast`
  turn Fast's choices back. **A sample sheet naming "Fast" now gets Fast:** since 1.0.0 it meant Default. A
  user's own edited or used copy of the old seeded Fast stays "Fast (legacy)", as before. `run_benchmark.py`
  has a `fast` preset.
- **The same results with less CPU.** Five changes that leave every delivered file byte-identical (the HTML
  maps aside, whose element ids are random in every run) take 18% off the CPU and 25% off the time of a
  96-sample flow cell (FBC24981, 12 workers, CPU only, on a quiet machine: 313 s and 3,391 CPU-s against
  1.3.0's 417 s and 4,122 CPU-s). Each sample's trimmed reads are parsed once and held for all its stages
  (the draws, refine, polish, support, the read checks and the second plasmid read them once, not about ten
  times), up to 150 M bases; a bigger or changed file is read from disk as before. pLannotate starts once
  per pipeline worker, not twice per sample (`PLASVALIDATE_PLANNOTATE_HELPER=0` goes back to a process per
  call; a `plannotate` on the path that is a wrapper still runs as its own process). Each read is mapped
  once for the support pileup, the mixed-clone check and the structural check. Past the 600x cap,
  unexplained reads are mapped to E. coli first, and to the plasmid only when they are E. coli. Barcodes
  start longest plasmid first, then by input size: replayed on FBC24981's measured times with 12 workers the
  run ends at 339 s rather than 384 s, and barcode17, a 7 kb mixture 94th of 96 by size, starts at 93 s
  rather than 300 s. Holding the reads raises a pipeline worker's peak memory from about 385 to 600 MB.
- **The insert, from a primer pair (`--primers`).** EPI2ME's primers file (name, 5′ primer, 3′ primer; no
  header line, and a line 1 that isn't a pair is refused, naming the cell) is searched on both strands of
  the circular sequence, IUPAC codes allowed, up to `--primer-mismatches` (2, as EPI2ME) per primer. Only
  the shortest products count, so a pair binding twice gives two inserts, not four. A new `12b_inserts`
  stage writes `<alias>.insert.fasta` (5′ primer first, primers included, as EPI2ME) and `inserts.tsv`; with
  an insert design the table says where its reference lies. The report gains an **Insert** section after the
  alignment: where the insert sits (a strip split across base 1), its length, strand, mismatches and insert
  reference, or why none was found, and Methods says how it was found. It changes no verdict. Run on
  EPI2ME's own sequences the search gives EPI2ME's insert FASTA in 95 of 95 samples;
  `scripts/benchmark/compare_epi2me_inserts.py` makes that check, and the regression panel's `m13_FBC24981`
  group reruns the panel's reads with ONT's M13 pair and must give the same sequences, verdicts and reasons.
  On the portal a **Primers** row on the run's configure screen checks the file and keeps it with the run
  (the reference set's stored primers otherwise); the insert downloads per sample and the run's table as
  `/runs/<id>/inserts.tsv`, and a transfer moves the primers with the run.
- **Line-ups.** A run's inserts, or with `--line-up-plasmids` its plasmids with no design, are grouped into
  families within 2% of each other and lined up with abPOA, with where each member differs from the frame:
  the consensus for three or more, the better-verdict member of two. Insertions and deletions sit where a
  VCF would place them; circular plasmids are rotated and turned onto one strand first; a family of over 200
  is not lined up. `lineup/<kind>_<set>_<n>.msa.fasta` and `run_lineup.tsv` hold them. The run page offers
  each line-up of two or more at `/runs/<id>/lineup`, which reads on a phone, with FASTA and TSV downloads.
  A label only.
- **A dot plot, in a new Details section.** The report's new **Details** section holds folds; the first is a
  dot plot of the sequence against itself (exact 16-mers on both strands, segments of 30 bp or more, at most
  400) with the longest repeats listed beneath. It opens by itself for a repeat array or an inverted repeat
  of 50 bp or more, and says why. It draws only: no QC check. The demo report is rebuilt with it.
- **Maps that work offline.** pLannotate now runs with `--htmlfull`, so each plasmid map carries BokehJS
  inside it and opening one contacts no other site (no output names `cdn.bokeh.org`). A map is about 1.3 MB
  rather than 74 KB (361 KB zipped), so the default 2 GB annotation cache holds about 1,400 plasmids (over
  15,000 before). The option is in the cache key, so each sequence is annotated afresh once. The privacy
  page and THIRD-PARTY-NOTICES.md say so.
- **Medaka models for offline sites.** `validation-engine models fetch [--set default|all] [--model] [--from
  DIR]` and `models check` (the new `validation_engine/medaka_models.py`) read Medaka's own tables: the
  default set is 14 models (the bacterial model, the `--no-bacteria` model, Medaka's default and every hac
  basecaller's model). A download has a 60 s socket timeout (Medaka's own has none, so a firewall that drops
  packets could hang a run), a copied file must open as a Medaka model, and a failure gives its reason on
  one line. `--offline` (or `PLASVALIDATE_OFFLINE=1`) on `auto`, `run-barcode` and `polish` stops before
  `-o` is made, naming each missing model and the barcodes that need it; a resumed run or a portal job
  errors the barcode with the model's name and how to fetch it, rather than failing its polish. The portal
  passes `PLASVALIDATE_OFFLINE` to each job and its worker logs any missing default model at start.
- **`--basecaller-model`, and a `--medaka-model` that is used.** `--medaka-model` given now polishes every
  barcode with that model, with no hac hybrid; under `--bacteria` it was silently ignored.
  `--basecaller-model NAME` names the reads' basecaller when their headers don't: a sup model the bacterial
  model suits gets it, a hac one its own model then the bacterial pass, others their own model; an unknown
  name lists the closest, and QC's "headers don't name the model" WARN goes. With neither flag, polish gets
  1.3.0's arguments.
- **An EPI2ME sample sheet's design columns (command line).** `full_reference` and `insert_reference` name
  each barcode's design, found as written, beside the sheet, or as the longest trailing part of an EPI2ME
  container path (`/wf-clone-validation/...`) beside the sheet. `full_reference` replaces `--references` for
  that barcode, and the run says so; `insert_reference` alone checks its records as inserts; with both,
  `full_reference` wins, with a warning. **A path that can't be found now stops the run** before `-o` is
  made, listing each; `--ignore-sheet-references` runs as 1.3.0 did. `regions_bedfile`, `cut_site` and
  `host_reference` are named as not read. The portal's configure screen names the design columns as not used
  there and the three it doesn't read.
- **Aligned BAM.** An aligned BAM is read through its primary and unmapped records (`samtools fastq -F
  0x900`, reverse-strand reads turned back); one whose primary records are hard-clipped is refused with
  their count. The portal checks the first 10,000 primary records at upload. The regression panel's new
  `example_aligned` group gives the bundled reads, aligned and sorted, the same sequence (sha256), length
  and PASS as the same reads as FASTQ. It can't be promised byte-identical: the subsample draw and Medaka's
  depth sample follow file order. An unaligned BAM is read as before.
- **Read-support quality, and `<alias>.final.fastq`.** A quality per base from PlasValidate's own pileup on
  the delivered sequence, Q = -10 log10((other bases + deletions + insertions after the base + 1) / (depth +
  2)), clamped to 0-60. The report shows its mean (taken over error probabilities) as "Read-support quality"
  after Read quality, with what it is and is not on hover. Export writes `<alias>.final.fastq` beside the
  FASTA with those qualities when the support step used reads.
- **`<alias>.provenance.json` with every sample.** Schema 1 holds the barcode and every setting except the
  annotation cache's path, the owner and `medaka_cmd` (a model file by name only), including 1.3.1's
  `basecaller_model`, `medaka_model_explicit`, `offline`, the primers file when given, and the preset. It is
  in both zips, kept for a sample with no assembly or one that errored, and listed in the report;
  docs/architecture.md documents its keys and versioning rule.
- **A WARN above 30 kb.** A sample whose length (else its expected or predicted size) is over 30,000 bp
  warns "31,500 bp is larger than any plasmid PlasValidate has been tested on (up to 22,256 bp); its checks
  rely on reads that span the whole plasmid, which are fewer at this size", in the report's Other warnings
  row. The upload and guide pages, the README and docs/accuracy.md say so. Canu runs on ARM: "not on ARM" is
  gone from its help.
- **Workers planned by memory as well as cores.** The pipeline worker count is now at most (memory - 2 GB) /
  2.3 GB (2.6 GB with scratch in RAM), at least one, where memory is the smaller of MemTotal and the
  service's `MemoryMax`; under 12 GB there is one web worker. **A "16 GB" server, which reports about 15.6
  GB, now runs 5 pipeline workers, not 6;** `PLASVALIDATE_PIPELINE_WORKERS=6` keeps 6, with a warning in the
  log. `PLASVALIDATE_MEMORY_GB`, `PLASVALIDATE_WORKER_MEMORY_GB` and `PLASVALIDATE_RESERVED_MEMORY_GB`
  override the figures. `plasvalidate plan` prints the split and why without starting anything; the Workers
  page shows the memory and how many workers it holds. docs/deploy.md has an 8-core, 16 GB and a 4-core, 8
  GB profile and how to measure one.
- **Retention, confirmed deletes and deletion records.** Each run's owner chooses **Keep the results** (7,
  30 or 90 days; "Until I delete them" only where the server allows it, off by default), can have the raw
  reads deleted when every sample is done, or press **Delete raw reads now**. The server confirms every
  delete of a run, sample, archived run or raw reads with a signed 15-minute token bound to the account, the
  session, the action and what is deleted; a whole run needs its name typed. Drafts are not asked about. A
  no-login run is never deleted from its link: it goes when its time is up. Each delete is recorded (what,
  when, whose run, by whom, as account ids; no sequences, file names or addresses), kept 365 days and
  deleted with the account; drafts are not recorded. Owners see theirs on the Account's **Activity** page,
  superusers all of them at `/admin/audit`; a superuser sets the retention limits at `/admin/settings`, with
  a preview of what a shorter limit would delete. Deleting a run or its samples now removes their annotation
  cache entries unless another sample still uses them (the annotate step records its cache key from 1.3.1,
  so runs deleted before this can't be cleaned up this way). The privacy and guide pages describe it from
  the limits in force; docs/configuration.md and deploy.md step 7 cover the settings and backups. The
  records and token tables fit a phone.
- **API tokens and `/api/v1`, off unless turned on.** `PLASVALIDATE_API` is `off` by default; `approved`
  turns it on for the accounts a superuser switches on, `all` for everyone. Personal tokens on the Account
  page are shown once and stored as a hash, read or read and submit, expiring, revocable at once, at most 10
  an account. Only a Bearer header is accepted, never the cookie or a token in the URL; a token never has
  superuser rights, and others' runs are 404. Requests and uploads are limited per token (429 with
  Retry-After). The API makes a run, uploads its reads, sets its sheet and designs, submits, follows and
  cancels it, and reads runs, samples and their files, `provenance.json` included; it deletes nothing. Each
  sample's deliverables now include `qc.json` (the QC record, `schema_version` 1) beside `qc_summary.tsv`.
  [docs/api.md](docs/api.md) and `scripts/api_example.py` show it in use; SECURITY.md now covers 1.3.x (it
  said 1.0.x) with the access and API model.
- **The limits of detection in every report.** The report's Methods, and the validation report's, carry one
  sentence once a sequence is assembled: "A second plasmid in fewer than about 15-30% of the molecules, or a
  second version of this plasmid in fewer than about 15-50%, may not be detected; a single-base difference
  needs about 22-30% (measured on mixtures of real nanopore reads at 100x to 2,000x)." With the mixture
  checks off it says that no minority was looked for. The ranges, from `validation_engine/limits.py`, are
  1.3.0's LoD95s; a test holds them to the scored table. The stated second-version range leaves out the
  mixed clone (three changes together), which is seen from 5-10% at 500x or more, so that no one reads 5% as
  the limit for a single change. The harness behind them is now in the repository (`scripts/benchmark/lod/`,
  every seed kept): it reproduces the paper's Table 3 cell for cell from the 4,410 archived runs, and reran
  them on 1.3.0 (13b0885) with 720 more runs at 0.5-5%. The limits match the paper's except a mixed clone
  (5-10% from 500x, by the minority-clone check), the 500 bp deletion (20-30%) and the 1.3 kb insertion
  (15-20%); no clean control got a minority-clone WARN and no wrong sequence passed. `thresholds.tsv` lists
  the QC thresholds behind the limits, checked against the code; docs/accuracy.md gives the numbers beside
  the paper's and what changing a threshold needs.
- **Depth tiers made reproducibly.** `scripts/benchmark/thin_reads.py` remakes the depth tiers from
  sha256-keyed reads, nested, with reads over 4 times the plasmid's size not counted towards the depth and a
  manifest that `--check` rebuilds against; `score_tiers.py` scores exact sequences per tier, arm and flow
  cell and how each wrong one was caught, reading each barcode's depth floor where `auto` writes it. The
  1.3.0 results are in `scripts/benchmark/low_depth/RESULTS.md`.
- **LOW DEPTH, sequence likely right: a WARN, not a FAIL.** Below the 60x target coverage, a sample whose
  only failure is the consensus depth, at 0.25 of the target or more (15x), and whose sequence matches the
  supplied design exactly, with no other warning but low depth or low read diversity, now WARNs "LOW DEPTH,
  sequence likely right: read-anchored consensus depth 52x is below the 60x target coverage, but the
  sequence matches the supplied design exactly and every other check passed; a second version or plasmid is
  harder to see at this depth" instead of FAILing. It never applies without a design, with any difference
  from it, with a design checked as a region, with `--min-consensus-depth` given, or with any other warning
  (a possible second version or plasmid, an uncertain homopolymer, a size over 30 kb). On the four benchmark
  flow cells thinned to 100x down to 15x, tuned on two and tested once on the other two, it turned 745 of
  the test flow cells' 878 exact-but-FAIL samples amber (77% at 24x to 88% at 60x) and none of their 55
  wrong sequences (none of 123 with the tuning flow cells: under 2.4% at 95% confidence); nothing changes at
  full depth, at 100x or without a design. Without the design it would have turned 26 wrong sequences amber,
  among them two clones one base short, so it needs one. The evidence is in
  `scripts/benchmark/low_depth/RESULTS.md`; the threshold is `LOW_DEPTH_WARN_FRAC` in `thresholds.tsv`.
- **Container images built offline, not yet published (#18).** The `Dockerfile` has a local build mode that
  installs Medaka's models and pLannotate's databases from a vendored folder checked against
  `packaging/docker/assets.sha256` with no network, puts Medaka's default model set in the image through
  `models fetch` (`MEDAKA_SET` default, all or none), and refuses anything from Anaconda's channels.
  `vendor_assets.py` fills and checks the vendored folder, and refuses while any model's hash is pending (8
  of the 14 have not been fetched yet); `release_image.sh` prints the CPU and CUDA builds, self-tests, the
  Singularity image and the pushes, and runs them only with `--run`. Nothing has been pulled, built or
  pushed: publishing waits on the licence questions in docs/container.md and network approval.
- **An on-site install page and a self-test.** [docs/on-site.md](docs/on-site.md) covers what is supported,
  what a site needs, getting the image across an air gap, running with the network off, retention, backups
  and updating. `selftest` in the image (or `scripts/onsite_smoke.sh` from the host, under Docker with no
  network or from a Singularity image) runs the bundled sample offline and checks PASS, 6,361 bp, the golden
  sha256, at least one feature, no Medaka model downloaded and the version; with `--portal` also
  `/health/ready`. It has passed on a host with the conda environment, not yet inside an image; its CI job
  is switched off until an image exists.
- **Stage times kept in order after the reads are deleted.** Deleting a run's reads after it finished moved
  the first stage's time past every later one, so the report showed those stages at 0 s and, for a run
  without its start marker, a negative total elapsed.

## 1.3.0

- **Primers and a digest for each difference (#14).** In the report's differences table a line under each
  difference opens to a primer pair either side of it on the delivered plasmid ("Primers either side
  (product 603 bp)": each primer 5′ to 3′, its Tm and where it sits) and the enzymes whose site the
  difference makes or breaks, with each version's fragments ("EcoRI cuts the design twice, this clone once:
  3,500 + 2,500 bp vs 6,000 bp linear"). The product is 400 to 900 bp with the difference at least 60 bp
  from each primer; primers are 18 to 25 nt, Tm 57 to 63 °C (SantaLucia 1998 nearest neighbours, 50 mM
  Na+, 250 nM primer) within 2 °C of each other, 40 to 60% GC, a G or C at the 3′ end, no run of 4 of one
  base and a 3′ end found once on either strand; a pair may lie across base 1. The enzymes come from a table
  of 61 common commercial Type II enzymes (IUPAC sites, and Type IIS ones such as BsaI) cutting either
  version 4 times or fewer. When no pair or no enzyme meets these rules the line says so. The design's
  version is the plasmid with the design's bases at that difference. The differences file
  (`differences.tsv`) carries the same in new columns: `primers`, `forward_primer`, `forward_primer_tm`,
  `reverse_primer`, `reverse_primer_tm`, `product_bp` and `digest`. Worked out for the first 50
  differences of a sample. The Compare page gives the same for each difference between two clones (primers
  on the second, enzymes telling it from the first), in its table and its TSV.
- **The clone to pick, starred (#34).** When a run has two or more clones of a design, the closest one gets a
  ★ beside its verdict, with why on hover ("Closest to pA of its 4 clones in this run: matches the design"),
  and opens every clone of that design side by side. It goes to the clones-of-one-design page's first clone,
  so the two never disagree, and only when that clone matches the design (or does but for possible read
  errors) and passed QC otherwise. A clone carrying another plasmid (MIX, or a second plasmid) never gets
  it; nor does any clone when the closest one changes the design, which says as much. It is worked out once
  the whole run has finished, with the other run-level checks.
- **The plate map (#15).** **Plate** on the run page draws the run as a 96-well plate: each well's verdict as
  its colour, its design as a number keyed below (hover a design to light its wells), MIX as a ring and the
  best clone as a star; a well opens its sample's row. Barcode N fills the Nth well down each column, as the
  96-barcode kits' plates are laid out, or along each row (kept in the browser). `/runs/<id>#plate` opens it.
- **Add reads to a sample (#19).** A finished or failed sample's ⋯ menu has **Add reads**: reads from a second
  flow cell or a top-up run go into its own folder beside its first reads (named so they never replace
  them), and it runs again on all of them; if its first reads were already removed, it runs on the new ones
  and the page says so. The new-run page now adds folders up: choose or drop each in turn, and two files of
  the same name in one barcode are both kept.
- **Differences in words in both CSVs (#35).** The reference summary and the results CSV have a
  `what_differs` column ("MYB nonsense Tyr10* (T→G, 99.3%); +A at 4,175 ..."), guarded against formulas.
- **A design's map in the reference library (#33).** Each design has a **Map**: a GenBank design's own
  features at once; a FASTA design's annotated by pLannotate once, in the background (about 10 s), then kept.
- **Compare (#38-#41).** SAME on the run page opens that pair's comparison; Group alike puts a line above
  each design's clones with "Compare these N". Each position on the Compare page, and each changed cell of
  the clones-of-one-design page, opens that clone's report at that base in the read support (`#pos=`; a
  report made before this gets it as it is served). The maps move their labels apart with leader lines,
  draw marks closer than 1% of the plasmid as one ("3-5"), have a key, mark differences in ink rather than
  FAIL red, and each mark is a link to its row, by keyboard too. A comparison has a share link made of the
  two reports' own links: it shows nothing they don't, and stops working when either is reset.
- **Layout.** The run table fits the page at 1280 and 1024 px: long names wrap, the configuration picker is
  narrower, GenBank moved under ⋯, the polishing edits are labelled "polish:" and shown only when there are
  any, the raw reads' time left is shown once in the run header rather than on every row, and the
  difference words take at most two lines. On a phone each sample is a card (name and verdict, then its
  design and files), as on the shared run page, which also uses the page's width now. The run's name is no
  longer shown twice, nor your own email; the cross-check card folds away (and starts folded on a phone),
  with clean blank wells on one line; the nav no longer sticks on a phone; sign-in comes first on a phone.
  The clones-of-one-design page keeps its first columns while the clones scroll, and marks unchanged cells
  with a quiet dot. The Compare page's headings and wording, the lab picker, form selects and card spacing
  are tidied.
- **Accessibility (#16, WCAG 2.1 AA).** Verdict chips and the other green and amber text pass 4.5:1; form
  controls have edges and a focus ring that show (a checkbox's showed nothing); links in running text are
  underlined. The run table sorts from the keyboard and says how it is sorted; the error popup is a dialog
  (focus moves in, Esc closes it, focus comes back); a poll no longer throws the keyboard focus off the
  page; a sample finishing is announced; the Compare bar is out of the keyboard's way when hidden and next
  after its table when shown; the "i" tips and the other-plasmid lists open on focus; every checkbox,
  picker, icon button and file box has a name; a WARN or FAIL's reason is read out with it; form errors are
  announced. In the report, the read support works from the keyboard (arrows move a base and open its counts,
  Shift pans, + and - zoom, a position typed in the search opens its counts too); the QC icons, the map and
  the charts have names; features and runs of one base are buttons; the base letters, feature labels and
  verdict text pass contrast; a live report no longer redraws itself, and loses the focus, on every poll
  when nothing changed; each report's tab is titled with its sample and verdict. A finished report's
  pipeline steps fold to one line, the facts grid has no grey filler, and the header wraps on a phone.
- **One name for checking against a design.** "Compare to a design", "Validate against reference" and
  "Reference validation" are now all "Validate against a design" (Compare is for two clones).
- **No lab advice.** "Confirm by Sanger" (Compare, the consequences summary) and "picking another avoids
  it" (guide) are gone: the copy says what the reads show. The check now covers every template, the run
  page's script and the comparison code.
- **#23 closed:** the Clair3 backend it asked about was removed before 1.0.
- **A container image and a Bioconda recipe (#18), not yet published.** A `Dockerfile` builds an image
  from `environment.lock.yml` with both command lines, CPU-only Medaka and its models, and pLannotate's
  databases (or without them, for a volume); `packaging/bioconda/meta.yaml` is a `noarch: python` recipe for
  v1.2.5. [docs/container.md](docs/container.md) has the build and run commands and the licence questions
  to settle first. The recipe was built and tested with conda-build; the image has not been built yet.
- **The paper's benchmark numbers, from the run files (#17).** `scripts/benchmark/paper/` works out every
  count, sign test, wall time and CPU-hour figure in the paper's Results from the tools' outputs and checks
  each against the manuscript and the benchmark notes: 175 of 193 quoted numbers match, 6 differ (rounding
  in the notes, one cross-check share and p12's "20 further differences") and 12 rest on files not kept. A
  provenance manifest gives the dataset's flow cells, run IDs and basecalling models, the sha256 of its 776
  read files and of every output a number comes from, each tool's version and the command lines;
  `provenance.py verify` checks it. A `.zenodo.json` is ready for when the journal approves; nothing is
  deposited.

## 1.2.5

- **Every clone of one design side by side.** A design's name in the run page's Reference column opens every
  clone of the run checked against it: a column per clone, numbered closest to the design first with why in
  words ("matches the design", "1 change: AmpR missense Leu70Phe (G→A, 100.0%)"), and a row per difference
  any of them has from the design, by the design's position. Each cell says "as designed", gives the clone's
  change with the share of reads behind it, or marks a possible read error. Closest first means: no change
  that alters a protein or a regulatory element, then the fewest changes, the fewest possible read errors,
  the better verdict and the most reads. It orders the clones; it isn't a QC verdict. The table downloads
  as TSV.
- **Compare two runs' clones, from a bar that appears.** The Compare button in the run toolbar is gone: tick
  any two samples, in one run or in two on the console, and a bar at the foot of the page offers "Compare
  clone_A and clone_B?" (or says why they can't be: a blank well, a sample not finished). Two runs' samples
  open at `/compare`, each sample's run checked for access on its own; the cards name each run.
- **The run page gives each difference's bases and the reads behind it (#37).** "MYB nonsense Tyr10*
  (T→G, 99.3%)", "+A at 4,175 in a run of 25 A (10.4%)": the reference's base, the clone's and the share of
  reads carrying the clone's version, so a mixed clone shows as one (55.0%). An insertion or deletion whose
  reads weren't measured shows no share. As before, a check made before this release says only how many.
- **Compare, fixed.** When one clone came out on the other's other strand, an insertion's or deletion's bases
  were shown as their reverse complement. The summary gave the second clone's positions while the table gave
  the first's; both now give the first's. A clone under half the other's length is a different plasmid
  whichever way round (Swap gave another answer). One difference in 25 kb is "99.99% identical", not
  "100.00%". What a long deletion removes is named. An edited alias, or a design annotated since, is no
  longer shown from a kept comparison. A feature both annotations have under different names ("Amp(R)",
  "AmpR") is drawn once, and map labels at the edge are no longer cut off.
- **Compare, more.** Each difference gives each sample's reads and depth ("99.4% of 500 reads"), the first
  clone's measured as the second's are, so at a homopolymer's length too. The summary names at most three
  changes, then "and N more"; it says which clone matches a shared design, and how much of one has no
  match in the other. The page prints as a page for a lab notebook, and its table scrolls on a phone.
- **A release's script and stylesheet are fetched afresh (#36).** After 1.2.4 was deployed a browser kept
  1.2.3's `console.js` and `app.css`, whose live update drew the old run table until a hard reload. Every
  link to them now carries the version.

## 1.2.4

- **Compare two clones side by side (#25).** Tick two samples on the run page and press **Compare**. The page
  says whether their delivered sequences are identical ("identical (6,361 bp)"), how far apart they are ("differ
  at 2 positions (99.94% identical): AmpR missense Ile125Arg; −AAG at 3,200") or that they are different
  plasmids (under half aligning). Each difference is listed with its place on each clone, the change, the
  feature it falls in, what it does (the codon and amino-acid change, a frameshift, what a long deletion
  removes) and the share of each sample's reads behind it; both maps are drawn with the differences numbered,
  and a row lights up on both. The differences download as TSV and both sequences as one FASTA. The clone with
  the better verdict is the frame of reference; **Swap** turns them round. It is the design check's own
  comparison (circular-aware, on either strand) with the other clone where the design stands, and changes no
  verdict. A blank well, or a sample that didn't finish or assemble, can't be compared, and the page says why.
  For whoever can view the run; kept with the run's results and worked out again after either sample is
  re-run. The reads behind an insertion or deletion outside a homopolymer are not given: a sample's reads are
  not kept after its run (#7).
- **A FASTA design is annotated, and a long deletion says what it removes (#13).** A design uploaded as GenBank
  named the user's own features; one uploaded as FASTA brought none, so a deletion that took out most of AmpR
  was "861 bases missing here that the reference has", with no name. A FASTA design is now annotated with
  pLannotate once per sequence (kept in the same cache as the samples), and the design's features, its
  GenBank's or pLannotate's, are put on the clone and come first in naming where a difference falls. This now
  happens during the run as well as in the validation report (which annotates only the designs it uses, not
  every design of a set). A deletion of 30 bases or more, or one that takes a whole feature out, is named by
  what it removes: "−861 bp at 3,500 removing AmpR" on the run page, "removes all of AmpR (861 bp) from the
  design" in the report. pLannotate's names on a design are given plainly, with where they came from on hover.
  The differences file gains a `removes` column.
- **Each sample's differences on the run page.** With references, the Reference cell gave only "2 differences".
  It now gives the most serious in a few words ("MYB nonsense Tyr10*", "+A at 4,175 in a run of 25 A"), "+1
  more" for the rest and every one on hover, most serious first (a broken protein, a changed one, another
  feature, a silent change, one between features). One where nanopore reads often go wrong (a long run, a
  methylation site) ends "(may be a read error)", so a clone can be chosen at a glance. The shared run page
  shows the same. A check stored before 1.2.4 still says how many; a re-run gives the words.
- **Group alike.** A button beside the reference summary puts the samples checked against the same design
  together and, within each design, the clones carrying the same changes: those matching the design first,
  then the largest set of clones alike. A possible read error is left out of what makes two alike. Press it
  again, or sort a column, for the usual order.
- **A narrower run table.** Deliverables keeps Report, FASTA and GBK in the row and puts Export (zip), Validate
  and Copy link under **⋯**; the results' time left is shown once in the run header instead of on every
  row. The recovered size is the consensus length alone: the sizes a long homopolymer's reads allow (±3)
  are the homopolymer check's to report, and stay in the results CSV. Column headings, the verdict pill and
  the reference line no longer wrap.
- **A stretch is never put down to the reads.** An insertion or deletion of more than 3 mixed bases was
  marked a likely read error when a homopolymer or a methylation site sat at its edge (an 861-base deletion
  was "in a run of 6 T"); nanopore reads miscall a base or a few, or a run's length. A sentence (the QC
  reason, the report) spells out a change's bases only up to 20; the differences table and downloads keep them
  all.
- **Browser tests for the upload retry and a saved report's FASTA (#21).** The upload pages' retry
  (`pvSendFile`) runs in headless Chrome against a scripted server: a first-try success, empty 400s from the web
  server in front, the portal's own refusal (not retried), a 502, a dropped connection, one that never comes
  back (paused for Resume after six tries) and a cancel. A report opened from a file makes both strands' FASTA
  correctly.

## 1.2.3

- **The read support's search finds what is shown, as you type.** It needed four or more bases (three gave
  only a small "4 or more bases", and the arrows did nothing), searched the other strand too (CCCC found the
  GGGG shown on screen, as "(other strand)"), and waited for Enter or an arrow. It now searches from one base,
  a moment after the typing stops, and goes to the first match, so a single match is shown without a press;
  it finds the plasmid's sequence on the strand drawn and, with a reference, the reference's line as drawn
  (its own base at a substitution, marked "(reference)"). The arrows are greyed when there is nothing to step
  through, Esc clears the box, and Ctrl+F (Cmd+F) after a click on the map or the read support goes to the
  box; elsewhere it is the browser's own find.
- **A reference that covers nearly all of the plasmid no longer "covers only 100%".** A reference checked as a
  region (marked as an insert, or under half the plasmid's length) said how much of the plasmid it covered as a
  whole percentage, so one a few bases short read "the reference (7,670 bp) covers only 100% of the plasmid;
  ... the rest of the plasmid was not checked". Near the whole plasmid it now gives one decimal ("covers 99.6%"),
  then "covers all but 3 bp of the plasmid", and "covers the whole plasmid, checked as an insert" when nothing is
  left; the part not checked is given in bp, and "only" is kept for a reference under 95% of the plasmid. The QC
  reason, the report's reference panel and its match row all say it the same way.
- **A deletion against the reference shows as gap columns in the zoomed-in read support.** The bases the
  design has and the delivered plasmid lacks were an amber mark between two bases, with the bases only in its
  tooltip. The viewer now opens a column per missing base there, as an alignment does: the plasmid's row shows
  `-`, the reference's row its bases in white on amber boxes, and the share of reads as here (the differences
  table's, e.g. 100%) sits over the gap, with both shares on hover. The read traces drop to the floor across
  the gap and resume after it. The ruler keeps the plasmid's numbering (the gap columns get none); a click on a
  base, search, panning and the map keep the plasmid's positions, and a click on the gap gives the deletion's
  details. The legend matches; an insertion keeps its look and the zoomed-out view its tick (#31).
- **A redeploy from the Workers page leaves the code readable, and the card says how far a failed one got.**
  The first real Redeploy (1.2.1 to 1.2.2) took the site down: the redeploy unit in `docs/deploy.md` set
  `UMask=0027`, so the `git pull` wrote every changed file without read access for others, and the portal's
  user couldn't import the new code. `redeploy_requested.sh` now runs `redeploy.sh` under umask 022 whatever
  the unit says (the state directory's 0750 keeps its status and log private), and the unit in the docs says
  `UMask=0022`. After the pull, `redeploy.sh` checks the service's user can read the checkout; if not, it
  gives it read access again (`chmod -R o+rX`, as a clone has) and says so, and if that isn't enough it stops
  before starting the service, with a message saying why. A failed redeploy's card said "Unless the log says
  otherwise, the service was left running the code it had", wrong once the service was stopped. The status
  now records whether the service was stopped, the pull went through and the site answered, and the card
  says, for example, "It stopped after the pull: the checkout is on 8251d75 and the site didn't start".
  `THIRD-PARTY-NOTICES.md` lists the web packages at `environment.lock.yml`'s versions (FastAPI 0.162.0 and
  the rest raised in 1.2.1) (#32).

## 1.2.2

- **`--ensemble` is no longer offered in the help.** `python -m validation_engine --help` listed it as
  experimental, but it isn't implemented: it logged a warning and ran the standard path. It is now left out of
  the help, and still accepted, so scripts that pass it keep running (#20).
- **A hang-up the moment a drain suspends the workers resumes them.** `plasvalidate drain` resumes the workers
  on any way out but a drained queue, but a hang-up (or Ctrl-C) that arrived once Redis had the suspension and
  before the call returned was raised outside that guard, and left every worker suspended until someone typed
  `plasvalidate resume`. The window is short, but the queue-drain test hit it under load: its hang-up test
  failed once in a full parallel run. The suspension is now inside the guard. The real-queue tests also no
  longer hang when something goes wrong: each has an overall limit of 3 minutes, their clean-up stops the RQ
  worker and its job instead of waiting on them, each test's Redis listens on a socket in its own folder (a
  free TCP port could be taken by a test running beside it), and the worker runs without RQ's scheduler, as
  the portal's does (#22).
- **With references, a sample that doesn't assemble fails "not assembled" again.** The step that picks a
  sample's design (new in 1.1.0) read the polished plasmid without checking polishing had written one, so with
  references a sample with too few reads to assemble (a 5-read blank uploaded without a sample sheet marking it
  as a negative control, on the portal) ended as an error, `FileNotFoundError: .../09_polish/<barcode>.fasta`,
  and the Errors page logged it. Nothing passed wrongly. It now skips the pick when there is no plasmid, and
  the sample gets the same FAIL and reason as without references ("not assembled: too few reads ...") (#27).
- **The SAME label says how close two samples' plasmids are, not that they are the same.** It groups samples
  whose plasmids differ at no more than 0.1% of their bases, and said "barcode01 and barcode03 carry the same
  plasmid (6 bases apart)"; but two clones 6 bases apart are different plasmids (in a live test barcode03 was
  barcode01's plasmid with four planted differences). It now says "barcode01 and barcode03 differ by only 6
  bases (99.91% identical): possibly the same plasmid, or a mix-up between wells", "differ by up to" for three
  or more, and "have identical plasmids" only when no base differs. The SAME flag's hover and the QC table's
  `same_plasmid_as` column ("differs from the plasmid of barcode03 by only 6 bases (99.91% identical): ...")
  and the guide follow. The identity is the share of the plasmid's length alike, to two decimal places, never
  shown as 100.00% while a base differs (the group's uses its shortest plasmid). The threshold is unchanged. A
  run whose labels were made before keeps its old group line until they are made again (re-run, or clear or
  remove a sample), and its hover gives the bases without the identity (#29).
- **The Deploy card's log is plain text, and a disabled Redeploy button looks disabled.** `redeploy.sh` colours
  its headings and warnings for a terminal, and the card showed the codes as text
  (`[1;36m==> Checking the checkout ...[0m`); the log is now shown without them. While a redeploy was asked for
  or running, the Redeploy button was disabled but looked exactly like an active one (the server already
  refused a second request). Every disabled button on the site is now greyed, with a not-allowed pointer and no
  hover change, and the Redeploy button says on hover that a redeploy is already asked for or running (#30).
- **A report without a reference keeps its reference strip, with dashes.** With a reference, the top of a
  sample's report shows five boxes (Reference, Identity, Differences, Size vs reference and Reference check);
  without one it showed only "Not checked against a reference", and the rest of the strip was empty. The five
  boxes now always show: without a reference each value is a muted "-", and the Reference box says "No
  reference given", what a PASS means, and how to check it (add designs when you set up a run, or compare it to
  one afterwards). A comparison made afterwards fills them, its size left as a dash, and a reference that
  didn't match or couldn't be used gets the dashes too. The saved report and the shared (`/r/`) view draw the
  same strip; the portal's views keep the Compare to a design link beside it (#28).
- **A difference from the reference stands out in the zoomed-in read support.** At a substitution the
  reference's base sat on a faint red box, easy to miss among the traces. It is now in white on a solid red box,
  and a light red band runs down that column through the traces. A base the reference lacks is a white dash on
  a solid amber box with an amber band, and the mark for bases only the reference has is larger, with a narrow
  amber band between the two bases, so every difference reads at the same strength. The legend matches; the
  zoomed-out view is unchanged.
- **A sample sheet or reference file can be dragged onto its box.** The reads box took a dropped folder or
  files, but the sample sheet and reference boxes only opened a file chooser. On Register a run, the no-login
  upload on /demo, the configure screen's References and Sample sheet cards, the References page and Compare to
  a design, a file
  dropped on one of them now fills it as choosing it does, so the sample sheet's barcode check runs as before.
  Each takes the types its chooser offers (CSV for a sheet, FASTA or GenBank for references) and several files
  where it takes several; a file of another type is refused with a message under the box ("notes.docx can't go
  here: this box takes .csv files"). The box is lit while a file is over it, as the reads box is (#26).

## 1.2.1

- **Redeploy from the admin page.** The Workers page has a Redeploy button, with the running version and
  commit, the redeploy's progress, its result and the end of its log. The website only leaves a request; a
  root-owned systemd path unit on the server runs `scripts/redeploy.sh` as the checkout's owner, the same as
  over SSH (regression check, drain, upload wait, pull, restart). The units are set up once ("Redeploy from the
  admin page" in docs/deploy.md); until then the page says nothing has picked the request up.
- **An error log for admins.** A new Errors page (linked from the Workers page, with the last 24 hours' count)
  lists every error the website and the pipeline workers log, with where it happened and its traceback, beside
  the samples whose pipeline job failed, linked to their run. Kept for 30 days (at most 10,000), with passwords
  in addresses masked; the privacy page says so.
- **Authlib raised to 1.9.1, and the web tier's pinned versions with it.** An audit of the pinned Python
  packages found 7 known vulnerabilities in Authlib 1.7.2, the GitHub sign-in library (fixed in 1.8.0 to 1.9.1).
  They are in parts PlasValidate doesn't use (signed-token checks, OpenID ID tokens, server-side grants) or in a
  URL check on its fixed redirect address, so the risk was low, but the lowest version allowed is now 1.9.1.
  The lock file's other web packages move to the newest versions the full test suites pass on (FastAPI 0.162,
  Starlette 1.7, Uvicorn 0.54, Gunicorn 26.2, SQLAlchemy 2.0.55, RQ 2.12, redis-py 8.1 and three smaller ones);
  with every dependency installed, the audit finds nothing else. The engine's pins (mappy, pyabpoa) and the
  pipeline's tools stay at the versions the benchmark ran with.
- **The regression panel finds the pipeline's tools from an operator's shell.** `redeploy.sh` runs the panel
  with the service's Python, called by its full path, and the shell it runs from usually has no conda
  environment active: minimap2 and Flye weren't found, the bundled sample failed, and the redeploy would have
  stopped. The panel's runs now put that Python's own bin folder first on PATH. Found deploying 1.2.0.
- **`scripts/redeploy.sh` can be run as the deploy guide says.** It was stored without its executable bit, so
  `./scripts/redeploy.sh` gave "Permission denied" (`bash scripts/redeploy.sh` worked). Found deploying 1.2.0.
- **The configure screen's file pickers line up.** The references and sample sheet boxes took the text fields'
  height and padding and their buttons wrapped onto two lines; each picker now sits on one line with its button,
  every "Choose file" button is in the site's style, and the saved-set list matches the other lists.

## 1.2.0

Blank wells, a second plasmid named, minority clones and repeat arrays checked, labs, account and upload
reliability, and the 1.2 review's fixes. Checked on the benchmark: all 768 runs (384 sup, 384 hac, no
references) give the same sequences as 1.0.2; the only verdict and reason changes are the ones described below
(barcode11 and barcode17 on FBC24981 say what their second plasmid is). The 16-sample regression panel matches
its golden values on the released code.

- **Report a bug.** The guide has a Report a bug section (linked from every page's footer and from the contact
  page), and the README one too: a GitHub bug report (public, so without sample names, share links or
  unpublished sequences) or an email with "Bug" in the subject, what to include, and security problems to
  SECURITY.md.
- **Blank wells** (1.2 #42). A well with no template DNA was judged as a sample: a clean blank failed as "no
  sequence", like a failed sample, and a contaminated one could assemble another sample's plasmid and pass. The
  sample sheet's `type` column (EPI2ME's: `negative_control` or `no_template_control`), or the portal's **blank
  well** box on the configure screen, now marks a blank. It is not assembled: its reads of 1 kb or more are
  matched against the run's plasmids once every sample has finished, and it FAILs when one of them makes up at
  least 25 of its reads and 5% of a typical sample's plasmid-length reads ("negative control: 300 reads of 1 kb
  or more are barcode24's plasmid (...), so the blank is contaminated"). A blank picks up stray reads in
  proportion to the run's yield, so the line grows with the run. It WARNs when stray reads add up to the line
  without one plasmid doing so, or when its reads match none of the run's plasmids, and PASSes otherwise; a
  blank is left out of the bleed level the cross-check judges samples by. There is no real blank in our data, so
  it was tested on made-up ones beside 8 samples of FBC27848: 300 of barcode24's reads FAILs; 2 stray reads from
  each sample, or 3 reads in all, PASS; 8 from each WARNs; 300 reads of a plasmid from outside the run WARNs.
  The 8 samples' verdicts don't change. A blank whose reads match none of the run's plasmids WARNs whatever they
  are, and says how many map to E. coli (host DNA) and how many don't. How much a clean blank picks up was
  checked on two real 96-barcode runs: their 41 unused barcodes, which only receive mis-assigned reads, held 0 to
  7 reads each, where the samples held thousands, well under the 25-read floor. The command line's copy of
  a sample sheet whose barcode names it normalises (`sample_sheet.used.csv`) now keeps the reference and type
  columns; it dropped the reference column before.
- **A sample holding two plasmids says what the second one is** (1.2 #42). Over the 10% line the sample failed
  as "not a single plasmid", naming at most the run's samples whose plasmid its reads matched. The reads of 1 kb
  or more that the delivered sequence does not explain (less any that map to E. coli) are now assembled as a
  sample of their own, `<barcode>_2`, with its own QC, and the reason gains a clause: "the reads this sequence
  leaves assemble into a 7,219 bp plasmid, barcode24's plasmid with 3 bases different", and with `--references`
  the closest design. The verdict does not change. On the benchmark, barcode11 and barcode17 are the only samples
  over the line, on all four flow cells, sup and hac: barcode17's second plasmid is 3 bases from barcode24's on
  every sup flow cell (the reads left over carry those 3 differences at 95-99%), and barcode11's is barcode21's,
  1 base apart. On hac FBC27848, where barcode11 delivered barcode21's plasmid, the reads it left assemble into
  its own design exactly. No sequence or verdict changes; the step takes 25-95 s on a sample over the line and
  none elsewhere. The assemblies are in `16_second/` and `run_second_plasmid.tsv`, the QC column is
  `second_plasmid`, and `--no-second-plasmid` turns it off. On the portal the sentence names the run's plasmid
  too (it is found once every sample has finished), the sequence is a download (`<alias>.second_plasmid.fasta`,
  linked from the sentence in the report and on the run page, and in the export), and the run page lists every
  sample's second plasmid under the cross-contamination card.
- **Repeat arrays are checked read by read.** A run of 3 or more near-identical units of 30-1000 bp (an ELP, gRNA
  or TALE array, lacO) is where an assembly gains or loses whole units, and per-base support can't see it: every
  read agrees with every unit it covers. Each such array in the delivered sequence is now measured in every whole
  read across it, and QC warns when fewer than a fifth of those reads carry the sequence's number of copies, or
  when fewer than 10 reads span it. (Over a long array reads run short: the exact 76-copy p12 had a third of its
  reads one copy short and a quarter at its number, so "most reads carry another number" would wrongly warn.) On
  the held-out ELP plasmids, p10 (33 copies delivered, 32 designed; no read at 33) now warns; the exact ones don't. None of the 96 benchmark designs has an array, and nothing changes there.
- **A deletion in part of the molecules of a small plasmid is seen more often.** On a plasmid under 4 kb, a read of
  a molecule lacking 0.6-1.3 kb aligns its longer side and leaves the other unaligned and unsplit, so the deletion
  had no signature. A read's unaligned end of 150 bases or more is now mapped again on its own; in the
  limits-of-detection runs an 800 bp deletion in 30% of the molecules was found in 23 of 24 runs (17 before), and
  at 20% in 11 of 24 (6 before). Nothing changes on the benchmark.
- **A minority clone is a warning** (issue #1). The mixed-clone check fails a sample only when the second clone
  reaches about 20%, so a colony holding a few percent of a second version passed. An exact co-segregation test
  now looks for differences that travel together on the same reads more often than read errors do, and a sample
  it flags (p of 0.001 or less, 2 or more sites, 3% or more of the molecules) gets a WARN "possible minority
  clone", with the share and the positions. In the limits-of-detection runs (3 clones, 500x and 2,000x, sup and
  hac) it flagged a 5%, 10% and 15% mixed clone in all 36 runs each and 2% in 5 of 35, and no clean control
  (0 of 33); on the benchmark it flagged none of the 768 samples, so no benchmark verdict changes. Its numbers
  are in qc_summary.tsv (`coseg_p`, `coseg_fraction`, `coseg_sites`) and the heterogeneity summary (with
  `coseg_flagged` and `coseg_positions`). A sample with a minority takes longer (about 1.5 to 3 minutes instead of
  30 seconds), as the test draws more resamples; a clean one takes the same time.
- **A second plasmid near the 10% line is a warning, not a failure, at any depth.** From 50 plasmid-length reads
  the share was read flat against 10%, so a clean clone carrying a small second plasmid (barcode26, 8.5%) crossed
  the line on about one draw in seven. A second plasmid is now called only when even the low end of its share's
  95% interval is above 10%, at every read count from 25; above the line but not clearly, the sample WARNs
  ("too close to the 10% line to be sure"). In the limits-of-detection mixtures, an unrelated plasmid at 10-13%
  of the reads now WARNs; from 15% it FAILs as before. On the benchmark nothing changes.
- **How many samples fit on a flow cell.** The guide has a calculator: expected yield, largest plasmid, the share
  of bases in plasmid-length reads, the depth to aim for and how lean the leanest barcode runs give the number of
  samples per flow cell (at most 96). Below 60x every sample still FAILs: on the benchmark thinned to 50x and
  30x, 4 sequences one base off the design failed on depth alone, so a softer "low depth" state would have
  let them through.
- **An insert is named in its backbone.** With a set of one backbone and a library of inserts, the bare backbone
  (lacking the insert's bases) always ranked before a perfectly matching insert, so the clone failed against the
  backbone and its insert went unnamed. The insert is now chosen when the backbone matches the plasmid with that
  insert cut out; the backbone and its differences outside the insert are recorded, and the reference summary says
  "insert in pBB". The plasmid is still rotated to the insert's start, as before.
- **An upload whose connection keeps dropping pauses instead of being thrown away.** A dropped file used to be
  retried twice (after 2 and 5 seconds), and then the whole upload was cancelled, deleting every file already sent
  (16 Oct: 413 files, 47 minutes). Now every file waits out a drop together for about 2 minutes (5 retries), then
  the upload pauses, showing how many files are saved, with **Resume** and **Discard**; only Discard deletes. The
  server records each file it keeps, so Resume sends only the rest, one file at a time until one gets through. The
  page remembers a paused upload, so after a reload or a closed tab it offers it back: choose the same folder and
  press Resume, within the 6 hours an unfinished upload is kept. The same applies to the upload without an account.
- **A redeploy no longer cuts off uploads in progress.** After draining the queue, `scripts/redeploy.sh` refuses
  new uploads (the page says the portal is being updated) and waits up to 10 minutes for the uploads in progress
  to finish before it stops the service; new uploads are allowed again once the new code answers (or after 30
  minutes on their own). New command: `plasvalidate uploads pause|wait|resume`. The part file a cut-off file
  leaves behind is removed when its upload is registered, and hourly once it is an hour old; it used to stay and
  count against the quota.
- **Deleting a reference set keeps the validation reports made with it.** They were deleted with the set, on runs
  long finished, and the confirmation didn't say so. A finished validation now keeps the design's name and length and
  the set's name, and its report and downloads still open; the list marks the set "(deleted)".
- **The same designs reuse one reference set.** Each upload with designs made a new set, so uploading the same designs
  with every run filled the account's 100 sets with copies. Designs identical, by name and sequence, to a set the
  account already keeps now use that set, on New run and on the configure screen.
- **An Account page: change your password, or delete the account with all its data.** The privacy page promised
  removal on request, but an account could only be suspended. The new **Account** page (your email in the top bar)
  changes the password (other devices are signed out), signs out everywhere, and deletes the account with every run,
  report, upload, validation report, reference set and configuration it holds. Administrators have a Delete button
  for a removal request, and `plasvalidate delete-user EMAIL` does it from the shell.
- **Hardening.** Signing out everywhere now ends every session of an account (a ban does too); an install can make
  administrators sign in with GitHub only (`PLASVALIDATE_ADMIN_GITHUB_ONLY`); **Reset links** on the run page makes new
  links for a run and its reports and the old ones stop working. The deploy guide adds NGINX rate limits under the
  portal's own. CI pins its actions by commit, Dependabot watches them and the Python packages, and a job installs
  and audits the versions environment.lock.yml records.
- **Public numbers from the cold-cache timing.** The speed was quoted from a warm-cache run (20.8 min, "about 16
  times"); the README, the accuracy notes, the guide, the landing page and the graphical abstract now give the
  cold-cache figures (21.6 min and 3.6 CPU-hours for all 384 samples, about 15 times faster than EPI2ME). The
  configurations page counts "372 of 376 scored samples". The numbers live in one file, checked by a test.
- **The front door shows references.** The landing page says you can add your designs and each clone is checked
  against the closest, with every difference and what it does. The example report is now checked against its design,
  given one changed base on purpose (in AmpR) so it shows how a difference is reported (a missense change, Leu70Phe),
  with its validation report, the design and differences downloads and the reverse complements; the demo page
  explains the planted base. A portal GenBank's description now includes its QC verdict (it was left out).
- **A GenBank reference's own features are used.** A reference uploaded as GenBank was reduced to its sequence, so
  what each difference does came from pLannotate alone, and a change in your own gene that pLannotate doesn't know
  came out "between features". The reference's features are now lifted onto the clone through the alignment and used
  first ("myGene: silent, codon 50 GGC→GGA still Gly"); the validation report says where a name comes from your
  GenBank, offers the reference's own GenBank as a download, and the marked GenBank carries its features. The command
  line's `validate` does the same with `--references` GenBank files.
- **The command line does what the portal does with designs.** A sample sheet's `reference` column chooses each
  barcode's design (or `none`) on the command line too. `validation-engine validate --run OUT --barcode BC` writes the
  validation report (what each difference does, against the runner-up design too) from a finished run, with the same
  code as the portal. An export with differences adds `<alias>.consequences.tsv` (codon, amino acid, HGVS, the
  reads), and `auto` with references writes `reference_summary.tsv`, the portal's summary columns.
- **The run's share page shows what the run page shows, and says why.** Each sample now has its configuration,
  expected and recovered size, reference, status with the reason for a WARN or FAIL (or its place in the queue), time,
  and its report, FASTA, GenBank, export and link, under the run's counts, with **Export all** for the whole run. An
  error is said in plain words with what to do ("A read file is damaged or isn't a FASTQ: export the reads again..."),
  the raw text under Details, on the share page and in the console. Nothing on the share page changes the run.
- **Share a run's validation reports.** A signed-in run's share links never reached its validation reports, so a
  core facility couldn't pass them on with the results. The run page now has **Share validation reports with this
  run's links** (off by default): turned on, the run's link and each report's link open the samples' validation
  reports and their downloads, read-only. Making a report or a new comparison stays the owner's.
- **Report polish.** The checks table no longer shows a green "Identity ≥ 99%" beside a failed "Matches the
  reference": the identity is part of that row ("1 difference · identity 99.98%"). The reference summary says
  "Differences", with how many are likely read errors. The header gives the client, the date the run finished and the
  PlasValidate version, and a **Print / PDF** button prints the report without its buttons, tables kept whole.
  Opened as a saved file, a report in a run's export links to the files beside it, and a report on its own offers
  the sequence and its reverse complement as FASTA. Plasmid map labels no longer print over each other, and the
  assembly report and the validation report read codons with one translator.
- **A report checked against no reference says so.** It showed a green PASS with nothing about what it meant; it now
  says "Not checked against a reference: a PASS means the reads support this sequence, not that it is your design",
  with **Compare to a design**. A comparison made afterwards used to leave the report saying no reference was
  supplied; the report now shows it (the reference, identity, differences and verdict) and links to its validation
  report, also in a downloaded or exported copy.
- **Each GenBank is named after its sample.** pLannotate names every record "construct" with an empty definition, so
  96 clones imported into Benchling or Geneious were 96 records called "construct". The delivered GenBank (and its
  reverse complement and the validation's marked copy) now has the sample's LOCUS name and a DEFINITION giving the
  alias, the PlasValidate version, the QC verdict and the reference with its identity, plus a COMMENT saying how it
  was made.
- **A poly-A tail at base 1 is measured.** A plasmid with no origin starts at its longest A or T run, and runs at
  base 1 or the last base were never measured, so exactly the tail users asked about was missing from the report's
  homopolymer table and the size range. A run at or across base 1 is now measured read by read and listed ("across
  base 1"); QC doesn't judge these runs yet, so no verdict changes.
- **A long run's length the reads can't settle is a warning, not a difference.** Any difference from the reference
  FAILed, even an extra or missing base in a 24-A tail whose reads spread over 22 to 28, so clones that came out at
  23 or 25 failed "Identical? No" while a fifth of their reads showed the design's length. An insertion or deletion
  in a run of 8 or more of one base where at least 15% of the reads show the reference's length is now a WARN, "run
  length unresolved, consistent with the reference", counted on the run page as "matches apart from a run length the
  reads can't settle". A clone whose reads mostly show another length still FAILs.
- **"Named for pA; closest is pB".** Checked against the closest of several designs, a mislabelled clone or a
  swapped tube read "identical to pB" with nothing to say it was meant to be pA. When a sample's alias names another
  design (as a whole word) than the one it is closest to, the reference check now warns, the run's tally counts it
  as differing, and the report, the run and share pages and the reference summary say "named for pA". **Validate**
  also lists each design, to validate a finished sample against one chosen design rather than a whole set.
- **A results CSV for every run, and validation reports in exports.** **Results (CSV)** on the run page and the share
  page gives every sample's status, verdict and reason, the plasmid's size and size range, other plasmids in its
  reads, a sample with the same plasmid, and its reference check (the reference summary came only with references,
  and without the reason). A sample's export now holds its validation reports with their differences CSV and VCF,
  and a run's export adds `results.csv` and an `index.html` linking each sample's report.
- **Sample sheets and reference sets on the configure screen, and without an account.** **Replace sample sheet** on
  the configure screen applies a new sheet as if the run had been registered with it (a forgotten or mistaken sheet
  meant uploading again). The upload without an account takes a sample sheet too (barcode, alias, approx_size and
  reference columns). **Add to this set** adds designs to the run's reference set instead of replacing it.
- **The upload pages check a folder before sending it.** Both pages total the files, barcodes and gigabytes chosen
  and say, before anything is sent, when they are over a limit (without an account a 6 GB or 97-barcode folder used
  to be refused only once it had been sent). Reads in `unclassified` are not sent, as they are never processed.
  With a sample sheet, New run offers to leave out the barcodes the sheet doesn't list, which used to be sent and
  then dropped. During an upload the page asks before it is left, keeps the screen awake where the browser allows,
  and shows MB/s and the time left. The guide has a new **Large uploads** section.
- **The console links back to an unsubmitted upload.** An upload registered but not yet submitted from its configure
  screen (a closed tab, a crash) had no link to it anywhere until it was removed 12 hours later. The console now
  shows "You have an unsubmitted upload" with **Continue to configure** and when it will be removed. The configure
  screen no longer says that leaving discards the upload; only **Discard & leave** does.
- **Housekeeping keeps going when Redis is down.** The watchdog (stall reaping, the upload sweep and the retention
  purges the privacy page promises) ran only on the web worker holding a Redis lock, so with Redis down none ran
  it; a lock file in the data directory now stands in. A job it stops gives back its scratch space (RAM by
  default) at once, and scratch with no queued or running job behind it is removed after an hour idle.
  `/health/ready`, asked from the host itself or with `PLASVALIDATE_HEALTH_TOKEN`, also reports the pipeline
  workers, the oldest queued barcode, disk use and the watchdog's last pass, with a warning for each problem.
- **Less work for the web server.** The storage quota is worked out once when an upload starts, not by walking the
  account's whole storage for every file (which also held up every other request on that worker); what other uploads
  add at the same time counts against it, so two uploads at once can no longer each fill the quota. A reference
  file is parsed once, as it arrives, not again with every later one. The console asks only for the runs on its
  page, every 1.5 s while something is queued or running and every 15 s otherwise, and stops while its tab is
  hidden; its summary line now counts submitted runs only.
- **A dropped upload says what happened.** A file whose connection dropped left a bare traceback in the log; it is
  now one line with the session, the file, how many of its bytes arrived and how long it took. The deploy guide's
  NGINX configuration logs each request's time, length and connection, and gives the upload routes a 5-minute body
  timeout (the default is 60 s) with their own info-level error log.
- **A problem you can fix no longer throws away an upload.** The sample sheet is read the moment it arrives, so a
  typo in it is said before any reads are sent. When registration hits a fixable problem (the sheet names none of
  the uploaded barcodes, a bad cell), the reads are kept and New run offers **Replace sample sheet** and
  **Register again** (or Discard); an abandoned upload goes with the 6-hour sweep. A flat folder holding two samples
  is refused at the second sample's first file, not after the whole upload. Without an account, a refusal because
  your earlier run is still going keeps the upload and offers **Try again**, and the `unclassified` folder no longer
  counts towards the 96-barcode limit.
- **Safer deploys and real backups.** The portal now refuses to start, naming the columns, when its database lacks
  a column the release needs (an ALTER that failed used to be only logged and surfaced later as errors); a test
  upgrades a 1.0.3-shaped database. `scripts/redeploy.sh` snapshots a SQLite database beside itself
  (`db-pre-<commit>.sqlite`, the last 5 kept) before updating the code, and waits on a new `/health/ready`
  (database with this release's columns, and the queue) instead of a page. `scripts/backup.sh` makes a nightly,
  integrity-checked, compressed copy, optionally encrypted and copied to the lab NAS, deleted after 30 days; the
  deploy guide gives the systemd timer and a monthly restore check.
- **Nothing that names a person or a machine gets into the repository.** A handoff note naming clients' IP
  addresses sat untracked in docs/, one `git add` away from the public repository. Handoff notes are now ignored
  by git, and `scripts/check_private.py` fails on public IP addresses, personal email addresses and home-folder
  paths: the pre-commit hook runs it on what is staged, CI on every tracked file. Mark an intentional example with
  `private-ok` on its line.
- **Usage statistics that outlast the purge.** Runs, samples and jobs are deleted after their retention, so the
  server couldn't say how many samples it had processed, with what verdicts, errors or waiting times. Each run
  submitted, sample finished or failed, validation, cancelled upload and new account now records an event that
  names no one: the day (not the time), whether it was no-login, and for a sample its verdict or kind of error, how
  long it waited and ran, and its size in whole kilobases; no account, run, IP address, file or sequence. The events
  are kept when runs and accounts are deleted. Administrators see them per day on the new **Usage** page (from
  Workers), with a CSV download, and `plasvalidate usage --since YYYY-MM-DD [--csv]` prints the same table. The
  privacy page says so.
- **Labs: work as a team, and hand a run over.** Runs, reference sets and configurations belonged to one account, so
  a lab's students each uploaded the lab's designs again and a core facility couldn't give a run to the scientist
  who owns the clones. Now anyone can make a lab (Account, **Your labs**) and add members by the email of their
  account. A run, set or configuration saved to a lab (**Saved to**, on its page) is every member's to see and use:
  open the reports, validate, export, re-run, and use the lab's designs and configurations. A lab's managers can
  also delete its runs and reset their share links, change its designs and configurations, and manage its members.
  It stays its owner's (their storage, their retention) and they can take it back to **Only me** at any time.
  Leaving a lab ends access to what others saved to it; deleting a lab gives everything back to its owners.
  **Transfer this run**, on a run's page, gives it to another account: its files move to theirs. The privacy page
  says who can see what.
- **Unaligned BAM is read as well as FASTQ.** Dorado writes BAM unless told `--emit-fastq`, and re-basecalling to
  sup (the advice for HAC's homopolymer lengths) is done with Dorado, but a `bam_pass` folder was "no FASTQ files
  found". BAM chunks are now turned into FASTQ by `samtools fastq` as a barcode's chunks are joined, keeping the read
  tags Dorado puts in its own FASTQ header, including the one naming the basecaller model, so Medaka picks the same
  model as for the FASTQ. FASTQ input goes through exactly as before. The upload pages and the command line take
  `.bam` files and `bam_pass` folders, skip `bam_fail`, and check each upload is a BAM as it arrives. A BAM aligned
  to a reference is refused, when the upload is finished, because its reads may have been clipped to fit it.
- **A regression panel on real reads.** CI fakes every bioinformatics tool, so a change to the sequences
  PlasValidate delivers was caught only by the 384-sample benchmark. `scripts/regression/` runs 16 chosen samples
  (clean passes, the 7,221 bp family, clones that differ from their designs, mixtures, second versions, long
  homopolymers, hac reads, ELP repeats) through the real pipeline and compares each delivered sequence, verdict,
  length and QC reason with `golden.tsv`, per Medaka backend. `scripts/redeploy.sh` runs it on the incoming code
  before it stops anything, and a weekly workflow runs the bundled sample through the locked toolchain. Golden
  values are recorded for all 16 (GPU; the bundled sample on CPU too, which gives the same sequence), from the
  benchmark-checked code: each sequence matches the benchmark run of the same reads.
- **Email when a run finishes, and before its results are deleted (optional).** Nothing told anyone that a
  multi-hour run had finished, or that its results were about to go. With an SMTP server configured
  (`PLASVALIDATE_SMTP_URL`, `PLASVALIDATE_MAIL_FROM` and `PLASVALIDATE_BASE_URL`), **Email me** on the configure
  screen or the run page, or an address on the no-login page, gets one message when the last sample finishes
  (the verdicts and the link) and one 3 days before the results are deleted (with the Export link). Neither holds
  any sequence; an address gets at most 10 an hour; the address is kept with the run and deleted with it, and the
  privacy page says so. A requeue sends them again. Without mail, the run pages offer a browser notification
  instead, shown when the page sees the last sample finish.

- **Medaka's depth limit stays at 400x (tested, no gain).** The limit counts all bases, so on a sample that is
  mostly E. coli Medaka polishes on less of the plasmid (about 80x at 80% host DNA). A limit on plasmid depth
  instead was tested at 400x, 800x and 1200x on 48 samples (32 benchmark barcodes chosen across the range, and
  8 clones each with 50% and 80% simulated E. coli): no delivered sequence changed at any level, and polishing
  took twice as long or more (median 3.9 s per sample, against 8.1, 11.0 and 12.1 s). 80x of plasmid already
  gives the exact sequence on these clones. Not shipped; the setting is unchanged.

### Known issues in 1.2.0

- **A 1 kb insertion against the design can be described wrongly.** A clone with about 1 kb the design doesn't
  have fails, as it should (24 of 24 in the planted-difference runs), but 8 of the 24 say "assembly does not
  cover the whole reference" (6) or report a 600-base change at 61% identity (2), instead of an insertion.
- **Mostly host DNA can look like a second plasmid.** In simulation, with 80% of the reads from E. coli, 4 of
  8 clean clones failed "not a single plasmid" (10-24%): long host reads overlap each other and count as a
  foreign molecule. Real samples seen so far carry at most about 20% E. coli, and this hasn't happened on
  them. To be fixed in 1.2.4, with the benchmark rerun.

## 1.1.1

Fixes to 1.1.0, found by the review for 1.2 before 1.1.0 was deployed. No change to sequences or verdicts:
checked on the benchmark, all 768 runs (384 sup, 384 hac, no references) give the same sequences, verdicts
and reasons as 1.0.2.

- **A validation's downloads go with it.** Its CSV, VCF and marked GenBank (which hold the plasmid's sequence) were
  left behind when the validation, its sample, its run or its reference set was deleted, and on SQLite a validation
  that reused a deleted one's id could serve that one's files. Every file is now deleted with the validation, left
  over files are cleared before a validation writes its own, and only the files a validation listed are served.
- **The run page's tally tells a ready clone apart.** A clone identical to its reference but with a QC warning or
  failure of its own (a second plasmid, say) was counted "identical"; it is now "identical but with a QC warning or
  failure". A matching insert was "not compared"; it is "matches over its insert". Differences that all sit where
  nanopore reads go wrong are counted apart from real ones. The run page, the share page and the console use one
  classification from the server.
- **A discarded draft's references go with it,** so abandoned uploads no longer fill an account's 100 reference
  sets; and when references uploaded with a run can't be kept (that limit), the configure screen says so.
- **The sample sheet's reference column applies when references are added on the configure screen,** not only when
  they come with the upload.
- **The reference a sample was checked against and the differences from it are downloads** in the report (they were
  already in the export).
- **A library design (IUPAC codes such as NNK) no longer ties with the specific variant** a clone carries: of two
  equally close references, the one with fewer ambiguous bases is the closest.

## 1.1.0

References with the run, and reports that say whether each clone matches its design and what each difference
does. Prompted by users' feedback on 1.0.3. No change to the sequence or verdict of a sample checked without a
reference.

- **Upload your designs with a run, and each sample is checked against the closest one.** New run, the no-login
  upload and the configure screen take one or many designs (FASTA or GenBank, any number of sequences, several files
  at once). Each sample is checked against the design its plasmid differs from least, or the one chosen for it
  (the configure screen's new Reference column, Apply reference to all, or a `reference` column in the sample
  sheet), or none. Its sequence then comes out rotated and turned to match the design, so it opens in SnapGene the
  same way round, and its report lists every difference with the reads behind it. A design can be marked as an
  insert, checked as a region of the plasmid whatever its length (a partial design over half the plasmid's length
  used to fail as not covering it). A design file that isn't one is refused before any reads are uploaded. The run
  page shows, for each sample, the design it was checked against, the identity and whether it differs. With
  **Validation reports** on (the default), each finished sample also gets its reference validation report. The
  command line has the same choice: `--reference-match closest` checks each barcode against the closest of the
  `--references` designs, which then need no naming, and `--insert-reference NAME` marks an insert; it prints which
  design each barcode was checked against. The design and the differences are exported with each sample
  (`<alias>.design.fasta`, `<alias>.differences.tsv`). The reference validation ranks a set the same way, so it
  names the same design: fewest differences, whole designs before inserts (identity first used to rank an insert
  that matched over its own span above the whole design with one substitution). The reference library also takes a
  GenBank and a FASTA file together (they were joined into one text and refused).
- **The report says up front whether a clone matches its design.** Beside the QC verdict, a summary names the design
  the sample was checked against (the closest of several, with the runner-up when it was close, or its own), the
  identity, whether there are mutations (substitutions, insertions or deletions, and how many sit where nanopore
  reads often go wrong), the plasmid's length against the design's (or how much of the plasmid an insert covers)
  and the reference check's own verdict. Beside it, a quiet link opens the sample's validation report, which says
  what each difference does, or makes one in one click (never a second copy).
- **The validation report says what each difference does.** It was a second copy of the assembly report's table
  with a checklist that contradicted its verdict; it is now the deep dive the assembly report links to:
  - **In short:** the differences in a sentence or two, most serious first, the verdict's reasons, and the sample's
    own result (its QC verdict, the sizes its long homopolymers allow, a second plasmid), so a clean validation
    can't hide a WARN about the sample.
  - **A card per difference**, grouped by what it does: the codon, amino acid and an HGVS-style line for a
    substitution in a gene (residue n of N, read on the gene's own strand); for a frameshift, where the new stop
    falls and how long the protein then is, or, when the plasmid's gene still reads through to its stop, that it
    is the reference that is out of frame; for an in-frame change, the codons added or removed; every feature it
    falls in with what that element does (a promoter, an origin, a binding site, the selection marker); the
    nearest features when it falls between them; the reads behind it as counts; and the reference over the
    plasmid around it, linked to the alignment.
  - **Against the runner-up reference:** at the positions where the closest and the next reference differ, whose
    version the plasmid carries (a parent and its mutant), and a plain "equally close" on a tie.
  - **What a library design's ambiguous (IUPAC) positions became**, with the amino acid and the reads.
  - **The numbers come from the engine's own check** (identity, how much of each sequence the other covers,
    substitutions, inserted and missing bases, the lengths); the old checklist passed "Identity >= 99%" and
    "Length concordant" beside a FAIL, passed a clone missing 1,500 bp of the design, and scored a perfect insert
    3 of 5. The insert is checked by the engine as a region.
  - **The alignment** shows only the stretches with a difference, each mismatch marked, both rows numbered (the
    reference round its circle, the plasmid on its own strand, said when it is the reverse complement), with the
    whole alignment folded away. It used to stop at 6,000 columns, so a difference late in a 20 kb plasmid was
    never shown, and its numbers ran past the end of a rotated reference.
  - **Downloads:** the differences as a CSV, a VCF against this reference, and the plasmid's GenBank with each
    difference marked, for SnapGene. The report prints cleanly and links back to the assembly report.
  - **Fixes:** a FAIL with no listable difference (no alignment, a truncated clone, a partial design) said
    "matches the reference base for base"; it now says why. An IUPAC code in the reference was counted as a
    substitution beside a PASS. The references compared are shown by what they were ranked on, and on a tie the
    report names the reference the run was checked against. Two references with the same name in one set become
    "pX" and "pX_2". A validation made before a sample was re-run no longer stands for the new assembly. The
    unused primers field is gone from the References page.
- **The map, the per-base read support and the feature table sit together, and move together.** The read support
  (the chromatogram-like viewer) now sits between the plasmid map and pLannotate's table. Clicking the map moves
  it to that point of the circle, clicking a feature or a difference moves it there, and the map shows where it
  is. A search box takes a position (commas allowed) or a sequence of four or more bases, found on either strand
  and across base 1, and steps through the matches. With a reference, the viewer shows the reference as a grey
  line under the called bases (its own base on a red box where it differs, a dash where the plasmid has bases it
  lacks, a mark where it has bases the plasmid lacks), clicking a base says what the reference has there, and
  each difference is marked on the map. The comparison moved below the table as **Alignment to the reference**:
  an overview of the plasmid with the stretch the reference covers and a mark at each difference, the counts,
  and each difference with the reads behind it.
- **Long homopolymers, read by read, and the size they allow.** A user's clones of one plasmid had different
  recovered sizes because a 24-A tail was called anywhere from 22 to 28; the reads can't settle a run that long,
  so the report now shows it. A table lists every run of 8 or more: its length in the sequence, the length most
  reads show and the range a real share of them show, the reference's length when a reference covers it, and
  whether the reads back the sequence's length (QC's own test). The assembled length gives the sizes the plasmid
  could be if the long runs are miscounted, and the run page shows it beside each recovered size (for example
  ±3), also in the CSV. A difference from the reference inside a run now says, for example, "The reference has
  24 A here and this sequence 23; the reads show 22 to 28, most often 24 (31%)." Where most reads show another
  length than the sequence's (how a hac miscount shows), the table says so in amber. The length is still not
  corrected: a correction changes delivered sequences, so it waits for the hac benchmark.
- **Reverse-complement downloads.** The report's deliverables offer the FASTA, GenBank and feature table read from
  the other strand, made as they download: each pLannotate feature stays, on the other strand at the mirrored
  position, so nothing is annotated again (free SnapGene can't flip a sequence on import). With a reference the
  sequence already comes out the reference's way round.
- **The guide and the docs** cover references at upload, the Reference column, validation reports, the report's
  reference summary, search, the long-homopolymer table, reverse-complement downloads and which way round a
  sequence is written; the command-line guide covers `--reference-match` and `--insert-reference`.
- **A batch summary on the run page.** Above the samples: how many are identical to their design, how many differ
  and how many match no reference, kept live as samples finish, with every sample's check (design, identity,
  substitutions, insertions or deletions, lengths, reference check, QC verdict) as a CSV. The run's share page
  shows the same; for a run without an account it also links each sample's validation report once made (a signed-in
  run's validation reports stay with its owner).
- **A dropped connection no longer loses the whole upload.** Both upload pages (New run, and Upload & validate on
  the demo page) now send each file through one helper that retries a failure with no message from the portal (a
  network error, or the web server in front of the portal refusing the request) twice, after 2 s and 5 s, and shows
  "trying again" meanwhile. The portal's own refusals, such as a file that isn't FASTQ or an upload over the storage
  limit, still stop the upload at once with their message. A retry is safe: each attempt now writes to its own
  hidden part file, renamed into place only once the file has validated and been counted, so a resent file
  replaces the old copy whole and the clean-up of an earlier, cut-off attempt can no longer delete the copy a retry
  committed (and a half-written file is never visible under its real name). If all three tries fail, the message names the file and suggests waiting until a folder
  that is still syncing (for example from OneDrive) or being written by MinKNOW has finished. Prompted by a live
  upload on 16 October, where three files at once came back with empty errors and the page cancelled 413 uploaded
  files.

## 1.0.3

Website wording and security hardening. No result changes on plasmid data; the only change in the pipeline is that
a read over 1,000,000 bases is skipped.

- **The front page and guide count benchmark samples, not clones or plasmids** (384 samples: 96 clones on four
  flow cells), and give the machine as 12 CPU threads on one workstation, matching the manuscript.
- **The guide's MIX definition is complete:** another sample's plasmid at 2% or more of the plasmid-length reads,
  from at least three reads and above the run's background level. A match shows that another sample holds the
  same plasmid, not where it came from; the front page now says "which other sample they match".
- **Stricter security headers on every page.** The Content-Security-Policy now lets pages load scripts,
  styles, images, fonts and data only from the portal itself, post forms only to it, and use no frames,
  plugins or `<base>`. Pages also send `Referrer-Policy: same-origin` (share links keep `no-referrer`, now
  also on a refused design upload, whose address holds the share token), a `Permissions-Policy`,
  `Cross-Origin-Opener-Policy: same-origin`, and `Cache-Control: no-store`, so a signed-out console or a
  report doesn't come back from the browser's cache. With `PLASVALIDATE_HTTPS_ONLY=1` the portal sends
  `Strict-Transport-Security` (max-age one day, `PLASVALIDATE_HSTS_MAX_AGE` to raise it). A page can now
  set its own policy without the portal overwriting it.
- **The example plasmid map downloads** instead of opening in the portal, like your own maps: it loads
  its plotting library from cdn.bokeh.org, and that script no longer runs on the portal's address.
- **Error messages hide server paths.** A failed run's error, shown in its report, on share links and in
  a design comparison, gives `<path>` in place of a folder on the server; administrators still see the
  whole text in the console, and it is still logged. A full disk while starting a design comparison
  without an account gives a plain message.
- **Small encoding fixes.** The report escapes quotes as well, the portal's own scripts quote values as
  JavaScript strings, and an alias starting with `=`, `+`, `-` or `@` is written with a leading `'` in
  the downloadable `qc_summary.tsv`, so a spreadsheet doesn't run it as a formula.
- **Limits that keep one upload from taking the server down.** An upload session may decompress to at most
  20 times the bytes it sent plus 64 MB (a small file may expand to 4 MB on its own); real FASTQ compresses
  about 3:1. A read longer than 1,000,000 bases (`PLASVALIDATE_MAX_READ_BASES`) is skipped and counted
  rather than loaded, which changes nothing for plasmid reads. A reference set may hold at most 100 records,
  as a no-login design already could. An upload session may hold at most 20,000 files signed in and 9,600
  without an account. An expected size must be 500 to 500,000 bp. A sample sheet with an over-long cell or a
  NUL byte, a NUL in a file name or a barcode folder name over 50 characters is refused with a message instead
  of an error.
- **Sign-in and sign-up.** The failed-sign-in limit per client counts an IPv6 client by its /64, as the
  no-login limits do; one client may create 5 accounts a day (`PLASVALIDATE_REGISTER_MAX_PER_IP`); and a
  form post or other change sent from another website is refused.
- **For whoever runs a server.** The web dependencies have higher minimum versions (Starlette 0.49.1, Gunicorn 23,
  Jinja2 3.1.6, Authlib 1.6.5), each clearing published security flaws, so redeploy with the environment update
  in [docs/deploy.md](docs/deploy.md#redeploying), not `redeploy.sh` alone. The Redis and database passwords
  are masked wherever their addresses are shown or logged, and the Redis the portal starts for itself, when
  none is configured, listens only on the machine's own address. The deploy guide now hardens Redis, systemd
  and NGINX, and docs/configuration.md lists every setting.

## 1.0.2

Portal, documentation and test fixes: no change to the pipeline or any result.

- **Linking GitHub is offered only to someone with both accounts.** When "Sign in with
  GitHub" is refused because its verified email already has a password account, signing in
  with that account's password in the same browser shows a bar at the bottom of the page
  (like the cookie notice) offering to link the two; "Not now" hides it. Password-only
  accounts no longer see a "Link GitHub" button beside "New run".
- **A barcode may run for 4 hours, not 2, before the portal stops it.** The largest repeat
  plasmid we have (22 kb) took 3 h 14 min on one thread, so a default install stopped it
  partway. `PLASVALIDATE_JOB_TIMEOUT` still sets it.
- **The deploy guide covers a smaller machine** (8 cores, 16 GB: workers, scratch, memory
  limits) and no longer quotes the 1.0.0 version in its checks.
- **The local test runner runs every test.** It split a slow module by scanning its source,
  which missed tests a class inherits (8 of them); it now asks unittest. CI already ran them.

## 1.0.1

Documentation only: no change to the pipeline, the portal or any result.

- **The README is a landing page.** It leads with plasvalidate.com and the example report,
  shows a report, a plasmid map and the base-support view, gives the benchmark headline and a
  short install, and links to the full documentation.
- **The full documentation is in `docs/`:** `architecture.md` (the packages and each pipeline
  stage), `running-locally.md` (install, Redis, the command line, the tests),
  `configuration.md` (environment variables), `pipeline-settings.md` (every setting and its
  flag) and `accuracy.md` (the benchmark, known limits, related tools), next to `deploy.md`.

## 1.0.0

The first release. Everything below is measured on the public `plasmid_2025.04` dataset
(96 designs, each on 4 flow cells: 384 samples, sup basecalls) unless stated otherwise.
"Correct" means the assembly reproduces the design sequence exactly: same length, no
substitutions, no indels, no missing or extra bases, judged circularly so rotation and strand
don't matter. The headline numbers and times come from the release engine (bf85aba): three
timed runs on a quiet machine, byte-identical to each other. Figures for single changes below
were measured when the change was made, on the engine of the day.

**PlasValidate 1.0 reproduces 372 of the 384 samples exactly; EPI2ME's published
configuration, rerun on the same machine, reproduces 348** (its published outputs, 345). Leaving
out the two designs whose reads differ from the published sequence (barcodes 02 and 19,
8 samples, which no tool can reproduce from their reads), that is 372 of 376 against 348. The 4 that differ from the design are
barcode51 on every flow cell, a mixture of about 70% a one-base variant and 30% the design,
which it flags. All four flow cells take **20.8 minutes and 3.4 CPU-hours** with 12 CPUs,
where EPI2ME takes 5.6 hours and 16.7 CPU-hours: about 16 times faster, with a fifth of the
CPU. On `hac` basecalls it reproduces **353**, against 332 in Oxford Nanopore's published
EPI2ME outputs, in 20.7 minutes. Given each clone's expected size it delivers the same sequences
on both basecalls: it reads the size from the reads.

### Accuracy

**A scoring bug hid real errors.** The benchmark scorer counted only bases that our assembly
had and the design didn't, never the other way round, so an assembly *missing* design bases
scored as a perfect match. The same comparison backs the portal's reference validation, which
therefore told users a truncated clone matched their design "base for base". Both now count
missing sequence as the deletion it is.

With that fixed, three real defects surfaced and were fixed:

- **The seam trims cut real bases, so they are gone.** Any exact start/end match down to 1 bp
  was treated as circular redundancy and removed, but a clean circle repeats its first and
  last few bases by chance about a third of the time. A 20 bp floor first turned 213 of 761
  truncated benchmark consensuses into exact ones, and none the other way. But a correct draft
  that starts inside a tandem array also starts and ends with the same units, and lost 50-750
  bp. Refine, polish and reorient no longer trim by sequence: refine aligns the reads to the
  doubled draft, so a duplicated seam shows as reads skipping the second copy, and the reads
  remove it.
- **Refine could not restore a block the reads clearly carried.** It only inserted a segment
  when 60% of reads carried the *identical* string; nanopore errors make every copy of a long
  insertion different, so blocks of 100-270 bp that Flye dropped at a contig junction stayed
  missing (barcode23: 586 of 729 reads carried a ~250 bp insertion, as 290 distinct strings).
  Long insertions now go through an abPOA consensus of the reads' own segments.
- **Medaka could overrule the reads.** At two clones it substituted a base against >99% read
  support (1,912 of 1,930 reads), and both were wrong. A Medaka *substitution* is now reverted
  when the reads behind it were >=90% at >=20x. Across 384 barcodes Medaka makes 6
  substitutions, so this fires twice; its indel corrections are untouched.

barcode75, a 4,690 bp plasmid built from two identical 2,325 bp copies joined by two
different 20 bp junctions, exposed five more:

- **The read-guided consensus built its draft from chimeras.** It took the 60 longest reads
  in a 0.85-1.5x window, which on a clone with a long read tail are the chimeras at the top of
  that window, not the molecule. On barcode75 that gave 5,979-6,601 bp drafts on all four
  flow cells, and two of Flye's four wrong barcode75 answers were built on such drafts. It now
  takes the reads nearest the full-length peak, and the draft refines to the exact design on
  all four.
- **A doubled repeat collapse no longer passes as the molecule.** When most replicates collapse
  a long repeat to one copy (their length is 1/2, 1/3 or 1/4 of the size the reads show), an
  on-size replicate is usually that copy doubled, with every repeat junction the same sequence,
  which nothing downstream can undo. The read-guided consensus now runs in that case too and
  is preferred when it is on size, as long as the on-size replicates are the minority (when
  most are on size the assembler resolved the repeat, and its answer stands). Across the
  benchmark the signal fires on barcode75 alone, for both assemblers. When a collapse is not
  rescued (the read-guided consensus off, failed or off size), QC warns that the repeat
  copies were not checked against full-length reads.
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
  exact design is such a sequence. The copies are now compared by alignment: a concatemer, or
  a collapsed repeat doubled, is copies of one sequence and differs only by polishing noise
  (0-3 edits per copy on barcode75's doubled collapses), while barcode75's design copies
  differ at their junctions and every other benchmark sequence's halves by at least 20% of the
  unit. Copies within 5 bp or 0.1% FAIL, as a concatemer when the reads peak at the unit and
  as a duplicated molecule otherwise (with no re-run at half size); copies that differ are a
  plasmid.
- **A read-guided draft is called circular when its reads wrap the circle.** Its ends overlap
  by only a few bases, because the reads were rotated to one frame first, so the 20 bp seam
  test never fired and barcode75 WARNed "not circularised" with the exact sequence. Full-length
  reads of a circular plasmid start anywhere round it, while a linear molecule's reads all
  start at one end, so the draft is now circular when at least 75% of its reads needed
  rotating (a linear molecule's reads, cut at random, give about half). barcode75 now
  PASSes, exact, on all four flow cells.
- **The read-guided draft of a tandem-repeat plasmid comes out its real length.** Each read
  was rotated to the seed read's origin from its first aligned base, which inside a tandem
  repeat can sit whole repeat units out of phase, and the seam trim (the longest exact
  start/end overlap up to 300 bp) could cut a whole unit from a correct draft that started
  inside the array. On the held-out ELP plasmids the drafts came out 3.2 kb long (p12,
  22,256 bp, 82% repeat) and 1.4 kb long (p10, 11,696 bp), reconcile rejected them, and wrong
  miniasm contigs were delivered (p12 25,235 bp FAIL, p10 12,176 bp). Each read is now
  rotated where it aligns to an anchor in the seed's least repetitive stretch, and the draft
  is built window by window (below), so its windows join end to end and there is no seam to
  trim. p12's draft is now exactly its design and p10's one base short, which polish fixes.
  At that commit both were delivered exactly (22,256 and 11,696 bp). On the release engine
  p12 still is; p10 now takes a different path (its chosen assembly is on size, so the draft is
  not needed) and gains one 240 bp repeat unit (see Known limits). The ELP set motivated this
  change, so it is no longer held out for this step.
  On the 36 benchmark and tier samples that reach this fallback (barcode75 sup, hac and
  x100 on all four flow cells, the x30 and x50 tier barcodes, and barcode75 with Flye first),
  the delivered sequence and the QC row are byte-identical; barcode75's drafts are now
  exactly 4,690 bp, where they were 4,691-4,721. ELP p11 (barcode02, a 5x mixture that FAILs)
  now delivers 1,971 bp instead of 2,005 bp, both wrong for its 19,376 bp design and still
  FAIL; its reasons gain "circularity not supported by the reads" and lose "only 10 reads
  span the positions that vary".

Checks that used to pass a wrong answer:

- **A sample that is two plasmids now FAILs.** barcodes 11 and 17 are mixtures on every flow
  cell: barcode17 is 67% its own plasmid and 31% barcode24's, and barcode11 holds three
  species. On one flow cell Flye shipped the other plasmid as barcode11 with a PASS. The
  mixed-clone check could not see them, because it only phases reads that already align to
  the consensus, and a different insert's reads don't. Every read of at least 0.3x the
  plasmid length is now placed on the delivered sequence; reads it does not explain but that
  overlap each other are a second molecule at plasmid depth, while scattered host DNA does
  not overlap itself and drops out. Above 10% of those reads the sample FAILs as "not a
  single plasmid". Over all 768 benchmark runs exactly the 16 barcode11 and barcode17 runs
  fail (29-81%); the highest clean clone is barcode26 at 6.5-8.6%, a real ~8.5 kb second
  plasmid below the line.
- **Where a second plasmid comes from is named, when it is another sample of the run.** Once
  every barcode has finished, each sample's unexplained plasmid-length reads are matched
  against every delivered plasmid in the run. On all four flow cells barcode17's second plasmid
  is barcode24's (28-31% of its plasmid-length reads) and barcode11's are barcode09's (18-20%)
  and barcode21's (31-33%, on the three flow cells where barcode11's own sequence is right; on
  hac reads); a
  clean sample carries about 0.04% of other samples' reads. A
  source is called a mix at 2% or more of the plasmid-length reads, from at least 3 reads;
  smaller ones are listed in `run_crosscheck.tsv` only. A read counts for a plasmid when most
  of the read aligns to it, so a larger plasmid carrying a smaller one isn't taken for it, and
  plasmids too alike for the reads to tell apart are named together ("barcode64 or
  barcode67"), after ruling out any that enough reads contradict. QC names the source in the
  second-plasmid reason and a `second_plasmid_source` column; it changes no verdict.
  `--no-crosscheck` turns it off.
- **A sample whose sequence is another sample's plasmid says so.** The same pass compares the
  delivered plasmids: two samples carry the same plasmid when one aligns over its whole length
  to the other with at most 0.1% of its bases different. On hac reads of FBC27848, barcode11's
  sequence is barcode21's plasmid, 5 bases apart; its reads counted as its own, so the source
  check could not show it. No other benchmark run has such a pair; in a set of dilute Tn5
  libraries the replicate wells come out as four groups of identical plasmids. QC column `same_plasmid_as`, table
  `run_same_plasmid.tsv`; labels only.
- **The primary contig is the deepest, not the longest.** On a two-plasmid
  mixture the longest circle is often the minority: a 60:40 mix of barcodes 20 and 37 came out
  as barcode37's exact design with a PASS, and barcode26's miniasm runs picked its low-level
  ~8 kb second plasmid (depth 6-9) over the 7,221 bp plasmid (depth ~47) in three
  subsamples. The primary contig is now the deepest.
- **A deletion carried by part of the molecules is found.** In the limits-of-detection
  mixtures a 500 bp deletion in 30% of the molecules was never called a structural variant, for
  two reasons: the aligner breaks a large gap in a noisy read into several smaller ones a few
  bases apart, and the share was measured over every read, including partial reads that never
  reach the site (30% came out as 12%). Gaps a few matching bases apart now count as one event,
  and the share is of the reads that span the event. In the release's limits-of-detection runs
  a 500 bp deletion is caught from 25-30% of the molecules (40% for hac reads at 500x, where
  one run in 15 is missed at 30%); no structural variant is called on any benchmark clone.
- **A second version at one or two positions now WARNs.** The mixed-clone check needs 3
  co-segregating positions, so barcode51 (70% a single-base variant, 30% its design), barcode69
  (a 10 bp deletion in 30% of reads) and barcode30 (a 3 bp deletion in 28%) PASSed, although
  each is the same on both strands and on all four flow cells. The base-support pileup now
  reports any position where 20% or more of the reads carry another base or a deletion,
  outside homopolymers and Dam or Dcm sites, where nanopore reads go wrong on their own. Over
  the 768 benchmark runs that is those three samples on every run and no clean clone, and QC
  and the report name each position and its share of reads.
- **A mixed clone now FAILs.** Two versions whose differences line up in the same reads at 3
  or more positions were a WARN. A mixed colony shouldn't be used, so it FAILs, as a second,
  different plasmid does. A second version at only one or two positions stays a WARN: that
  evidence rests on single positions, and a minority near the 20% line can flip between runs.
- **A miscall on one strand is not a mixed clone.** In E. coli-grown plasmids reads of one
  strand can misread a methylated motif about half the time while the other strand reads it
  right. With several such motifs every read of that strand carries every "difference", which
  is the pattern the mixed-clone test looks for. A position now counts only if the other base
  reaches 10% of the reads on each strand that has the depth to judge it (a strand with too
  few reads doesn't vote). A made-up plasmid with a GATC miscall on the forward reads at six
  sites was a mixed clone and is now a single clone; a real second version, on both strands,
  still FAILs. No verdict changes over the 384 hac clones or the 24 dilute Tn5 libraries that assemble
  given their sizes.
- **Most reads disagreeing with the sequence now FAILs.** Where more than half the reads carry
  another base or lack bases the sequence has, outside homopolymers and Dam or Dcm sites, the
  consensus has not followed the reads, so the sequence is likely wrong there. It was reported
  as a possible second version, a WARN. Run from 100x of its reads, barcode34 on FBC27848 came
  out with 27 extra bases in a repeat that 89-91% of the reads lack; it now FAILs, and the
  report names the bases in the consensus agreement row. No full-depth benchmark run has such
  a site.
- **A large insertion or deletion at a methylation site is no longer excused.** Dam and Dcm
  sites were left out of the second-version and most-reads-disagree checks altogether, because
  reads miscall a base or slip one or two bases there. But an event that happens to fall on a
  GATC was excused too, whatever its size: in the limits-of-detection mixtures, a 50:50 mix of a
  design and its 10 bp deletion came out as a 9 bp deletion (neither version) that forms a GATC,
  and the wrong sequence PASSed (1 of 4,050 runs). Only single-base miscalls and one- or
  two-base slips are excused at a methylation site now; an insertion or deletion of 3 bases or
  more there is reported like anywhere else. Rerun directly, that sample FAILs (54% of its reads
  carry the bases the sequence lacks), and over the release's 4,410 limits-of-detection runs no
  wrong sequence passes. The sites found on the 384 hac benchmark clones are unchanged.
- **A second version must be on both strands.** hac reads miscall some positions on one strand
  only. Every false "possible second version" on the hac benchmark had 40-60% of one strand's
  reads against 0-4% of the other's (in sup reads of the same molecules, 5-20% against 0-5%),
  while barcodes 30, 51 and 69 carry theirs at the same share on both strands, in both
  basecalls. The pileup now counts each strand apart, and a site needs the other version in 10%
  of the reads of each strand with 20 reads or more, the mixed-clone check's rule. hac clones
  with a site went from 65 to 20, and correct hac sequences that warn or fail from 87 of 352
  (25%) to 54 (15%); no wrong sequence lost its flag. 15 of the 54 are real mixtures (a second
  version or a second plasmid in the reads), and most of the rest are homopolymer lengths the
  reads disagree on. On sup the sites are barcodes 30, 51 and 69 on all four flow cells, as
  before, and nothing else.
- **A change next to a homopolymer is no longer excused whatever its size.** Positions in or
  beside a run of 4 or more, about a tenth of a plasmid, were skipped by the second-version and
  most-reads-disagree checks: a 12 bp insertion in 90% of the reads right after AAAA went
  unreported, and runs of 4-5 have no homopolymer-length check. What a run does to reads is read
  too short or too long, often in most of them (correct runs of 8-10 C or G lack a base in
  50-65% of hac and sup reads, and a run of nine lacks three in 28%), and miscall the base beside
  it in a share of them. So near a run a deletion now counts at 3 bases or more reaching outside
  the run, an insertion at 3 bases or more, and a substitution where most reads carry it. A first
  version that also counted any change most reads carry added false FAILs on 57 hac and 33 sup
  clones and was dropped; this one leaves the sites on all 768 benchmark runs unchanged. A site
  that counts only for its large insertions (at a run or a Dam/Dcm site) needs large insertions
  on both strands: 1-base slips on the other strand no longer vote for it.
- **A deletion's share counts only the reads that could show it.** A read of the deleted
  molecule shows the join only with enough of the plasmid either side to align there, but
  full-molecule reads reaching just 100 bp past an end counted against the deletion, so its
  share read low: a 500 bp deletion in 25% of the molecules was caught in 75 of 90
  limits-of-detection runs. Reads now count where they reach 300 bp past an end; simulated
  shares then match the truth (25% reads 0.25, 30% reads 0.30-0.31). Insertions keep 100 bp.
- **The read checks give the same answer whatever order the reads are in.** They took the
  first reads in the file (the mixed-clone and second-plasmid pass its first 300x, the
  structural check its first 200x) or every k-th (the base-support pileup), and the bounded
  samples behind the second-plasmid test were the first foreign reads met, so the same reads
  in another order could give another verdict: FBC24981 barcode68's second-version WARN came
  in file order and in none of six shuffles, and FBC27737 barcode26's second-plasmid share was
  6-9% over random orders and 58% longest-first. The reads are now met in the order of the
  md5 of their IDs, as refine orders its reads (where each pass stops is the next item).
  Medaka's own 400x sample is unchanged.
- **Host DNA in the reads no longer thins the read checks.** When they first met reads in hash
  order, each pass kept a share of the reads sized from all the bases in the file, host DNA
  included, so a run that was half host DNA gave the structural check about 107x of plasmid
  instead of 200x, and a 500 bp deletion in 25% of the molecules was caught in 1 of 3
  simulations (3 of 3 in file order). The mixed-clone, structural and base-support passes now
  meet every read in hash order and stop once the reads have aligned the cap's depth of
  plasmid (300x, 200x and 2,000x), as they did in file order, so the same reads in any order
  still give the same answer. With host DNA at 1, 3 and 9 times the plasmid bases the
  structural check works at 204-206x and finds the deletion in all 9 simulations. On the six
  benchmark samples with the most non-plasmid reads (36-51%, barcodes 11 and 17) it now works
  at 198-201x instead of 76-145x, and the pileup at 1,720-2,090x instead of 960-1,320x, with
  no verdict changed; on six ordinary samples each moves by a few x. A structural check with
  too few reads to judge said nothing and the sample could pass; it now WARNs, and its row in
  the report is amber.
- **Reconcile no longer swaps the chosen assembly for one of the other orientation.** The
  swap counted a replicate assembly as the other orientation whenever the assembler had simply
  written it on the other strand, which miniasm and Flye do at random, so it fired on 50-75 of
  380 barcodes per run and sometimes handed back a different assembly. The case it was written
  for, FBC24981 barcode17, turned out to be a mixed sample, which QC fails anyway. Replaying
  reconcile on all 380 barcodes of five runs, without the swap the size-given run reproduces
  372 designs (was 371) and hac 353 (was 352); sup and the Flye-first run are unchanged.
- **A deletion is judged whole at a methylation site or a run.** A deleted run is reported in
  pieces where its share crosses 50%, and the pieces were each judged too short to count at a
  Dam/Dcm site or beside a homopolymer: a 4 bp deletion over GATC at 51/49/51/49% vanished (in
  a simulation, lost 66-74% of the time at 48-50%). Whether it counts is now decided on the
  whole deleted run.
- **A deletion across the origin is judged whole too.** Its pieces sit at the end and at the
  start of the sequence and were never joined, and with no recognised origin the frame starts
  beside an A/T run, so each piece of a 4 bp deletion there was excused as a run miscount: in
  30%, 45% or 70% of the reads it went unreported. The pieces either side of the origin are
  now one run. No site changes on the 768 benchmark runs.
- **No context excuses a change most reads carry.** Methylation sites and runs are excused
  because reads miscall there, but never in more than about 70% of them (68% at most over the
  715 correct benchmark sequences). A change carried by more than 80% of the reads is now
  reported anywhere, as most reads disagreeing, so a wrong base at a GATC FAILs.
- **Switching off the tandem check is said.** Like the mixed-clone and structural checks, a
  run whose settings turn off the tandem-repeat check now warns that it didn't run; it was the
  one setting that let a concatemer or a collapsed repeat pass unremarked.
- **Most reads disagreeing is judged on any other call, strand by strand.** Where most reads
  lack the delivered base, the strand vote looked for the most common other base on both
  strands, so 60-68% of each strand disagreeing with a different main base per strand was
  dropped. It now counts every call but the delivered base on each strand.
- **A second plasmid much smaller than the delivered one is found.** Only reads of at least 0.3x
  the plasmid's length were placed, so a smaller plasmid's whole reads never counted: a 2.7 kb
  plasmid in 30% of the molecules of a 12.2 kb one came out as a single plasmid. Reads that
  barely align to the plasmid, shorter than that and at least 1 kb, now go through the same
  overlap test as the plasmid-length ones, less those that map to E. coli (a heavy host
  contamination's reads can start to overlap), and those that overlap count towards the second
  plasmid's share; the reason then says the other molecule is shorter. Over 797 real samples it
  adds reads only to the known mixtures (barcodes 11 and 17) and to ELP p12 (still under the 10%
  line); no clean sample changes. The cross-check doesn't yet name such a plasmid's source.
- **A shorter plasmid sharing the backbone, and a deletion of several kb, are found.** A read
  of a molecule lacking a stretch of the delivered plasmid aligns across it in one piece, with
  one large deletion, or in two pieces either side of it (mappy joins gaps up to a few kb in
  noisy reads and splits larger ones). The structural check lost both: a one-piece read's
  deletion counted against its identity (3,500 matching bases over 6,000 aligned is 58%), so
  the 80% gate dropped it, and only a read's longest piece was looked at. In the
  limits-of-detection mixtures a 2.7 kb plasmid sharing 74% of a 5.9 kb one PASSed at 50% when
  the 5.9 kb one was delivered, because its reads looked like fragments. Identity is now of the
  aligned bases, without gaps of 50 bp or more; a read's pieces on the same strand are chained,
  and the stretch jumped between two of them is a deletion; and gaps a few bases apart merge on
  runs of exact matches rather than CIGAR M blocks, which count mismatches as matches, so a
  plasmid's own insert aligned against the stretch it replaces no longer splits the event.
  Over 797 real samples (384 hac, 384 sup, the 21 dilute Tn5 libraries that assemble from the
  reads alone, 8 ELP) this
  finds one event, on ELP p12, which already FAILed as wrong. In the release's
  limits-of-detection runs the 2.7 kb plasmid sharing the backbone is caught from 15-20% of the
  molecules at 500x and 2,000x (15-30% at 100x); it was missed up to 50% at 100-500x.
- **A clear structural variant FAILs.** A structural variant was a WARN at any share. It now
  FAILs when the reads make it clear, 20% or more of the reads that span it, at least 10 reads,
  and both strands each carrying a fifth of them, as a second plasmid does; below that it stays
  a WARN.
- **A structural variant's share is measured fairly.** Two things inflated it. A read twice
  round the circle could count one event twice, as each of its aligned pieces was walked for up
  to a whole turn: 150 such reads with a 500 bp deletion in 15% of the molecules read as up to
  22%. A read's pieces now share one turn, walked in order, and a read votes once for an event.
  And a read of the full molecule counted towards a deletion only when it covered the whole
  deleted stretch and 100 bp beyond, which few do for a deletion of kilobases: one of 3.2 kb in
  10% of the molecules read as 26% and FAILed. A read now counts at each end of the deletion it
  spans, the two ends' counts averaged (a deleted read spans both, a partial read of the full
  molecule often one), and a read more than once round the circle spans every point (one once
  round, every point but across its own ends). Two smaller fixes keep a deletion's reads in one
  cluster: an event is placed at its first real gap rather than at a 1-2 bp slip before it (6%
  errors spread one deletion's breakpoints over 75 bp), and a read whose pieces jump a stretch
  its own bases partly fill is sized by the net loss, as a one-piece read is. In simulated 6 kb
  plasmids (6% errors, half the reads partial) a 3.2 kb deletion in 10% and 30% of the molecules
  now reads as 8-10% and 25-28%, and a 500 bp one in 20% and 30% as 16-20% and 25-30%. Over the
  797 real samples the only event is still ELP p12's, in 57% of the reads that span it; its
  reads carry about 400 bp of their own in place of 511 bp of our sequence, so it is now sized
  by the net loss, 111 bp.
- **Any clear structural variant FAILs.** Only the top event's confidence reached QC, and events
  were ranked by share alone, so an event on one strand (often an artefact) at a higher share
  hid a clear one below it: a 30% one-strand event over a 25% event on both strands was a WARN.
  Clear events now rank first, the structural summary gains an `any_confident` column, and QC
  FAILs when any event is clear, naming it; a summary written before the column is read by its
  top event, as before. Over the 797 real samples nothing changes: ELP p12's event was already
  the top one, and clear.
- **An insertion carried by part of the molecules is found.** A subpopulation with an insertion
  of a kilobase or more (an IS element: IS1 is 768 bp, IS2 and IS5 about 1.3 kb, a transposon
  several kb) PASSed: the aligner splits such a read either side of the inserted bases, and read
  bases between two pieces that meet were never an event. They now are an insertion, and its
  share is of the reads that could show it: a read of the inserted molecule must run across all
  of it and 100 bp beyond, so a read of the full molecule counts when it spans as much around
  the point (for a read of the whole circle, that in proportion to the molecule's length), and
  each read carrying it counts once. Over the reads across its point alone a 3 kb insertion in
  30% of the molecules read as 12-19%. In simulated 6 kb plasmids (6% errors, half the reads
  partial) insertions of 1, 1.3 and 3 kb in 20% of the molecules now read as 14-19%, 15-20% and
  19-23%, and in 30% as 23-25%, 24-27% and 29-35%; clean plasmids have no event. Over the 797
  real samples it finds no new event; ELP p12's is still the only one. In the release's
  limits-of-detection runs a 1.3 kb insertion is caught from 20% of the molecules at every depth,
  on sup and hac reads.
- **A difference from the reference FAILs, and the report says what it is.** Given a design,
  a difference was a WARN reading "1 variant(s) vs reference", with the detail only in the VCF.
  Any difference now FAILs, and the report lists each: its position on the plasmid, the change,
  the share of reads carrying each version, the feature it falls in, and what the reads
  suggest (the clone carries it, the sample may hold both, or the delivered sequence may be
  wrong there). For an insertion or deletion the reads are measured one by one over the run
  it sits in: counting gaps across a noisy run double-counted reads that miss two bases and
  turned a 20/50 split into 0/100 on hac data. On the benchmark samples whose reads differ from
  their design: barcode02's base is in 99.7% of reads, barcode19's one-short run of T in 97%, and
  barcode51's variant in 68% with 31% carrying the design's base.
- **Homopolymer calls against a reference are flagged where they happen.** An insertion or
  deletion was checked for a homopolymer at the base VCF anchors it on, which sits outside the
  run, so a run one base short or long, nanopore's commonest error, went unflagged. It is now
  checked at the bases the change adds or removes, and named ("in a run of 7 T").
- **What a difference does to the protein.** Inside an annotated coding sequence, an
  insertion or deletion is labelled frameshift or in-frame (any indel not a multiple of 3 was
  called a frameshift, gene or not), and a substitution gets its effect on the protein:
  missense Leu3Pro, synonymous Leu3, nonsense Lys2* or stop lost *7Gln (codons counted from
  the annotated start; barcode02's difference is missense Trp163Cys in AmpR), read from the
  delivered plasmid whichever strand the gene is on and across the origin.
- **A substitution beside a homopolymer is flagged too,** as the insertions and deletions
  around runs already were.
- **An insert on its own is checked as a region.** A reference much shorter than the plasmid
  gave "identity 95.75%" over a comparison of the whole plasmid with 316 bp. The report now
  says the reference covers 7% of the plasmid and gives the identity within it, as a WARN
  since the rest was not checked.
- **A design covering only part of the plasmid says so.** A reference of half the plasmid or
  more is taken as the full design, so plasmid sequence it lacks FAILs, since the clone may
  carry extra sequence. The reason said the assembly "does not cover the whole reference",
  the wrong way round; it now says how much of the plasmid the reference covers and how many
  bases are not in it, and to supply the insert alone or the full design if the reference is
  only part of it.
- **Flye no longer asks for read overlaps as long as the plasmid.** Flye sets its minimum
  overlap to the reads' N90 rounded to the nearest 1,000 bp. Given whole-plasmid reads that
  lands at about the plasmid's own length, and past it when the length ends in 500 to 999 bp;
  then no two reads of the circle overlap enough, and Flye assembles nothing or a doubled
  circle. Where Flye's own overlap would be 90% of the predicted size or more, it now gets 80%
  of the predicted size, and if that gives no circle of about the predicted size, Flye runs
  again with its own setting and the run with the plasmid is kept. On the 390 such runs in the
  Flye-first benchmark that gets the plasmid in 214 against Flye's own 99, and in 17 of the 43
  where Flye's overlap was longer than the plasmid, against 3. As the fallback behind miniasm,
  Flye rarely meets this: 2 of 39 fallback runs in the final benchmarks, where both settings
  come to Flye's 1,000 bp floor.
- **A thin sample is assembled from 24x of reads, not 48x.** A barcode's plasmid-length reads
  had to reach 0.8 of the 60x target (48x), as in EPI2ME, before anything was assembled. On
  copies of the benchmark thinned to 30x that assembled none of the 384 samples; from 0.4 (24x)
  it got 362 exactly right, and 364 instead of 350 at 50x (on 2de9cd3; the release engine gets
  361 and 365). QC still holds every consensus to
  the 60x target, so these samples FAIL on depth: the user gets a sequence to check instead of
  none, and no wrong sequence got past a FAIL at any depth. Full-depth results are identical.
- **The read-guided consensus runs only for a barcode the draw accepted.** It used to run on
  barcodes the draw refused on purpose, so an unused barcode with 15 crosstalk reads, or a
  900 bp circle under the 1 kb floor, came out as a plausible sequence with only a WARN. Both
  now end as not assembled, and QC says why: too few reads, or below the minimum size.

Other fixes:

- **Circularity is judged by the reads across the delivered sequence's origin.** QC took
  "circular" from the draft before refine repaired its seam, so correct plasmids shipped with
  "assembly not circularised": all 20 such clones in the benchmark have reads crossing the
  origin at the mean depth. A sequence is now circular when at least half the mean depth
  (and 5 reads) runs from its end straight into its start.
- **Small plasmids assemble.** miniasm's minimum overlap defaults to 2,000 bp, which a 2.2 kb
  plasmid cannot supply many of: 12 of 36 subsample assemblies of barcodes 68 and 69 gave no
  contig and none was circular at the design length. Below 4 kb the overlap is now half the
  predicted size: 36 of 36 exact. The per-assembly timeout and memory cap now apply to miniasm
  too; they used to reach Flye only.
- **The Medaka guard reads support at the right position.** Refine recorded each base's read
  support by position in the draft it was given, while the guard looks it up by position in
  the sequence refine wrote, so any base refine inserted or deleted shifted every later
  lookup: 95 of 768 benchmark runs, 2 guard decisions changed, one of them reverting Medaka
  where the true support was 36%.
- **Every plasmid starts at its origin of replication.** Without a reference the sequence
  started wherever the assembler linearised it, so 0 of 94 exact clones came out identical
  across the four flow cells, and dnaapler, meant to fix that, found no start gene on any
  cloning vector (768 of 768 runs). The sequence now starts at its highest-ranked origin of
  replication on the forward strand (pLannotate's origin finder), in a fixed sequence-based
  frame when none is recognised (the report says when the search could not run because
  pLannotate or its blastn is missing, rather than that no origin was found), and the smallest
  rotation when the origin occurs twice. All 96 barcodes now come out byte-identical across the
  four flow cells on sup reads (85 on hac).
- **References are found and read the way labs name and write them.** A reference had to be
  named exactly <barcode>.fasta, so an alias-named file (EPI2ME's convention), .FASTA, .fa.gz
  or GenBank was "no reference" and the sample PASSed unchecked. A lower-case reference gave
  one false SNP per base (6,361 on an exact clone), and a truncated assembly was a WARN when it
  also carried a variant and a FAIL when it didn't. References are now found by barcode or
  alias in any case, gzipped or GenBank; a reference asked for but not found is a WARN that
  the sequence was not checked; and coverage is checked before variants.
- **No annotated features is a WARN, not a FAIL.** pLannotate recognising none of a
  construct's features says its backbone is synthetic or unusual, not that the assembly is
  wrong. The sample now warns that a plasmid was assembled but no features were annotated.
- **A cached annotation carries the sample's own record names.** The pLannotate cache was
  keyed on the bases alone. That is right for one record, which pLannotate always names
  `construct`, but it names each record of a file of two or more in their GenBank files, so a
  hit gave one sample another sample's record names (`LOCUS sampleA_contig1` in sampleB's
  files), on the portal across users. For a file of several records the key now includes
  their headers; a single record hits as before, whatever its header.
- **The mixed-clone minimum can't be set below 3 sites.** The check only phases reads that
  cover 3 variable positions, so a minimum of 1 or 2 never did anything; the CLI and the portal
  now refuse it, and say that a mixture of two versions differing at only 1 or 2 bases isn't
  caught by this check.

Two further recoveries:

- **Fragment-heavy libraries are no longer skipped.** When short junk outnumbers the plasmid's
  own reads, the size prediction collapsed below the 1 kb gate and the barcode produced
  nothing. The size peak is now re-picked by sequence mass in that case (the plasmid always
  dominates the bases), which takes size prediction from 381 to 384 of 384 within 15% of
  design and recovers three clones that previously produced no assembly at all.
- **Refine takes its reads in a fixed pseudo-random order, not file order.** It took the first
  ~1,000x in the order the basecaller wrote them, so a knife-edge homopolymer could be decided by
  which reads came first (FBC27807 barcode20 was right only by that order). It now takes
  whole-plasmid reads first, ordered by a hash of the read ID, up to ~600x of aligned bases on
  each strand. On the benchmark it changes no `sup` result or QC verdict.
- **A plasmid behind a heavy fragment shoulder is found.** Tn5 over-fragmentation (rapid
  barcoding of dilute plasmid) can leave so many short reads that even their
  sequence mass outweighs the plasmid near 1 kb, so the fragment rescue above took the
  shoulder for the molecule: two dilute Tn5 libraries with ~70 full-length reads were refused as
  below the minimum size, and a third assembled a 1.2 kb fragment (and failed). The rescue now
  takes the heaviest peak at 1 kb or more that stands out from the reads just below it, with
  at least 10 reads. No prediction changes on any of the benchmark's 4,222 read-length
  histograms. A barcode that is still refused now says the library may be over-fragmented or
  too dilute, not just that it is below the minimum size.
- **`--max-subsamples 3` really means 3.** It was `max(subsamples, max_subsamples)`, so a cap
  of 3 with the default batch of 4 quietly assembled 4. The portal's form takes a cap below
  the batch too.

On `hac` reads:

- **`hac` reads are polished with Medaka's `hac` model.** The bacterial model was used for
  every read set. Reads whose headers say they were basecalled with a `hac` model now get
  Medaka's matching `hac` model; `sup` reads are unchanged. On the `hac` basecalls of the same
  384 samples this takes PlasValidate from 339 to 343 (EPI2ME's published outputs: 332).
- **`hac` reads are polished with both models and combined by strand.** Each model gets clones
  the other misses: the hac model long C/G runs, the bacterial model the Dam/Dcm sites. `hac`
  reads now get a second Medaka pass with the bacterial model, and where the two polishes
  differ the reads decide, counted per strand: in a homopolymer the bacterial version only if
  it has more reads on each strand separately, elsewhere the version the weaker strand
  supports more. This takes the `hac` benchmark from 343 to **352**, with no clone lost. The
  rule was chosen on half the designs (+6/-0 of 180 clones) and then scored once on the other
  half (+3/-0 of 204); run end to end, it gained the same 9. Cost: one extra Medaka pass per
  `hac` barcode, which the shared alignment and the resident Medaka helper (Speed) have since
paid for: hac now takes 20.7 min on 12 workers, sup 20.8. `sup` reads are polished as before.
- **A failed pass of the hac strand hybrid is said.** When the bacterial-model pass failed
  (the GPU out of memory, say) it was dropped with a log line, and the sample could PASS on
  the hac model alone, which miscalls some methylated GATC sites. The polish note now reads
  "bacterial-model pass failed (the cause); hac model only", QC WARNs (with what to do when the
  GPU ran out of memory), the report's polish row is amber, and the run lists it at the end.
  Every other way a polish can fail was checked too, with the Medaka helper, one Medaka
  process per polish and the portal's Medaka host. What stopped Medaka running at all (its
  Python or `medaka_consensus` missing, the portal's host raising) errored the whole barcode;
  it is now a failed polish with its cause. A failed re-polish after rotation (`--repolish`)
  was read by nothing; it now WARNs and is listed. The re-polish of `hac` reads used the hac
  model alone and so replaced the hybrid; it now uses both. A model check that fails still
  falls back to `medaka_consensus` with the same model, but the polish note says so. The list
  at the end of the run is printed even when a barcode errored, and the `polish` command, like
  `auto`, exits with status 2 when a polish or a pass failed.
- **A homopolymer length the reads don't back is a WARN.** Each run of 6 or more bases is
  measured read by read. When another length has at least 0.7 times the reads of the
  delivered length, and at least 20 reads, the sample warns and names the runs. On `hac`
  reads a consensus can be one base off in a long run while the reads share the miscount, so
  nothing flagged it before. It can only warn, because `sup` reads undercount long runs too,
  and it also fires on some correct clones.

On QC:

- **A check that is switched off says so.** With the mixed-clone check off, a sample lost
  the mixed-clone and second-plasmid FAILs; with the structural check off, the circularity
  WARN. It could PASS without saying so. It now WARNs that those checks were switched off,
  and the settings that decide which reads the consensus is built from are named next to a
  verdict when not at their defaults.
- **The consensus-depth row shows the floor QC used** ("Consensus depth ≥ minimum"), not the
  subsampling target, which is not always the same.

### Speed

- **miniasm is the assembler and Flye the fallback.** Measured before the
  other changes here, miniasm+minipolish reproduced 367 designs against Flye's 362 in 37.6
  minutes against 163, never missed a clone Flye got right, had none of Flye's 25 timeouts or
  its ~46 GB memory spikes, and gave the same output on identical re-runs where Flye's answer
  on hard clones changed.
  Flye stays as the fallback for what the benchmark does not cover (large or repeat-rich
  plasmids), run only where miniasm fails or disagrees with the size the reads show, and on
  an ordinary read draw: the long-read draw it used to get raised the minimum overlap Flye
  picks from the read N50, and 40 of the 43 Flye runs that asked for an overlap at least the
  plasmid's length produced nothing.
- **Medaka's steps run directly.** medaka_consensus starts Python and torch six times before
  it aligns a read, 14.5 s of a 22 s polish. Polish now runs the three real steps with the
  wrapper's own arguments and resolves the model once per process. Output is byte-identical
  (279 of 279 files on 16 barcodes) and polish CPU fell 2.4x.
- **Medaka starts once per polish, not three times.** The model check, `medaka inference` and
  `medaka sequence` each started a Python process that imported medaka and torch (about 2.9
  CPU-s and 660 MB) before doing anything. They now share one process: it checks the model
  while the reads are aligned, then runs both steps with the same arguments, environment,
  threads, time budget and fallbacks. On 6 sup and 3 hac barcodes of FBC24981 the polished
  sequences are byte-identical, and polish CPU fell from 10.9 to 7.0 s per sup barcode and
  from 27.8 to 15.2 s per hac barcode (hac is polished twice, with two models). Peak memory
  is unchanged (0.95 GB, Medaka's inference).
- **Medaka starts once per worker, not once per polish.** That one start-up still imported
  medaka and torch (about 2.5 CPU-s) for every barcode, twice for hac reads. Each pipeline
  worker now keeps one helper process with medaka loaded and sends it every polish, with that
  polish's arguments, environment, temp dir, threads and time budget. It is restarted after a
  timeout, a crash or a failed step (each surfaces exactly as before), when its environment
  changes, and every 50 polishes (`PLASVALIDATE_MEDAKA_HELPER_REQUESTS`). In the portal, where
  RQ forks a process per job, the helper belongs to a small process the RQ worker starts, and
  jobs ask it over a Unix socket; a job that is killed stops its polish there too.
  `PLASVALIDATE_MEDAKA_HELPER=0` starts Medaka afresh for each polish. On 10 sup and 10 hac
  barcodes of FBC24981, 5 per worker, every polished sequence is byte-identical (also through
  the portal's path, 10 jobs on one helper), and polish CPU fell from 5.7 to 3.3 s per sup
  barcode and from 11.6 to 6.6 s per hac barcode. The cost is memory held between polishes:
  the helper is about 0.6 GB resident when it starts and 0.9 GB once it has polished, against
  a peak of 0.91 GB during a polish (as before).
- **hac reads are aligned once for both models.** The bacterial model's pass aligned the same
  reads to the same draft with the same mini_align settings as the hac model's pass, which
  had just deleted its alignment. The hac pass now keeps it until the bacterial pass has used
  it, then it is deleted; the bacterial pass takes it only when its own alignment command and
  reads would be the same, and aligns as before otherwise. On 10 hac barcodes of FBC24981 the
  hybrid and both models' sequences are byte-identical, and polish CPU fell from 6.6 to 4.7 s
  per barcode.
- **Refine no longer holds every read.** Its read order (whole-plasmid reads first, by a hash
  of the read ID) was built by loading the whole barcode, about 2 bytes per base: ~2 GB for
  a 1 Gb barcode. It now keeps each read's hash and length, plus the first reads in order up
  to 32 Mb, and reads the file again only if it needs more, so memory no longer grows with
  the reads. The order, and so the output, is the same: byte-identical on 6 sup barcodes of
  FBC24981, where peak memory fell from 123-276 MB to 109-115 MB at 0.0-0.4 s more per
  barcode.
- **The read-guided consensus no longer needs 19 GB.** abPOA reserves its whole matrix
  (graph nodes x read length) and the band it touches widens with every read, so one POA of
  60 whole reads grew with the square of the plasmid length: 19.1 GB on ELP p12 (22 kb) and
  5.9 GB on p10 (11.7 kb), with nothing to stop it on a portal worker (pyabpoa can't turn on
  abPOA's own seeding, and a memory cap makes abPOA exit and take the worker with it). It
  now runs on 1 kb windows of the seed read, each read cut where its alignment crosses the
  window ends, as racon does: 124 MB on p12 and 104 MB on p10. On simulated reads the peak
  rise is 47 MB at 6 kb and 52 MB at 24 kb, where one whole POA rose by 120 MB at 3 kb and
  1,014 MB at 12 kb. It also reads the barcode twice (lengths, then the reads nearest the
  full-length peak) instead of holding every read; the reads chosen are the same.
- **Rotation costs 0.5 s instead of 5 s, and the second Medaka pass is opt-in.** Polish already
  cuts reads at the draft's origin, so the first pass polishes the seam; on 16 barcodes rotated
  to their origin a second pass changed no base. `--repolish` turns it back on.
- **Intermediates are written plain while the disk has room.** Gzipping the intermediate read
  files cost about 12% of a run's CPU. They are now plain below 50% disk use and gzip from 50%
  (`--compress auto`, the default), a barcode that arrives as one plain FASTQ is linked rather
  than copied, and the biggest barcodes start first so none is left running alone at the end.
  Output is byte-identical either way.
- **Gzip goes through ISA-L.** python-isal writes the same gzip format at level 1 about 2.5
  times faster than Python's gzip and reads it about 2.6 times faster (409 MB of FASTQ: 6.6 s
  to 2.6 s to write, 2.2 s to 0.83 s to read), its files are slightly smaller (170 MB against
  177), and Python's gzip reads them back byte for byte. Every gzip read and write in the
  engine and portal now goes through one helper in `fastq.py`, which falls back to Python's
  gzip when python-isal is not installed. ISA-L has levels 0-3, so a level above 3 asks for
  its best, 3. On three FBC24981 barcodes with gzip intermediates the delivered sequences and
  QC verdicts are identical, and the stages' CPU (three barcodes summed, mean of 3-4 runs)
  fell from 11.7 s to 5.9 s for trim and 7.7 s to 3.5 s for subsampling; with each barcode
  in four plain chunks, concat fell from 7.7 s to 1.5 s.
- **A read's mean quality is computed with numpy.** Trim added up each read's per-base error
  probabilities in a Python loop. numpy now looks them up in one pass and adds them with a
  cumulative sum, which runs left to right like the loop, so every read's value is the same
  float to the last bit (numpy's pairwise `.mean()` would differ by about 1e-14 and could move
  a read sitting exactly on the threshold). It is the one function every step uses for mean
  quality. On the same three barcodes all 68,811 reads get the same value, the kept reads are
  byte-identical, and trim CPU fell from 5.6 s to 3.7 s.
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
- **A plasmid that has been annotated before is not annotated again.** pLannotate takes 6-9 s
  a barcode, most of it the Infernal search, and the same sequence always gives the same
  annotation: the benchmark has 96 sequences across 384 barcodes, and core facilities and
  portal users re-run constructs. Annotation is now copied from a cache keyed on the
  sequence's bases (not the barcode or FASTA header, so another barcode or flow cell hits;
  a file of several records adds their headers, see Accuracy),
  the pLannotate install and its databases, and its options. On FBC24981 barcodes 01, 05 and
  10, and barcode01 of FBC27737 (the same plasmid as FBC24981's), the annotate stage took
  0.01 s on a hit against 5.9-6.4 s on a miss, and the annotation files and report data were
  identical with and without the cache. The map's Bokeh element ids are the exception, which
  pLannotate makes up afresh every run anyway, and a hit sets the GenBank's date to the day,
  as pLannotate would. The least recently used entries go once the cache passes 2 GB, and
  `--no-annotate-cache` turns it off. The portal keeps one cache for everyone under its data
  directory, dropping entries unused for 30 days; since a fast annotation shows that someone
  has annotated that exact sequence there before, `PLASVALIDATE_ANNOTATE_CACHE_PER_USER=1`
  gives each user their own.

Measured against EPI2ME `wf-clone-validation` on the same machine with the same 12 CPUs and
nothing else running, with PlasValidate given only the reads and EPI2ME given every clone's
expected size: **372/384 in 20.8 min against 348/384 in 5.6 hours** (EPI2ME's published Canu
configuration; three PlasValidate runs of 1,243-1,247 s, byte-identical). That is 3.4
CPU-hours against 16.7. PlasValidate's polishing used the machine's GPU and EPI2ME's the CPU,
and CPU-hours leave GPU time out; on 3 hac samples, Medaka on the CPU gave the same sequence in
about the same time (8-11 s a sample either way). One thread per worker is fastest: on 64 barcodes with 16
threads (on the release candidate), 16 workers x 1 thread took 199 s, 8 x 2 took 210 s and 4 x 4
took 278 s. The read checks counting plasmid depth rather than all bases (Accuracy) cost 4.5%
(19.9 to 20.8 min): the base-support pileup now reads its full depth on host-heavy samples.

On ELP p12, a plasmid outside the benchmark (22,256 bp, 82% repeat), on the same 4 CPUs, EPI2ME's
published configuration took 8.1 hours and delivered 21,954 bp, 302 bp short of the design with
20 further differences, reported as "Completed successfully"; PlasValidate took 93 minutes and
delivered the design exactly, with a WARN that says why it looked twice. Canu refuses to run p12
on fewer than 4 CPUs; PlasValidate runs on one. (EPI2ME needed `--override_basecaller_cfg` for
the public reads, which carry no basecaller model.) The speed-ups
since the first release candidate (25.9 min, 4.8 CPU-hours) came from ISA-L gzip, mean read
quality in numpy, one Medaka process per worker that stays loaded, the hac reads' alignment
shared by both Medaka models, and the annotation cache. A 3-subsample setting saved little,
because with miniasm the default usually stops after 4 subsamples.

### Command line and outputs

- **A failed polish FAILs, and the run says so at the end.** When Medaka failed, the sample
  shipped its un-polished draft with a WARN and the run ended quietly. On a machine whose GPU
  another job was using (Medaka uses one when it can), 71 of 384 hac polishes ran out of GPU
  memory that way and the run looked like a regression of the engine. The sample now FAILs, the
  reason names the cause (a GPU that ran out of memory: run again with it free, or hide it with
  CUDA_VISIBLE_DEVICES=''), the report's polish row is red, and the command line lists the
  failed samples at the end and exits with status 2. The portal's job time limit, which the
  job queue raises inside the job, was caught as a failed polish when it struck during Medaka,
  so the job ran on past its limit; it now ends the job as a timed-out error.
- **A barcode whose worker is killed is that barcode's error, not a hang.** The barcodes ran in
  a multiprocessing.Pool, which never returns a task whose worker was killed, so one
  out-of-memory barcode hung the whole run. They now go to long-lived workers one at a time:
  a dead worker's barcode is recorded as an error, which QC FAILs, and a fresh worker takes the
  rest.

- **Nothing fails silently.** `auto` exits non-zero when any barcode errored, a failed barcode
  leaves `_error.json` (the step and the error), and QC lists it with that reason instead of
  leaving it out of `qc_summary.tsv`. A barcode the draw refused says why (too few reads, or
  below the minimum size), and QC names damaged read files it salvaged reads from.
- **Every barcode records what produced it.** `provenance.json` holds the PlasValidate
  version, the tool versions, the assemblers configured and whether intermediates were
  compressed, and `_timings.json` now records each step's CPU and peak memory.
- **Re-running into the same folder gives a fresh run's result.** Stage output from an earlier
  run (a 10b_polish, a 12_variants from a run with references, a host-filtered read set) used
  to outrank or feed the new run; it is cleared from the stage a run starts at. A re-run is
  byte-identical to a fresh run in all 154 files.
- **Sample sheets are read as spreadsheets export them.** Barcodes are matched to folders
  ignoring case and zero padding (Barcode1 finds barcode01), the delimiter is sniffed, cp1252
  is read, a barcode listed twice is refused, and a decimal comma no longer turns 4690,0 into
  46,900 bp. A sheet that matches none of the barcodes is an error before anything runs.
- **Reads folders from real machines work.** macOS `._` files are skipped, FASTQ and gzip are
  recognised in any case, a truncated gzip keeps its complete reads (named in
  `salvaged_chunks.tsv`) instead of failing the barcode, and a folder of BAM or FASTA says so.
- **The report states what the reads are made of.** The Sequencing summary and
  `qc_summary.tsv` give the plasmid purity (the share of plasmid-length reads the delivered
  sequence explains end to end) and the share of non-plasmid reads (reads that barely align to
  it: host DNA, debris, other molecules), split into E. coli (mapped to the bundled K-12
  MG1655 genome, NC_000913.3) and other DNA (`--no-ecoli-split` turns the split off). They are
  informative only and change no verdict. On
  the 384 hac clones the median purity is 99.4% (barcode11, a mixture, 33-50%) and the median
  non-plasmid share 1.6%; on a set of dilute Tn5 libraries it is 16.7%.
- **The report says what the data shows, not what to do in the lab.** The mixed-clone FAIL and
  its banner no longer tell the user to re-streak and pick a single colony. The only advice
  PlasValidate gives is about running PlasValidate, such as running again with the expected size.
- **The help describes the whole pipeline**: all 15 stages, and what `--start` reuses.
- **A batch run's QC uses each barcode's own settings.** The QC settings (the coverage a
  consensus must reach, the size window and so on) are saved in each barcode's folder, but QC
  for an `auto` run read them from the top of the run, found none and used the built-in
  defaults. So a consensus backed by less than the target coverage never failed, and the
  low-depth warning started at 30x instead of the 60x target. The portal was not affected. No
  full-depth benchmark verdict changes; on a 50x copy of the benchmark all 360 WARNs became
  FAILs, as the portal gives them (on 2de9cd3).
- **The optional Clair3 variant backend is removed.** Its read-level calls replaced the
  comparison of the delivered sequence with the design, so a consensus error the reads don't
  carry came out "identical" and passed. It was opt-in and command-line only. Its options
  (`--variants-backend`, `--clair3-model`, `--clair3-cmd`) go too, and a saved configuration
  that set it is ignored.
- **The command line and the configuration page offer the same settings.** The QC
  thresholds (`--qc-predict-size-warn`, `--qc-size-window-lo`, `--qc-size-window-hi`,
  `--qc-min-agree-columns`, `--qc-min-consensus-depth`, `--qc-disable-tandem-fail`), the
  consensus read filters (`--refine-min-agreement`, `--align-min-mapq`,
  `--align-min-identity`, `--align-min-read-frac`, `--no-all-reads`), the read-check filters
  (`--support-min-identity`, `--support-min-read-frac`) and the annotation cache's age limit
  (`--annotate-cache-days`) had no flag, so a command-line run could not match a portal
  configuration. The page gains "Assemble from (share of target coverage)" and "Polishing
  timeout (s)". Every QC flag is held to the page's range, with the range named. The README's
  new Pipeline settings section lists every setting with its flag, default and range, and
  the settings offered on only one of the two, or neither, are listed in
  `validation_engine/config.py` with the reason; tests keep the lists, the page, the flags and
  the README in step.

### The web server

- **One configuration, called Default.** The portal no longer seeds a Fast preset. An A/B of
  every setting (294 changes, each at -80% to +80% or flipped, on 16 hard samples, and the 10
  that helped re-tested on 93) found nothing worth a second configuration: at full depth
  nothing beat the defaults, and the one change that helped, assembling from 24x, is now the
  default. "Fast" in an older sample sheet still means the default. An untouched, unused copy
  of the old 3-subsample Fast preset is removed; one a user edited or used is kept, renamed
  "Fast (legacy)".
- **No-login runs work end to end.** An upload of up to 96 barcodes now lands on its own
  shareable run page listing every sample with live status, instead of returning only the
  first barcode's report (the rest were unreachable without an account).
- **A no-login sample can be compared against its design.** Comparing needed an account (a
  saved reference set). Each finished sample of a no-login run now has **Compare to a
  design**: upload a FASTA or GenBank file, up to 1 MB, and the same check an account gets
  runs on the no-login lane, with its report under the sample's own link. One comparison runs
  at a time per sample and per visitor (by the address every no-login limit uses), up to 10
  per sample, and a design file holds up to 100 sequences. A comparison whose worker is lost
  (killed, out of memory, a restart) is failed by the watchdog, so it can't hold the slot. The design is deleted with the
  run, and a signed-in owner's shared report stays read-only. The one-click sample run's
  design can be downloaded from the demo page to try it.
- **Retention** is now 7 days of raw reads and 30 days of results for signed-in users, and
  24 hours / 7 days without an account. One policy drives the deletion jobs, the countdown
  clocks and the wording, so they cannot drift apart.
- **Capacity guards:** no-login uploads pause at 75% disk and signed-in uploads at 90%, with
  the reason shown; the per-user quota (now 50 GB) is enforced on every write rather than only
  when an upload starts. No-login limits hold per client whatever the client does: 96
  barcodes, 5 GB across at most three open uploads, and one run at a time, with an IPv6
  client counted by its /64.
- **Safety caps on every job:** a 10 minute Medaka timeout (the longest pass on the benchmark
  took 116 s) and a 16 GB memory cap on the assembler (one benchmark barcode drove Flye to
  ~46 GB). A configuration can tighten the caps but not lift them. The CLI keeps both off, so
  its output is unchanged.
- **Security:** upload bodies are read only after the request is allowed, straight to their
  destination, so an unauthenticated request can no longer fill the disk; a GitHub sign-in
  never enters an existing password account (the owner signs in with the password and links
  GitHub from the console); downloads and exports are read only from the owner's deliverables
  tree; `createuser` no longer takes a password on the command line; and tests now fail if any
  ownership, password or ban check is removed. A no-login client is known only by its IP (or
  IPv6 /64), which a whole campus shares behind NAT, so a refused second upload, or a click on
  "Run sample data", no longer hands over the link to the run already going from that network.
  FastAPI's /docs, /redoc and /openapi.json, a map of every route that nothing in the portal
  uses, are no longer served.
- **Reliability:** `plasvalidate serve` exits non-zero when its web tier dies, so systemd
  restarts it; jobs the queue lost in a Redis restart are queued again; the watchdog no longer
  stops a healthy multi-size job after 15 minutes; the live report shows progress again; and
  downloads work for any sample name, pUC19-ΔlacZ included. `scripts/redeploy.sh` now drains
  the queue first (`plasvalidate drain`): running barcodes finish instead of being killed and
  ending as errored, and the workers resume only once the new code answers. HEAD requests
  are answered like GET without the body; they got a 405 on every page, so uptime monitors
  and `curl -I` saw a working site as down.
- **Uploads:** a folder of differently named FASTQs is refused rather than merged into one
  barcode, `fastq_fail` is skipped, and extensions are matched in any case. Saving a
  configuration keeps what the form shows (it used to switch off every on-by-default option
  the configuration hadn't stored, the read-guided consensus and the mixed-clone check
  among them). `PLASVALIDATE_MAX_REF_SET_MB` now sets the reference-set limit; a hard-coded
  32 MB request cap used to override it.
- **Scale fixes:** the console poll went from 492 queries to 5, the retention sweeps from
  ~9,700 queries and 1.7 s per minute to one query, SQLite runs in WAL mode (it was taking an
  exclusive lock that blocked every reader), `sample.run_id` is indexed, the console is
  paginated, exports stream instead of buffering, and uploads no longer block the event loop.
- **Privacy:** the lab/customer autocomplete listed every user's labels; it is scoped to the
  viewer's own. The site has a privacy statement, and the public pages say that the analysis
  runs on the server, not in the browser.
- **Reports:** the report describes what the run actually did (the assembler that ran, the
  real replicate agreement, the sample's own depth, where the sequence starts), finishes when
  annotation is switched off, and names the tool versions. The base viewer shows each base's
  percentage and deletions on click, and the live view waits for the support track instead of
  finishing without it. The /demo report is rebuilt from the current pipeline, with a script
  to rebuild it.

- **Cross-contamination on the run page.** When a sample's reads include another sample's
  plasmid (the cross-check above), a MIX flag sits beside its verdict and a Cross-contamination
  card above the table lists each such sample: "barcode11 contains 2 other plasmids · 48% of
  its plasmid-length reads", with each plasmid on hover. Both run pages show it, live. The
  configure screen has a switch to turn the check off for a run; a no-login run always has it.
  A SAME flag marks a sample whose plasmid another sample also delivered, and the card lists
  each such group. The labels describe the run as it last finished: queueing, clearing or
  removing a sample clears them, and they come back once every sample has finished.
- **Long feature names fit on the plasmid map.** Labels on the left of the map ran off its
  edge: the demo report's "AmpR promoter" showed as "romoter". The map now widens to fit its
  longest label, keeping the circle centred.
- **A front page.** `/` sent visitors straight to the demo page. It now opens on a landing page
  in the sign-in page's style: what PlasValidate does, one click to the no-login upload or the
  example, three cards (372 of 376 clones exact from the reads alone, against 348 for EPI2ME
  given each expected size and 345 in Oxford Nanopore's published results; 21 min against 5.6 h
  on the same 12 CPUs; what each report adds), a preview of a real report, and how it works in
  three steps. Each comparison links to a new Guide section, "How we measured", with the
  dataset, both tools' settings, wall and CPU time, what the misses are, and the hac figures.
  Signed-in users still land on their console.
- **The configuration page offers what 1.0 runs with.** The consensus read choice and its
  reads per strand (the report's "about 600x each"), the hac second polish and the E. coli
  split can now be set, from the page and the command line (`--refine-selection`,
  `--refine-strand-x`, `--no-hac-hybrid`). The help says how hac and sup reads are polished,
  "Max consensus coverage" says it only applies to the older read choice, and the three
  settings all called "read consensus" have distinct names. The settings sit under headings
  (reads and sampling, assembly, consensus, polishing, read checks, orientation), and the
  built-in default shows On/Off and readable choices. Saving a configuration from the page
  failed: the Report section drew the base-support depth limit, a number, as an on/off switch,
  so the browser sent "on" and the save was refused. It is a number field again.
- **A fastq_pass folder can be dragged onto the upload box**, on Register a run and on the
  no-login upload. The box looked like a drop zone but took no drop.
- **The cookie notice closes.** Its inline style overrode the attribute that hid it, so it
  showed on every page and OK did nothing visible.
- **Two web workers by default, not four.** The site's own requests need little CPU next to
  the pipeline, so on the 8-core production server the default now leaves 6 cores for
  barcodes instead of 4. `--web-workers` and `PLASVALIDATE_WEB_WORKERS` still set it.
- **The 16 GB Flye cap is measured, and a sample that hits it says so.** On the read draw
  the Flye fallback gets (180x, one thread), Flye's peak memory was 0.20 GB on 6.3 and 7.2 kb
  plasmids, 0.21 GB on an 11.7 kb one and 0.77 GB on the largest to hand (22 kb; 1.08 GB
  given all 746 of its reads). The cap limits address space, though, and Flye reserves
  4.6-4.9 GB of it whatever the plasmid, at 1 or 4 threads (its samtools sort asks for 4
  threads x 1 GB), so a cap below about 5 GB fails every Flye run (a 2 GB cap did); 16 GB is
  over 3x that. A Flye run that hit the cap was logged as "Error running
  minimap2" and, when nothing else assembled, its sample said only "no assembly produced".
  The log and the sample's QC now say "Flye ran out of its 16 GB memory limit". The cap
  holds Flye's own processes, so the worker carries on.
- **The report's single-clone row shows the mixture checks' warnings.** When QC warned that
  a second plasmid was possible but the reads were too few to be sure, that there were too few
  plasmid-length reads to check, that no reads aligned to check for a mixed clone, or that too
  few reads spanned the positions that vary, the checklist row still read green "one
  population". It now turns amber and says which, in short.
- **The report no longer says only signed-in users can compare to a design.** Its methods
  text said so on every report without a reference, though a no-login sample has Compare to a
  design too. It now says to compare it with a design from the sample's run page. The /demo
  report is rebuilt with the new wording.
- **Each visitor's sample run is their own.** A second "Run sample data" click from the same
  network, while the first was going, opened the run already going. Visitors can now attach
  design comparisons to a sample run, so two people behind one NAT saw each other's uploads.
  The second click now gets the same note as a second upload: a run from this network is in
  progress, and its page is the link its starter was given. One no-login run at a time per
  network still holds, and each sample run is kept 7 days, like any no-login run.
- **The configuration form refuses settings that would break a run or switch a check off.**
  It checked only that a number was a number, so a mixed-clone purity of 5 (every sample
  failed as mixed), a structural-variant fraction of 1.5 (none could be called), 0 or -3
  subsamples, a minimum plasmid size of -1 and a Medaka model of `../../etc/passwd` (Medaka
  takes any existing path as a model file) were all saved. Every numeric setting now has a
  range in which its check still means something: a mixed-clone purity of 0.6 to 0.99 (at
  0.5 or less no mixed clone can be called, since the second population is at most half the
  reads), a structural-variant share of 0.01 to 0.5, an agreement floor of 0.5 to 0.9, a
  size window of 0.5-0.95 to 1.05-2 times the expected size, at least 20x of depth (or 0 for
  the default rule), and at least 2 subsamples so the replicates can be compared. The QC
  settings' ranges live in the engine (`QC_SETTING_RANGES`), and each number's help on the
  form says what it may be. The Medaka model is a menu of the consensus models installed on
  the server (or auto), and a bad value is refused with the setting and its range named. A
  value saved before this runs at the nearest end of its range, and one that isn't a number
  runs the default; either is logged. A model saved before this runs the default. The
  structural-variant minimum length, a QC setting the form lacked, is on it. The consensus read choice and its reads per strand now count as QC settings,
  so a report made with either changed names it beside the verdict.
- **The cross-check labels keep up with the run.** Renaming a sample left its old name in
  the other samples' labels ("barcode02 (pUC-GFP) 20%" after it became pUC-RFP): the labels
  now store the other samples by barcode and add their names as they are shown. Force-killing
  the last running sample never brought the labels: it now queues them, as removing a sample
  does. An archived copy of a run kept no labels; it now keeps them, and the run's switch.
- **Small hardening fixes.** The cross-check labels went into a report ahead of its
  `<meta charset>`, which could garble the characters of a downloaded report; they now go at
  the end of the head. An upload whose FASTQ name starts with a dot is refused as it arrives,
  with the file named and why: the pipeline skips hidden files, so a folder of them failed at
  the end with an error naming the server's path. An upload whose name is too long for a file
  name (255 bytes, 252 for a FASTQ that may be gzipped on arrival) is refused the same way;
  it was a 500. An ID that isn't a whole number from 1 to the database's largest
  (`/samples/99999999999999999999/report`, `/configurations/<4,301 digits>`, `-5`, `+5`,
  `5_000`, `5.0`, `²`) is a 404 like
  any missing one, not a 500 or a 422, and a number too large for the database anywhere else
  is a 404 too. The check reads each route's IDs without FastAPI's private helper, which
  FastAPI 0.142 removed: on a fresh install every page with an ID was a 500. Every response now carries `X-Content-Type-Options: nosniff` and
  `Content-Security-Policy: frame-ancestors 'self'`; nothing in the portal frames a page.
- **The report header counts every warning.** A size conflict, a long repeat the read-guided
  draft did not rescue, polishing with Medaka's default model, and a reference that matched
  no barcode (or could not be used) warned only in the banner, so the header read "WARN ·
  14/14 QC checks". Each now shows on the checklist in amber: a "Replicates settle on one
  size" row for the first two, the "Consensus polished" row for the model, and a "Matches the
  reference" row for the reference. A check switched off in the run's settings and a damaged
  read file did the same: with the mixed-clone check off the Single clone row vanished, and
  with the tandem check off its row read "unique sequence". The Single clone, No structural
  variants and Not a tandem duplication rows now say "not checked: switched off in this
  run's settings" in amber, and a "Read files intact" row names a damaged file. Any warning
  or failure no row shows gets an "Other warnings" (or "Other failures") row listing it, also
  when other rows are amber or red, so the header never counts every check as passed beside a
  WARN or FAIL and no reason goes unlisted (on 1,920 real samples every reason has a row of
  its own). A clean sample's
  checklist is unchanged.

### Packaging and testing

- CI installs the real dependencies and runs both suites on Python 3.10-3.12. numpy is
  declared (a pip-only install could not start the engine), and a test fails any third-party
  import that `pyproject.toml` doesn't declare. Biopython is the optional `genbank` extra.
- `environment.lock.yml` pins the exact toolchain behind these numbers; `environment.yml`
  floors each tool at it. dnaapler, MMseqs2 and Pyrodigal are gone.
- `THIRD-PARTY-NOTICES.md` covers every tool and library, and ships in the sdist and wheel.
  The licence is declared as the SPDX expression CC-BY-NC-4.0.
- The benchmark driver and the strict design scorer are in `scripts/benchmark/`, so the
  numbers here can be reproduced from the repo.
- `run_barcode`'s stage wiring and the design scorer have tests that run the code rather than
  grep it, and neither suite leaves files in /tmp.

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
- **Pinning Medaka's model instead of letting it auto-select.** No saving: the wrapper
  unpacked the model tarball seven times per pass either way. Running Medaka's steps directly
  removed that instead (see Speed).
- **Rotating to a start gene (dnaA, repA, terL) with dnaapler.** Cloning vectors carry none of
  them, so it rotated nothing on 768 of 768 runs, for 7% of the CPU and 0.9 GB of memory.
- **numpy's `.mean()` for the per-read mean quality in trim.** Its pairwise sum moves the
  computed quality by ~1e-12, which could flip a read sitting exactly on the quality threshold;
  the cumulative sum in Speed adds left to right like the loop and matches it to the last bit.

### Known limits

- **Some samples differ from their published design.** On 12 of 384 samples (barcodes 02, 19 and 51, on all four
  flow cells) our sequence is byte-identical to EPI2ME's and differs from the published design
  by a single base. For 02 and 19, 99.7% and 97% of the reads carry the difference (barcode19's
  is a homopolymer one base shorter). We did not make or sequence these clones, and the dataset
  does not say how its designs were checked, so we cannot say whether the clone or the published
  design is wrong. barcode51 is a mixture, about 70% of its reads carrying the variant and 30%
  the design's base, which 1.0 flags. The 376 basis leaves out 02 and 19 and counts barcode51
  as a miss.
- **Below 60x consensus depth every sample FAILs on depth**, whether or not it matches the design. At 50x and 30x,
  365 and 361 of the 384 sequences match the design and all of them FAIL, so "no sequence that
  differs from the design passes" holds there only because nothing passes. At 100x, 369 match
  and the 15 that differ warn or fail.
- **Minorities have a floor.** Measured on mixtures of real sup and hac reads of three plasmids of 2.7 to 7.2 kb at 100x to 2,000x (15 runs per setting, 5 for the plasmid sharing the backbone), a minority under these shares of the molecules can pass: an unrelated second plasmid 15-20%, a second plasmid sharing the backbone 15-30%, a one-base second version 22-30%, a 10 bp deletion 30% (50% on sup at 100x), a mixed clone 22-25%, a 500 bp deletion 25-40% and a 1.3 kb insertion 20%. A second
  plasmid seen in fewer than 25 plasmid-length reads is not failed.
- **On small plasmids a mid-sized minority deletion or insertion can be missed.** On a plasmid
  under about 4 kb, a read crossing the junction of a 0.6-1.3 kb deletion, or of an insertion of
  about 0.8 kb, leaves 300-800 bp on each side, which the aligner neither aligns through nor
  splits into two pieces, so the structural check sees one piece: an 800 bp deletion in 30% of a
  3 kb plasmid was found 0 of 3 times, IS1 (768 bp) 1 of 4. Re-aligning unaligned read ends
  finds them in simulation and is planned.
- **Without a design, a clone whose reads all agree PASSes even if it differs from its
  design.** barcode02, whose reads differ from its design, does so on every flow cell. Only validation against the design catches
  it.
- **`hac` reads leave more sequences that differ from the design than `sup`.** 353 of 384 match
  on `hac`, against 372 on `sup`. Of the 31 that differ, 26 warn, 1 fails and 4 pass (barcode02,
  whose reads differ from its design).
- **`hac` reads warn on more sequences that match the design.** 53 of 353 such `hac` sequences warn or
  fail, mostly for homopolymer lengths the reads disagree on; on `sup`, 34 of 372 (8 of them the
  barcode11 and barcode17 mixtures). Judging a
  run by the strand that reads it cleanly would clear some of them, but on the benchmark it
  sits too close to clearing a wrong one, so it isn't done.
- **Tested on plasmids grown in E. coli.** The methylation sites excused are E. coli's (Dam
  GATC, Dcm CCWGG) and the host share names E. coli; a plasmid grown in yeast, Bacillus,
  Agrobacterium or Streptomyces meets other modifications that no public dataset lets us test.
- **A one-base `hac` error in a homopolymer is not always flagged.** On FBC27737 barcode91
  lacks one G of a run of eight, and no check points at that run; the sample warns for other
  homopolymer lengths.
- **A second version near 20% of the reads sits on the line.** barcode68 carries barcode69's
  10 bp deletion in 16-20% of its reads; with reads sampled by their ID it now passes on all four
  flow cells, and a slightly different sample of reads could flag it.
- **Repeat-rich plasmids are the hardest case, and repeat copy number can be missed.** On the
  eight ELP repeat plasmids five come out exact, including the 22 kb p12. Of the other three, two
  get a verdict that says why: p07 is a near 50:50 mixture of two repeat lengths (52% of reads
  lack 46 bp the delivered sequence has) and FAILs as most reads disagreeing; p11 has only 34
  reads of its 19 kb plasmid among a majority of another sample's plasmid, and FAILs as a
  mixture at 5x. The third, p10, gains one 240 bp repeat unit, and no check points to it: only 3
  reads span the whole 11.9 kb plasmid, and its WARN is for Medaka's default model and read
  errors in the shared backbone, which p08, matching its design, carries too. The same reads
  give the same sequence and the same verdict every time. p10 and p12 were looked at in the
  review that led to the read-guided draft's rebuild, so for that step they are not held out.
- **Oxford Nanopore R10.4.1 reads.** The Medaka models and every threshold were set on R10.4.1
  data; R9.4.1 reads (no longer sold) get a warning and are untested.
- **Large tandem-repeat plasmids are slow, and on the server may not finish.** ELP p12 (22 kb,
  82% repeat) took 93 minutes on 4 CPUs at the command line; the server's time limit per sample
  (2 hours in 1.0.0, 4 hours from 1.0.2) can stop a plasmid like it.
- **Mixtures are failed, not separated.** A sample holding a second plasmid FAILs with the
  majority plasmid as its sequence. The second plasmid is not assembled, and which molecule is
  delivered can change between runs (the old 3-subsample setting shipped a different one for
  barcode11 on one flow cell). A second plasmid below 10% of the plasmid-length reads is not
  a FAIL: barcode26 carries one at 6.5-8.6%, which matches no other sample of the run.
- **The cross-check only knows the run's own plasmids.** A second plasmid from outside the run
  is not named. When the sequence delivered for a sample is another sample's plasmid, the
  sample is labelled as the same plasmid, but the reads of that plasmid still count as its own,
  so its share as a second plasmid is not given.
- **A homopolymer beside a methylation site depends on the draft.** barcode90 has a run of six
  Gs running into a GATC (Dam) site. The reads' support there depends on the draft they are
  aligned to, and Medaka's answer on that draft: the default is exact on all four flow cells,
  the old 3-subsample setting a base off on three.

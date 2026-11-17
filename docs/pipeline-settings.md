# Pipeline settings

The same settings drive the portal and the command line. In the portal they are the fields of
a configuration (**Configs** in the menu; the built-in Default is the engine's own values);
on the command line they are flags of `validation-engine auto` and `run-barcode`. A value
outside a setting's range is refused, with the range named. The portal checks every setting.
The command line checks the settings the verdict depends on: the target coverage, the QC
thresholds, the consensus and read-check filters, and the mixed-clone and structural-variant
settings (outside its range such a setting switches its check off or fails every sample). It
takes its other flags as given. A configuration saved with a value that has since gone out
of range runs at the nearest end of the range, and the worker logs it. A report names any QC
setting that differs from its default beside the verdict.

| Setting (configuration page) | Command line | Default | Allowed |
|---|---|---|---|
| Read QC, Assembly & plasmid map, Annotation (features), Base-support viewer | - | on | on / off (the command line writes every output) |
| Annotation: Rfam RNA search | `--rfam` / `--no-rfam` | off (1.3.2; it ran before) | on / off; ignored with pLannotate's fast mode, which never runs it |
| Base-support depth limit (×) | `--support-max-depth` | 2000 | 0 (every read) to 100,000 |
| Linearisation: cut site or enzyme | `--cut-site` | none (not measured) | an enzyme's name from the engine's table, such as BsaI or EcoRI (a maker's -HF or -v2 suffix is fine), or 5 to 30 bases of A, C, G and T, as EPI2ME's `cut_site`; see [Linearisation](#linearisation) |
| Target coverage (×) | `--target-coverage` | 60 | 0 (keep every read) or 20 to 10,000 |
| Assemble from (share of target coverage) | `--min-coverage-frac` | 0.4 | 0.2 to 1 |
| Subsamples per batch | `--subsamples` | 4 | 2 to 24 |
| Max subsamples | `--max-subsamples` | 12 | 2 to 48 |
| Min read quality (Q) | `--min-quality` | 9 | 0 to 40 |
| Length bias | `--length-bias` | 0 | 0 to 4 |
| Min plasmid size (bp) | `--min-plasmid-size` | 1000 | 100 to 100,000 |
| Default approx size (bp) | `--sample-sheet` (`approx_size`) | predicted from the reads | 500 to 500,000 on the portal |
| Assembler | `--assembler` | miniasm | miniasm, flye, canu (where installed) |
| Fallback assembler | `--fallback-assembler` | flye | flye, miniasm, canu, none |
| Read-guided draft (when assembly fails) | `--no-read-consensus` | on | on / off |
| Read-guided draft: min full-length reads | `--read-consensus-min-reads` | 10 | 3 to 10,000 |
| Read-guided draft: min full-length fraction | `--read-consensus-min-fraction` | 0.15 | 0 to 0.9 |
| Reconcile tolerance | `--reconcile-tolerance` | 0.02 | 0 to 0.1 |
| Size-anchor tolerance | `--size-anchor-tol` | 0.03 | 0 to 0.2 |
| Hard retry on size conflict | `--no-hard-retry` | on | on / off |
| Two-pass sketch re-depth | `--two-pass-sketch` | off | on / off |
| Two-pass re-depth coverage (×) | `--sketch-redepth-coverage` | 100 | 20 to 1,000 |
| Assembly timeout (s) | `--flye-timeout` | 600 | 60 to 1,800 on the portal; 0 = no cap on the command line |
| Assembly memory cap (GB) | `--flye-max-gb` | 16 on the portal; 0 (no cap) on the command line | 1 to 16 on the portal |
| Consensus agreement floor | `--refine-min-agreement` | 0.7 | 0.5 to 0.9 |
| Read alignment min MAPQ | `--align-min-mapq` | 0 | 0 to 60 |
| Read alignment min identity | `--align-min-identity` | 0.9 | 0.6 to 0.99 |
| Read alignment min read fraction | `--align-min-read-frac` | 0.8 | 0.3 to 0.99 |
| Consensus read choice | `--refine-selection` | v3 (whole-plasmid reads first) | v3, file |
| Consensus reads per strand (×) | `--refine-strand-x` | 600 | 50 to 1,200 on the portal, 10,000 on the command line |
| Consensus: reads of any length | `--no-all-reads` | on | on / off |
| Max consensus coverage, first-reads choice (×) | `--refine-max-coverage` | 1000 | 0 (no cap) or 100 to 100,000 |
| Medaka model | `--medaka-model` | not given: the bacterial methylation model (hac reads: their hac model, then the bacterial model), or `r1041_e82_400bps_sup_v5.0.0` with methylation-aware polishing off. Given on the command line (1.3.1), it polishes every barcode in their place, in one pass, with no hac hybrid; the portal's choice is used only with methylation-aware polishing off | the models installed, or auto |
| Methylation-aware polishing | `--no-bacteria` | on | on / off |
| hac reads: also polish with the bacterial model | `--no-hac-hybrid` | on | on / off |
| Medaka depth limit (×) | `--medaka-max-depth` | 400 (counted on all bases; a limit on plasmid depth at 400x, 800x and 1200x was tested on 48 samples for 1.2 and changed no sequence, only the time) | 50 to 1,000 on the portal; 0 = every read on the command line |
| Polishing timeout (s) | `--medaka-timeout` | 600 on the portal; 0 (no cap) on the command line | 60 to 600 on the portal |
| Rotate-then-repolish | `--repolish` | off | on / off |
| Mixed-clone detection | `--no-heterogeneity` | on | on / off |
| Mixed-clone purity threshold | `--het-purity` | 0.9 | 0.6 to 0.99 |
| Mixed-clone min variable sites | `--het-min-variable` | 3 | 3 to 20 |
| Structural-variant verdict | `--no-structural` | on | on / off |
| Structural-variant min fraction | `--structural-min-fraction` | 0.15 | 0.01 to 0.5 |
| Structural-variant min length (bp) | `--structural-min-len` | 50 | 30 to 200 |
| E. coli share of non-plasmid reads | `--no-ecoli-split` | on | on / off |
| Read-check min identity | `--support-min-identity` | 0.7 | 0.6 to 0.9 |
| Read-check min read fraction | `--support-min-read-frac` | 0.4 | 0.2 to 0.8 |
| Canonical rotation (reference-free) | `--no-canonical-rotation` | on | on / off |
| Size-vs-prediction WARN | `--qc-predict-size-warn` | 0.3 | 0.05 to 1 |
| Expected-size window (low ×) | `--qc-size-window-lo` | 0.8 | 0.5 to 0.95 |
| Expected-size window (high ×) | `--qc-size-window-hi` | 1.5 | 1.05 to 2 |
| Min agreeing columns | `--qc-min-agree-columns` | 0.9 | 0.5 to 0.99 |
| Disable tandem-repeat FAIL | `--qc-disable-tandem-fail` | off | on / off |
| Minimum consensus depth (×) | `--qc-min-consensus-depth` | 0 (the target coverage, or 60× when that is 0) | 0 or 20 to 10,000 |

On the portal, cross-checking a run's samples against each other is the **Cross-check
samples** switch on the run's configure screen, beside **Submit to queue** (`--no-crosscheck`
on the command line). The annotation cache is the server's, set by its operator (see
[Configuration](configuration.md)).

**Presets.** Default is the engine's own values. **Fast** (1.3.1) is a second built-in,
quicker and less thorough: **Fast** in the portal's configuration list (and in a sample sheet's
`config` column), `--preset fast` on the command line. A flag given beside `--preset fast`
wins over the preset's value. Fast sets:

| Setting | Default | Fast |
|---|---|---|
| Subsamples per batch (`--subsamples`) | 4 | 3 |
| Consensus reads per strand (`--refine-strand-x`) | 600 | 300 |
| Base-support depth limit (`--support-max-depth`) | 2000 | 1000 |
| Read-check depth (`--support-check-depth`) | 2000 | 1000 |
| pLannotate fast mode (`--annotate-fast`) | off | on |
| Minority-clone test (`--no-coseg`) | on | off |
| Second plasmid's own assembly (`--no-second-plasmid`) | on | off |

It keeps every check that decides whether the sequence is right (assembly, circularity and the
reads across the seam, size, depth, agreement, most reads disagreeing, the comparison with a
design) and the mixed-clone FAIL. What it gives up: the minority-clone test and the second
plasmid's own assembly don't run, pLannotate names fewer features (no SwissProt protein names
or Rfam RNAs), and the consensus and the read checks use about half the reads. A
Fast report says so in its header and beside the verdict, and its QC checklist lists each check
it skipped as "not run (Fast)" (a grey row, not counted among the checks); `qc_summary.tsv`
gains `preset` and `not_run` columns, `qc.json` and `provenance.json` name the preset, and the
portal's run page marks the sample FAST. `--coseg`, `--second-plasmid` and `--no-annotate-fast`
turn the preset's choices back.

**Command line only.** These are set by the portal's operator, tied to inputs the portal
doesn't take, or assembly details the A/B of every setting found nothing in:

| Flag | Default | What it does |
|---|---|---|
| `--threads` | 1 | assembler and Medaka threads per barcode (with `-p` barcodes in parallel); once no barcode is left to start, the last ones' support pileup and annotation also take the threads of the workers left idle |
| `--compress` | auto | gzip intermediate read files: `auto` from half full, `on`, `off` (`--uncompressed` is `off`) |
| `--medaka-cmd` | `medaka_consensus` | how to invoke Medaka |
| `--no-annotate-cache` | cache on | run pLannotate on every plasmid |
| `--annotate-cache-dir` | `~/.cache/plasvalidate/plannotate` | where the annotation cache lives |
| `--annotate-cache-gb` | 2 | annotation cache size cap (0 = none) |
| `--annotate-cache-days` | 0 (keep) | drop cache entries unused this long |
| `--host-min-coverage` | 0.5 | with `-r`, drop reads whose host alignment covers this share of the read |
| `--basecaller-model NAME` | read from the headers | the basecaller model the reads came from (a name Medaka knows, such as `dna_r10.4.1_e8.2_400bps_sup@v4.3.0`), for reads whose headers don't name it: sup models the bacterial model suits get the bacterial model; hac ones their own model, then the bacterial model; others (R9, 260 bps) their own model, in one pass |
| `--offline` | off | stop before the run if a Medaka model the reads need isn't installed (also `PLASVALIDATE_OFFLINE=1`); install them with `validation-engine models fetch` |
| `--references` | none | the design, as FASTA or GenBank, or a folder of `<barcode>.fasta` designs, to rotate to and compare with |
| `--reference-match` | `name` | with several designs: `name` takes the one named after the barcode or alias; `closest` the one the plasmid differs from least, so the designs need no naming |
| `--insert-reference NAME` | none | check the design NAME as an insert (a region of the plasmid), unless it is within 5% of the plasmid's own length, when it is the whole design; repeat for several |
| `--primers FILE` | none | primer pairs to find each sample's insert by: a tab-separated file of name, 5′ primer and 3′ primer (each as ordered, 5′ to 3′), no header line, as EPI2ME reads. Each pair is looked for on both strands of the circular final sequence, and the stretch from one primer to the other, primers included, is written as `<alias>.insert.fasta` (`validation_engine export`), with where it sits in `<out>/inserts.tsv`. The inserts are then lined up (`lineup/`, `run_lineup.tsv`). A label only: no verdict changes |
| `--primer-mismatches` | 2 | most mismatches allowed in each primer's match, as EPI2ME's `primer_mismatch`; no insertions or deletions |
| `--line-up-plasmids` | off | (`auto`) line up the delivered plasmids that have no design but are within 2% of each other, and list where they differ (`lineup/plasmid_<n>.msa.fasta`, `run_lineup.tsv`). A label only |
| `--no-second-plasmid` | on | turn off assembling the reads a sample over the 10% second-plasmid line leaves (`16_second/`); `--second-plasmid` turns it back on under `--preset fast` |
| `--preset` | `default` | the built-in settings to start from: `default` or `fast` (above) |
| `--support-check-depth` | 2000 | the fewest x of reads the read checks pile up, whatever `--support-max-depth` says (500 to 100,000) |
| `--annotate-fast` / `--no-annotate-fast` | off | annotate with pLannotate's own fast mode: SnapGene and FPbase features only, no SwissProt protein names or Rfam RNAs |
| `--no-coseg` / `--coseg` | on | turn the minority-clone test (a WARN when differences travel together on the same reads in a few % of the molecules) off or back on |
| `--reorient-min-coverage` | 0.5 | skip rotation to a reference covering less than this share |
| `--min-length` / `--max-length` | 0 (off) | read length filters, as EPI2ME has |
| `--min-size` | 500 | read lengths below this are ignored when predicting the size |
| `--hist-bin` | 100 | read-length histogram bin (bp) |
| `--seed` | 0 | subsampling seed |
| `--read-window-low` / `--read-window-high` | 0 (off) | keep only reads within these shares of the predicted size (experimental; worse on small plasmids) |
| `--auto-length-bias` | 2 | length bias applied when the reads show the concatemer signature (0 = off) |
| `--max-read-multiple` | 4 | leave reads over this multiple of the size out of assembly draws (0 = off) |
| `--sketch-coverage` | 40 | with `--two-pass-sketch`, coverage of the sketch draw |
| `--no-deconcat-reads` | on | turn off read-level de-concatenation |
| `--deconcat-read-copy-tol` | 0.15 | how close to a whole multiple a read must be to be cut |
| `--deconcat-tolerance` | 0.2 | how close an assembly's unit must be to the size to be collapsed |
| `--anchor-confirm` | 3 | stop assembling once this many subsamples land on the size (0 = off) |
| `--hard-retry-coverage` | 3 | the hard retry's draw, as a multiple of the target coverage |
| `--polish-max-overlap` | 1000 | trim a polished sequence's end repeating its start, up to this many bp |
| `--ensemble` | off | not yet implemented: left out of the help, accepted so older scripts still run |
| `--no-repolish` | - | kept for older scripts; repolishing is off unless `--repolish` |

Run options of `auto`: the run folder, `-o/--output`, `-r/--host-reference` (turns host
filtering on), `-s/--start` (resume at a stage), `--sample-sheet` (alias and `approx_size` per
barcode, EPI2ME's `full_reference` and `insert_reference` designs, and its `host_reference`
host genome, which a barcode's row sets in place of `--host-reference`), `--ignore-sheet-references` (don't read those three columns, as before 1.3.1),
`--include-unclassified`, `--no-crosscheck` and `--no-progress`. A few knobs are
set by the pipeline itself and offered nowhere (the hard retry's own length bias, the
homopolymer re-call that lost exact matches at scale, the minority band a variable position must
fall in); `validation_engine/config.py` lists them with the reason for each.

## Linearisation

A plasmid used as an in-vitro transcription template is cut once to make it linear. Given the
site it was cut at, PlasValidate says how much of the sample was cut there. It is off unless a
cut site is given: `--cut-site` on the command line (every sample), a sample sheet's `cut_site`
column (that sample, winning over `--cut-site`; EPI2ME's sheets work unchanged), or
**Linearisation: cut site or enzyme** in a portal configuration (the sample sheet's column
wins there too). The value is an enzyme's name from the engine's table (its recognition
sequence is used) or the site's 5 to 30 bases.

The site is found on the delivered sequence, on both strands and across base 1, so no design is
needed. When it isn't there, or is there more than once, nothing is measured and the outputs
say which; when the sample's design has the site and the delivered sequence doesn't, they say
that too. The reads counted are those the read support uses, aligned to the delivered sequence,
so host DNA and short fragments are left out:

- a read **ends at the site** when an end of its alignment is within 10 bases of the site (so
  the cut on either strand, and a Type IIS enzyme's a few bases beyond its site, all count);
- a read **runs through it** when its alignment covers the site with 50 bases either side;
- any other read **ends elsewhere** and is not counted.

A cut molecule gives two read ends at the site whatever the kit: the rapid kit's transposase
makes it two reads with one end there each, and the ligation kit reads it whole, both ends
there. An uncut molecule gives one read through it. So the linearised share is
(ends / 2) / (ends / 2 + reads through), given with a Wilson 95% interval.

It is information only: no verdict or QC reason uses it, and a run without a cut site is
unchanged. It is written to `13_support/<barcode>.linearisation.tsv` (one row: the site, where
it is, the counts, the share and its interval, and the read ends in bins around the plasmid),
to `13_support/linearisation_summary.tsv` for the run, to `<alias>.linearisation.tsv` by
`validation_engine export`, and to `provenance.json` (a `linearisation` key beside the
`cut_site` setting). The report has a Linearisation section after the read support, the
portal's run page a % linearised column, and its results CSV the share and interval.

Tested on one plasmid's real rapid-kit reads cut in silico, not yet on laboratory mixes of cut
and uncut plasmid. While the plasmid assembled, the share came within a point of the true one.
A heavily cut sample often no longer assembled as the plasmid (on the rapid model from 90% cut,
on the ligation model at 99% and 100%, and once at 80%): the delivered sequence, when there was
one, lacked the site, so nothing was measured, and the sample failed or warned on its own checks.

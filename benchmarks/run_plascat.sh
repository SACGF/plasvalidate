#!/usr/bin/env bash
# Run PlasCAT (denovo_plasmid_assembly.py) over a barcode set, SEQUENTIALLY.
#
# Sequential is deliberate: the script never passes -t to Unicycler, so Unicycler
# defaults to every available core. One sample at a time therefore uses the whole
# machine per job, with no oversubscription. Running samples in parallel would have
# each Unicycler grab all cores at once and thrash.
#
# PlasCAT's cloud service and Bitbucket repo are both dead; the pipeline script in
# ./plascat/ was recovered from the Software Heritage archive (Apache-2.0, see LICENSE).
# Effectively: Filtlong -> rasusa (subsample) -> Unicycler (long-read-only).
#
# NOTE FOR THE MANUSCRIPT: PlasCAT REQUIRES an operator-supplied expected size (-s),
# taken here from the sample sheet's approx_size. PlasValidate is given no such size.
# Disclose this in Methods.
#
# Usage:
#   conda activate plascat
#   bash benchmarks/run_plascat.sh                    # comparison_96
#   SET=comparison_16 bash benchmarks/run_plascat.sh  # a different set
#   CLEAN=1 bash benchmarks/run_plascat.sh            # delete bulky intermediates as we go
#
# Resumable: samples with an existing final_assembly.fasta are skipped.
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SET="${SET:-comparison_96}"
FASTQ_DIR="$ROOT/ont_plasmid_validation/$SET/fastq_pass"
SHEET="$ROOT/ont_plasmid_validation/$SET/samplesheet.csv"
OUT="${OUT:-$ROOT/runs/plascat_$SET}"
SCRIPT="$ROOT/benchmarks/plascat/denovo_plasmid_assembly.py"
COVERAGE="${COVERAGE:-1000}"
CLEAN="${CLEAN:-0}"
SUMMARY="$OUT/plascat_summary.tsv"

# ---- preflight -------------------------------------------------------------
for t in filtlong rasusa unicycler; do
  command -v "$t" >/dev/null || { echo "ERROR: '$t' not on PATH. Did you 'conda activate plascat'?"; exit 1; }
done
# rasusa >=2.0 dropped '-i' and moved to subcommands; the script hardcodes the old syntax.
if ! rasusa --help 2>&1 | grep -qe '-i'; then
  echo "ERROR: the rasusa on PATH is not the 0.7.x CLI (no -i flag)."
  echo "       The recovered script calls 'rasusa -i ...'. Install rasusa=0.7.1."
  exit 1
fi
[ -f "$SHEET" ] || { echo "ERROR: no sample sheet at $SHEET"; exit 1; }
[ -d "$FASTQ_DIR" ] || { echo "ERROR: no reads at $FASTQ_DIR"; exit 1; }

mkdir -p "$OUT"
[ -f "$SUMMARY" ] || printf 'barcode\talias\tapprox_size\tstatus\tn_contigs\tlength\tcircular\tseconds\n' > "$SUMMARY"

total=$(tail -n +2 "$SHEET" | grep -c .)
echo "PlasCAT | set=$SET | $total samples | sequential, all cores per sample"
echo "out: $OUT"
echo

i=0
t0=$(date +%s)
# sheet columns: barcode,alias,approx_size
while IFS=, read -r bc alias approx; do
  [ "$bc" = "barcode" ] && continue                  # header
  bc="${bc//[$'\r\n ']/}"; alias="${alias//[$'\r\n ']/}"; approx="${approx//[$'\r\n ']/}"
  [ -n "$bc" ] || continue
  i=$((i+1))

  d="$FASTQ_DIR/$bc"
  if [ ! -d "$d" ]; then
    printf '[%3d/%d] %-12s SKIP (no read directory)\n' "$i" "$total" "$bc"
    printf '%s\t%s\t%s\tno_reads\t\t\t\t\n' "$bc" "$alias" "$approx" >> "$SUMMARY"
    continue
  fi

  # Resume: already finished?
  if [ -s "$OUT/$bc/final_assembly.fasta" ]; then
    printf '[%3d/%d] %-12s done already, skipping\n' "$i" "$total" "$bc"
    continue
  fi

  # One fastq per barcode in these sets -> pass it straight through (no 7 GB of copies).
  # Multi-file barcodes get concatenated once into $OUT/reads/.
  shopt -s nullglob
  files=("$d"/*.fastq.gz "$d"/*.fastq)
  shopt -u nullglob
  if [ ${#files[@]} -eq 0 ]; then
    printf '[%3d/%d] %-12s SKIP (no fastq)\n' "$i" "$total" "$bc"
    printf '%s\t%s\t%s\tno_reads\t\t\t\t\n' "$bc" "$alias" "$approx" >> "$SUMMARY"
    continue
  elif [ ${#files[@]} -eq 1 ]; then
    reads="${files[0]}"
  else
    mkdir -p "$OUT/reads"
    reads="$OUT/reads/$bc.fastq.gz"
    if [ ! -s "$reads" ]; then
      if [[ "${files[0]}" == *.gz ]]; then cat "${files[@]}" > "$reads"
      else cat "${files[@]}" | gzip -c > "$reads"; fi
    fi
  fi

  size="${approx:-5000}"        # script's own default is 5000 (its README's "6000" is stale)
  printf '[%3d/%d] %-12s %-12s -s %-7s ... ' "$i" "$total" "$bc" "$alias" "$size"

  s0=$(date +%s)
  # NB: never pass --rasusa; the flag is inverted and crashes in long-read-only mode.
  python "$SCRIPT" -l "$reads" -a "$alias" -d "$OUT/$bc" \
         -s "$size" -c "$COVERAGE" -v > "$OUT/$bc.log" 2>&1
  rc=$?
  s1=$(date +%s); secs=$((s1-s0))

  asm="$OUT/$bc/assembly.fasta"
  if [ $rc -eq 0 ] && [ -s "$OUT/$bc/final_assembly.fasta" ]; then
    n=$(grep -c '^>' "$asm" 2>/dev/null || echo 0)
    len=$(awk '/^>/{next}{n+=length($0)}END{print n+0}' "$asm" 2>/dev/null)
    if grep -q 'circular=true' "$asm" 2>/dev/null; then circ=yes; else circ=no; fi
    printf 'ok  %s bp, %s contig(s), circular=%s  [%ss]\n' "$len" "$n" "$circ" "$secs"
    printf '%s\t%s\t%s\tok\t%s\t%s\t%s\t%s\n' "$bc" "$alias" "$size" "$n" "$len" "$circ" "$secs" >> "$SUMMARY"
  else
    printf 'FAILED (rc=%s) [%ss] see %s.log\n' "$rc" "$secs" "$bc"
    printf '%s\t%s\t%s\tfailed\t\t\t\t%s\n' "$bc" "$alias" "$size" "$secs" >> "$SUMMARY"
  fi

  # Intermediates are the bulk of the footprint (filtered reads ~tens of MB/sample).
  if [ "$CLEAN" = "1" ]; then
    rm -f "$OUT/$bc"/*_filt.fastq.gz "$OUT/$bc"/*_filt_sub.fastq.gz
  fi
done < "$SHEET"

t1=$(date +%s)
echo
echo "finished in $(( (t1-t0)/60 )) min"
echo "summary: $SUMMARY"
awk -F'\t' 'NR>1{c[$4]++} END{for(k in c) printf "  %-10s %d\n", k, c[k]}' "$SUMMARY"

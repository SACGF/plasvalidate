# Benchmark comparators — install & run

Instructions for running third-party plasmid pipelines on a **Linux workstation**, so their
results can be compared against PlasValidate on the same reads.

Assumptions: Linux (or WSL2), `conda`/`mamba` available, reads already basecalled and
demultiplexed to one directory per barcode. Substitute your own paths for `$READS` and `$OUT`.

---

## 1. PlasCAT

**Status: the project is dead.** The Bitbucket repo is deleted, the cloud service
(`sequencing.genofab.com`) no longer resolves, and the company domain has lapsed. The pipeline
itself survives only in the Software Heritage archive. It is a single standalone Python script
(Apache-2.0) that wraps **Filtlong → rasusa → Unicycler**, so it runs fine locally once
recovered.

### 1.1 Recover the source

```bash
mkdir -p ~/tools/plascat && cd ~/tools/plascat

# the pipeline script (only surviving copy)
curl -o denovo_plasmid_assembly.py \
  "https://archive.softwareheritage.org/api/1/content/sha1_git:eae3c80bda03882369245a163a09c6215a08c210/raw/"
chmod +x denovo_plasmid_assembly.py
```

Optional — the full repo incl. its test data (~81 MB), via the archive's vault:

```bash
curl -X POST "https://archive.softwareheritage.org/api/1/vault/flat/swh:1:dir:cb62fd939b4c5e16179508b16df1f902565b8ad8/"
# poll the same URL until "status": "done", then:
curl -L -o plascat.tar.gz \
  "https://archive.softwareheritage.org/api/1/vault/flat/swh:1:dir:cb62fd939b4c5e16179508b16df1f902565b8ad8/raw/"
tar -xzf plascat.tar.gz
```

A copy of the script + its LICENSE is also vendored in this repo under `benchmarks/plascat/`.

### 1.2 Environment — the version pins are mandatory

```bash
conda create -n plascat -c bioconda -c conda-forge \
    python=3.11 unicycler=0.4.8 filtlong=0.2.1 rasusa=0.7.1 spades=3.15.5
conda activate plascat
```

**`rasusa` must be 0.7.x.** The script hardcodes the old flat CLI (`rasusa -i ... -c ... -g ...`).
rasusa ≥2.0 moved to subcommands and removed `-i`; bioconda now defaults to 4.x, which fails
immediately. Verify before running:

```bash
rasusa --help | grep -q -- '-i' && echo "rasusa OK" || echo "WRONG rasusa - install 0.7.1"
```

Unicycler is likewise pinned to 0.4.8 (bioconda defaults to 0.5.1). Long-read-only mode does
not need Java, Trimmomatic or SPAdes, but the script checks `filtlong`, `rasusa` and `unicycler`
are on `PATH` at startup regardless.

### 1.3 Run — one barcode

```bash
./denovo_plasmid_assembly.py \
    -l reads.fastq.gz \      # one fastq(.gz); cat multi-file barcodes together first
    -a barcode04 \           # assembly name (contig header prefix)
    -d out/barcode04 \       # output directory
    -s 7157 \                # EXPECTED SIZE in bp - see note below
    -c 1000 \                # subsample coverage
    -v
```

| Flag | Meaning | Real default |
|---|---|---|
| `-l` | long reads, already basecalled | — |
| `-a` | assembly name | `assembly` |
| `-d` | output dir | `denovo_assembly` |
| `-s` | expected assembly size (bp) | **5000** |
| `-c` | subsample coverage | 1000 |
| `--max_length` | Filtlong max **read** length | 20000 |
| `-p` | Filtlong keep_percent | 80 |

**Three traps, all verified in the source:**

- `-s` defaults to **5000**, not the 6000 its README claims. Supply the real design size per
  sample; the docs advise rounding to the nearest 1000 bp.
- **Never pass `--rasusa`.** The flag is inverted (`action='store_false'`), and disabling
  subsampling in long-read-only mode makes the script pass three `None`s and `sys.exit(1)`.
- `--max_length 20000` silently discards any read over 20 kb — including plasmid concatemers.

### 1.4 Run — a whole barcode set

```bash
READS=/path/to/fastq_pass          # contains barcode01/, barcode02/, ...
OUT=/path/to/plascat_out
mkdir -p "$OUT/reads"

for d in "$READS"/barcode*/; do
  bc=$(basename "$d")
  cat "$d"/*.fastq.gz > "$OUT/reads/$bc.fastq.gz" 2>/dev/null || \
    cat "$d"/*.fastq | gzip -c > "$OUT/reads/$bc.fastq.gz"
  ./denovo_plasmid_assembly.py -l "$OUT/reads/$bc.fastq.gz" \
      -a "$bc" -d "$OUT/$bc" -s 5000 -c 1000 -v > "$OUT/$bc.log" 2>&1 \
      || echo "$bc FAILED"
done
```

For per-sample design sizes driven from a sample sheet, use `benchmarks/run_plascat.sh` in this
repo instead.

### 1.5 Output

In `-d`: `final_assembly.fasta` (the deliverable), `assembly.fasta`, `assembly.gfa`,
`*_filt.fastq.gz`, `*_filt_sub.fastq.gz`, and `filtlong.log` / `rasusa.log` / `unicycler.log`.

There is **no summary CSV** — that came from the (unrecoverable) web layer. Circularity is not
reported in long-read-only mode either, so read it from the Unicycler headers:

```bash
grep '^>' "$OUT"/*/assembly.fasta | grep -c 'circular=true'
```

**When reporting a comparison:** PlasCAT requires an operator-supplied expected size (`-s`). Disclose that you
supplied it, since PlasValidate is not given one.

---

## 2. Circuit-seq

**Requires an NVIDIA GPU.** The pipeline hardcodes `-x cuda:0` into its `guppy_barcoder` call
with no way to disable it (`--GPU OFF` only drops the container flag), and its pre-flight script
raises if `nvidia-smi` is missing. Check first — if this fails, skip to §2.6:

```bash
nvidia-smi   # must list a GPU
```

Licence note: **CC BY-NC-ND 4.0**. Running it is fine. The source patch in §2.5 is arguably a
derivative work, so run it locally but do not redistribute a modified fork.

### 2.1 Prerequisites

```bash
# Java 11 (Nextflow 21.10.6 predates modern JDKs)
sudo apt install openjdk-11-jdk
export JAVA_HOME=/usr/lib/jvm/java-11-openjdk-amd64

# Nextflow, pinned - the pipeline is DSL1, which Nextflow REMOVED in 22.12
curl -s https://get.nextflow.io | bash
export NXF_VER=21.10.6

# Container (~13 GB). Singularity:
singularity pull plasmidassembly.sif docker://aaronmck/plasmidassembly:1_0_1
# ...or Docker:
docker pull aaronmck/plasmidassembly:1_0_1

git clone https://github.com/mckennalab/Circuitseq/
```

### 2.2 Sample sheet

Tab-delimited, header exactly `position<TAB>sample<TAB>reference`:

```
position	sample	reference
04	sample_04	references/barcode04.fasta
10	sample_10	NA
```

- `position` — barcode well number, zero-padded to 2 chars (joined against `barcodeNN`).
- `sample` — alphanumeric, no spaces or special characters.
- `reference` — path to the design FASTA, or literally `NA`. **`N/A` silently breaks it.**
  The path must not be directly in the run directory; a subdirectory like `./references/` is fine.

### 2.3 Run

```bash
NXF_VER=21.10.6 nextflow run /abs/path/Circuitseq/pipelines/CircuitSeq.nf \
    --GPU ON \
    -c /abs/path/Circuitseq/pipelines/nextflow.config \
    -with-singularity /abs/path/plasmidassembly.sif \
    --samplesheet /abs/path/samplesheet.tsv \
    --use_existing_basecalls true \
    --fast5 "none" \
    --basecalling_dir /abs/path/fastq_pass \
    --base_calling_summary_file /abs/path/sequencing_summary.txt \
    --barcodes /plasmidseq/barcodes/nanopore_official/ \
    --barcode_kit "SQK-RBK004" \
    --medaka_model r1041_e82_400bps_sup_g615 \
    --gpu_slot cuda:0 \
    --barcode_min_score 65 \
    --quality_control_processes true \
    -resume
```

Swap `-with-singularity <sif>` for `-with-docker aaronmck/plasmidassembly:1_0_1` if using Docker.

**Gotchas:**

- All host paths must be **absolute** — relative paths fail in ~30 s with `Not a valid path value:`.
- `--barcodes` is a path **inside the container**, not on your host:
  `/plasmidseq/barcodes/v2/` (their custom Tn5 set) or `/plasmidseq/barcodes/nanopore_official/`.
- `--barcode_kit` must be quoted. Supported official kits are guppy-5.0.16 era: `SQK-RBK004`,
  `SQK-RBK110-96`, `SQK-NBD110-96`, `EXP-NBD196`, `EXP-PBC096`. **There is no V14 arrangement**
  (`SQK-RBK114-96` / `SQK-NBD114-96`) anywhere in the repo.
- `sequencing_summary.txt` is **required** (NanoFilt takes it as an input).
- `--guppy_model` is ignored when `--use_existing_basecalls true`.
- `r1041_e82_400bps_sup_g615` beats the README's `hac_g615` for sup data, but every R10.4.1 model
  in this container is **4 kHz, guppy-6.1.5 era** — there is no 5 kHz model for modern dorado sup
  data. Note this when reporting; it biases accuracy against Circuit-seq.

### 2.4 Output

Under `./results/` (hardcoded, relative to launch dir):

| Path | Content |
|---|---|
| `results/assembly_result_with_sample_name/{sample}_{NN}_identity.fasta` | final deliverable |
| `results/medaka_consensus4/{NN}_racon_medaka/consensus.fasta` | polished consensus |
| `results/assembly_choice/{NN}_chosen_assembly.fasta` | Flye-vs-miniasm winner, pre-polish |
| `results/aggregate_assembly_assessment/all_nextpolish2.stats` | identity/contiguity vs reference |
| `results/aggregate_contamination/all_contamination_stats.txt` | contamination estimates |

`results/` is **soft-linked into `work/`** — copy anything you want out before deleting `work/`.
Annotation is not part of the pipeline (there is a separate `plannotate/` helper).

### 2.5 If your reads are already demultiplexed

The pipeline **re-demultiplexes unconditionally** — there is no flag to skip it, and it will
discard your existing barcode assignments. If your reads were barcode-trimmed at demux (MinKNOW
often does this), everything lands in `unclassified` and you get a silent empty run.

To use per-barcode reads as-is, patch `GuppyDemultiplexExisting` in
`pipelines/CircuitSeq.nf` (~line 143) to stage them instead:

```groovy
        script:
        """
        mkdir -p saved_data
        for d in ${basecalled}/barcode*; do
            bc=\$(basename \$d)
            mkdir -p saved_data/\$bc
            cat \$d/*.fastq* > saved_data/\$bc/\$bc.fastq.gz
        done
        touch saved_data/barcoding_summary.txt
        chmod -R o+rw ./
        """
```

This satisfies both declared outputs, removes the GPU requirement from the demux step, and
sidesteps the V14 and barcode-trimming problems entirely. The empty summary is safe (its only
consumer is gated off on this path). Ensure no directory **above** your reads contains the
substring `barcode`, since barcode IDs are parsed by splitting the absolute path on `"barcode"`.

### 2.6 If you have no GPU

Cite rather than run. Circuit-seq's published figures are 95/96 assembled, 100.00% median
contiguity and 99.95% median identity across constructs of 2,433–13,286 bp — the field's
published bar in the small-plasmid range. A note that its released container
predates R10.4.1 and ships no matching consensus model is more defensible than a degraded run.

---

## Version pinning

Record exact versions alongside any results. Both tools are unmaintained (PlasCAT's last commit 2025-01-22;
Circuit-seq's 2023-10-10), so unpinned installs will not reproduce.

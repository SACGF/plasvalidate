"""Call sequence variants of each barcode's assembly against an expected reference.

The core client question for plasmid validation is: does the recovered plasmid
differ from the design, and where? This stage aligns each final assembly to a
user-supplied reference and enumerates SNPs / insertions / deletions, writing a
standard VCF per barcode plus a summary table.

Circular-aware: the assembly is first rotated / strand-normalised to the reference
(the same orientation logic as ``reorient``) so an arbitrary linearisation start
doesn't create spurious variants at the seam, then aligned to the reference with
``mappy`` (minimap2) and the CIGAR is walked against both sequences to derive
REF/ALT alleles. Reference-based and OPTIONAL (needs ``--references``); barcodes
without a matching reference are skipped.

Pure-Python (mappy only) — deliberately avoids a bcftools subprocess (and its
env/​libgsl conflicts). It reports assembly-vs-reference differences, which for a
validation service is the directly meaningful comparison (the deliverable is the
assembled sequence). A read-level bcftools backend, with per-call quality/depth,
could be added later behind a ``--*-cmd`` flag if variant support scores are wanted.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from .reorient import _longest_seq, find_reference, reorient_sequence

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "variant_summary.tsv"

# minimap2 presets tried in order of increasing tolerated divergence.
_PRESETS = ("asm5", "asm10", "asm20")


@dataclass
class Variant:
    pos: int          # 1-based reference position (VCF POS)
    ref: str
    alt: str
    kind: str         # "SNP" | "INS" | "DEL"


@dataclass
class VariantResult:
    barcode: str
    vcf: Path | None
    ref_len: int | None
    asm_len: int | None
    n_snp: int = 0
    n_ins: int = 0
    n_del: int = 0
    identity: float = 0.0     # aligned-block identity (mlen / blen)
    status: str = "ok"        # ok | identical | no_reference | no_alignment | low_coverage | empty
    seconds: float = 0.0
    variants: list[Variant] = field(default_factory=list)

    @property
    def total(self) -> int:
        return self.n_snp + self.n_ins + self.n_del


def _best_hit(query: str, reference_doubled: str):
    """Align *query* to the doubled reference, trying presets until one aligns."""
    import mappy

    for preset in _PRESETS:
        aligner = mappy.Aligner(seq=reference_doubled, preset=preset)
        if not aligner:
            continue
        best = None
        for hit in aligner.map(query):
            if best is None or (hit.q_en - hit.q_st) > (best.q_en - best.q_st):
                best = hit
        if best is not None:
            return best
    return None


def _call_from_cigar(ref2: str, query: str, hit, reflen: int) -> list[Variant]:
    """Walk the CIGAR against both sequences, deriving VCF-style variant records.

    *ref2* is the reference concatenated with itself (so an alignment that spans
    the circular join indexes cleanly); reference positions are reported modulo
    *reflen*, so a circular over-read in the reference is not mistaken for a
    terminal deletion. Duplicate records (from an alignment longer than one turn)
    are collapsed by the caller.
    """
    def pos1(idx: int) -> int:
        return (idx % reflen) + 1

    variants: list[Variant] = []
    r = hit.r_st
    q = hit.q_st
    for length, op in hit.cigar:
        if op == 0:                       # M: match or mismatch — compare bases
            for i in range(length):
                if ref2[r + i] != query[q + i]:
                    variants.append(Variant(pos1(r + i), ref2[r + i], query[q + i], "SNP"))
            r += length
            q += length
        elif op == 1:                     # I: bases in the assembly absent from the reference
            ins = query[q:q + length]
            anchor = ref2[r - 1]          # r>=1 always (query oriented to ref start)
            variants.append(Variant(pos1(r - 1), anchor, anchor + ins, "INS"))
            q += length
        elif op == 2:                     # D: reference bases missing from the assembly
            deleted = ref2[r:r + length]
            anchor = ref2[r - 1]
            variants.append(Variant(pos1(r - 1), anchor + deleted, anchor, "DEL"))
            r += length
        elif op == 3:                     # N: reference skip (not expected for assemblies)
            r += length
    return variants


def call_variants(
    assembly: str,
    reference: str,
    *,
    min_coverage: float = 0.5,
) -> tuple[list[Variant], float, str]:
    """Orient *assembly* to *reference*, align (circular-aware), and call variants.

    Returns (variants, identity, status).
    """
    reflen = len(reference)
    if reflen == 0:
        return [], 0.0, "no_alignment"

    # Orient to the reference frame first (rotate + strand + trim seam), so the
    # arbitrary circular start doesn't manufacture end-variants.
    oriented, _cov, _orient_status = reorient_sequence(assembly, reference, min_coverage)
    query = oriented if oriented is not None else assembly

    # Align to the DOUBLED reference so a rotation or a circular over-read in the
    # reference (terminal redundancy) doesn't surface as a spurious terminal indel.
    ref2 = reference + reference
    hit = _best_hit(query, ref2)
    if hit is None:
        return [], 0.0, "no_alignment"

    identity = hit.mlen / hit.blen if hit.blen else 0.0
    ref_covered = min((hit.r_en - hit.r_st) / reflen, 1.0)

    variants = _call_from_cigar(ref2, query, hit, reflen)
    # An alignment spanning >1 turn can report the same change twice; collapse.
    seen: set[tuple[int, str, str, str]] = set()
    deduped: list[Variant] = []
    for v in variants:
        key = (v.pos, v.ref, v.alt, v.kind)
        if key not in seen:
            seen.add(key)
            deduped.append(v)

    status = "low_coverage" if ref_covered < min_coverage else ("identical" if not deduped else "ok")
    return deduped, identity, status


def _write_vcf(path: Path, chrom: str, reference: str, variants: list[Variant]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##source=PlasValidate variants (assembly-vs-reference)\n")
        fh.write(f"##contig=<ID={chrom},length={len(reference)}>\n")
        fh.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant type">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for v in sorted(variants, key=lambda x: x.pos):
            fh.write(f"{chrom}\t{v.pos}\t.\t{v.ref}\t{v.alt}\t.\t.\tTYPE={v.kind}\n")


def variant_barcode(
    barcode: str,
    assembly_path: Path,
    reference_path: Path | None,
    out_path: Path,
    *,
    min_coverage: float = 0.5,
    progress: "BarcodeProgress | None" = None,
) -> VariantResult:
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    assembly = _longest_seq(assembly_path)
    if not assembly:
        if progress is not None:
            progress.finish()
        return VariantResult(barcode, None, None, None, status="empty",
                             seconds=time.perf_counter() - start)

    if reference_path is None:
        if progress is not None:
            progress.finish()
        return VariantResult(barcode, None, None, len(assembly), status="no_reference",
                             seconds=time.perf_counter() - start)

    reference = _longest_seq(reference_path) or ""
    variants, identity, status = call_variants(assembly, reference, min_coverage=min_coverage)

    vcf: Path | None = None
    if status in ("ok", "identical", "low_coverage"):
        _write_vcf(out_path, barcode, reference, variants)
        vcf = out_path

    n_snp = sum(1 for v in variants if v.kind == "SNP")
    n_ins = sum(1 for v in variants if v.kind == "INS")
    n_del = sum(1 for v in variants if v.kind == "DEL")

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return VariantResult(
        barcode, vcf, len(reference), len(assembly),
        n_snp, n_ins, n_del, identity, status, elapsed, variants,
    )


def _variant_worker(task) -> VariantResult:
    barcode, assembly_path, reference_path, out_path, min_coverage = task
    return variant_barcode(
        barcode, assembly_path, reference_path, out_path,
        min_coverage=min_coverage, progress=None,
    )


def write_summary(path: Path, results: list[VariantResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tref_len\tasm_len\tn_snp\tn_ins\tn_del\ttotal\tidentity_pct\tstatus\n")
        for r in results:
            ref_len = "" if r.ref_len is None else str(r.ref_len)
            asm_len = "" if r.asm_len is None else str(r.asm_len)
            fh.write(
                f"{r.barcode}\t{ref_len}\t{asm_len}\t{r.n_snp}\t{r.n_ins}\t{r.n_del}\t"
                f"{r.total}\t{r.identity * 100:.3f}\t{r.status}\n"
            )


def run(
    input_dir: Path,
    output_dir: Path,
    references: Path | None = None,
    *,
    processes: int = 1,
    min_coverage: float = 0.5,
    progress: "BarcodeProgress | None" = None,
) -> list[VariantResult]:
    """Call variants for every FASTA in *input_dir* against a matching reference."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    fastas = sorted(input_dir.glob("*.fasta"))
    if not fastas:
        raise FileNotFoundError(f"No FASTAs found in {input_dir}.")

    output_dir.mkdir(parents=True, exist_ok=True)
    tasks = [
        (fasta.stem, fasta, find_reference(references, fasta.stem),
         output_dir / f"{fasta.stem}.vcf", min_coverage)
        for fasta in fastas
    ]
    total = len(tasks)

    results: list[VariantResult] = []
    if processes == 1:
        for bc, fasta, ref, out_path, min_cov in tasks:
            results.append(
                variant_barcode(bc, fasta, ref, out_path, min_coverage=min_cov, progress=progress)
            )
    else:
        if progress is not None:
            progress.begin_parallel(total)
        with mp.Pool(processes=processes) as pool:
            for done, result in enumerate(
                pool.imap_unordered(_variant_worker, tasks), start=1
            ):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds, done, total)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results

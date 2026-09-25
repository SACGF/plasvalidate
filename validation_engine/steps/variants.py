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

from ..fastq import find_barcode_files
from .reorient import (REFERENCE_NOT_FOUND, REFERENCE_UNUSABLE, ReferenceError, _longest_seq,
                       find_reference, load_reference, reorient_sequence, revcomp)

# A reference base that is an IUPAC ambiguity code matches any base it stands for: an N or an
# R in the design is not a definite base, so an assembly base it allows is not a variant.
_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT", "S": "CG",
          "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG",
          "N": "ACGT"}


def _base_matches(ref_base: str, asm_base: str) -> bool:
    return asm_base in _IUPAC.get(ref_base, ref_base)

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
    # -- context-aware confidence (Feature 06); filled by annotate_variants() ----------
    on_homopolymer: bool | None = None    # in a >=4 bp homopolymer run (ONT indel-prone)
    on_dam_dcm: bool | None = None        # in a Dam GATC / Dcm CC[AT]GG methylation motif
    frame_consequence: str | None = None  # indel in a coding sequence: "in-frame" | "frameshift"
    likely_artifact: bool | None = None   # homopolymer/methylation context => probable ONT miscall
    context: str = ""                     # e.g. "in a run of 7 A", "in a Dam site (GATC)"
    plasmid_pos: int | None = None        # 1-based position on the delivered plasmid
    feature: str = ""                     # annotated feature it falls in, if any
    q_idx: int | None = None              # internal: index in the aligned query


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
    status: str = "ok"        # ok | identical | partial | no_reference | no_alignment | low_coverage | empty
    seconds: float = 0.0
    variants: list[Variant] = field(default_factory=list)
    n_likely_artifact: int = 0   # Feature 06: calls in homopolymer/methylation context
    ref_covered: float | None = None      # share of the reference the plasmid aligns over
    plasmid_covered: float | None = None  # share of the plasmid the reference aligns over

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


def _call_from_cigar(ref2: str, query: str, hit, reflen: int, q_start: int) -> list[Variant]:
    """Walk the CIGAR against both sequences, deriving VCF-style variant records.

    *ref2* is the reference concatenated with itself (so an alignment that spans
    the circular join indexes cleanly); reference positions are reported modulo
    *reflen*, so a circular over-read in the reference is not mistaken for a
    terminal deletion. Duplicate records (from an alignment longer than one turn)
    are collapsed by the caller. *query* must already be in the aligned orientation
    and *q_start* is its start offset there (the caller reverse-complements and
    transposes for a minus-strand hit).
    """
    def pos1(idx: int) -> int:
        return (idx % reflen) + 1

    variants: list[Variant] = []
    r = hit.r_st
    q = q_start
    for length, op in hit.cigar:
        if op == 0:                       # M: match or mismatch — compare bases
            for i in range(length):
                if not _base_matches(ref2[r + i], query[q + i]):
                    variants.append(Variant(pos1(r + i), ref2[r + i], query[q + i], "SNP",
                                            q_idx=q + i))
            r += length
            q += length
        elif op == 1:                     # I: bases in the assembly absent from the reference
            ins = query[q:q + length]
            anchor = ref2[r - 1]          # r>=1 always (query oriented to ref start)
            variants.append(Variant(pos1(r - 1), anchor, anchor + ins, "INS", q_idx=q))
            q += length
        elif op == 2:                     # D: reference bases missing from the assembly
            deleted = ref2[r:r + length]
            anchor = ref2[r - 1]
            variants.append(Variant(pos1(r - 1), anchor + deleted, anchor, "DEL",
                                    q_idx=max(q - 1, 0)))
            r += length
        elif op == 3:                     # N: reference skip (not expected for assemblies)
            r += length
    return variants


# --------------------------------------------------------------------------- #
# Feature 06 - context-aware variant confidence
#
# A SNP/indel on a homopolymer run or a Dam/Dcm methylation motif is *probably* an ONT
# basecalling artifact, not a real mutation — reporting it identically to a real change
# manufactures false frameshift calls. This pure-Python post-pass (over the reference
# alone, no new deps) tags each variant with that context so the report can down-weight
# artifact-prone calls. Indels also get a frame consequence: an indel whose net length is
# not a multiple of 3 shifts the reading frame (catastrophic in a CDS) vs one that doesn't.
# --------------------------------------------------------------------------- #
def _in_homopolymer(seq: str, i: int, min_run: int = 4) -> bool:
    """True if reference position *i* (0-based, circular) sits in a homopolymer run of at
    least *min_run* identical bases — where ONT insertion/deletion error concentrates."""
    n = len(seq)
    if n == 0:
        return False
    base = seq[i % n]
    if base not in "ACGT":
        return False
    run = 1
    j = (i - 1) % n
    while run < n and seq[j] == base:
        run += 1
        j = (j - 1) % n
    j = (i + 1) % n
    while run < n and seq[j] == base:
        run += 1
        j = (j + 1) % n
    return run >= min_run


def _is_ccwgg(m: str) -> bool:
    return len(m) == 5 and m[0:2] == "CC" and m[2] in "AT" and m[3:5] == "GG"


def _in_dam_dcm(seq: str, i: int) -> bool:
    """True if position *i* (0-based, circular) falls within a Dam (GATC) or Dcm (CC[AT]GG)
    methylation motif — ONT miscalls cluster at these (5mC/6mA) contexts."""
    n = len(seq)
    if n == 0:
        return False

    def at(p: int) -> str:
        return seq[p % n]

    for L, ok in ((4, lambda m: m == "GATC"), (5, _is_ccwgg)):
        for p in range(i - L + 1, i + 1):     # every motif window that could cover i
            motif = "".join(at(p + k) for k in range(L))
            if ok(motif):
                return True
    return False


def _run_at(seq: str, i: int) -> tuple[str, int]:
    """The base at position *i* (0-based, circular) and the length of its run."""
    n = len(seq)
    base = seq[i % n]
    run, j = 1, (i - 1) % n
    while run < n and seq[j] == base:
        run += 1
        j = (j - 1) % n
    j = (i + 1) % n
    while run < n and seq[j] == base:
        run += 1
        j = (j + 1) % n
    return base, run


def _homopolymer(v: Variant, reference: str, i: int, min_run: int = 4) -> tuple[str, int] | None:
    """The (base, run length in the design) of the homopolymer a change sits in, or None.

    VCF anchors an insertion or deletion on the base BEFORE it, which is outside the run, so
    the bases the change adds or removes are what count: a deleted base inside a run of
    *min_run* or more, or inserted bases that match a run beside the insertion point and make
    it *min_run* or more."""
    n = len(reference)
    if v.kind == "DEL":
        for k in range(1, len(v.ref)):
            base, run = _run_at(reference, i + k)
            if run >= min_run and base in "ACGT":
                return base, run
        return None
    if v.kind == "INS":
        added = v.alt[1:]
        if not added or len(set(added)) != 1:
            return None
        b = added[0]
        run = 0
        for j in (i, (i + 1) % n):
            base, length = _run_at(reference, j)
            if base == b:
                run = max(run, length)
        return (b, run) if run + len(added) >= min_run else None
    base, run = _run_at(reference, i)
    if run >= min_run and base in "ACGT":
        return base, run
    return None


def _beside_run(reference: str, i: int, min_run: int = 4) -> tuple[str, int] | None:
    """The (base, length) of a homopolymer of *min_run* or more right beside position *i*:
    the base next to a run is where nanopore reads go wrong too (split_sites.error_prone
    checks the same neighbours)."""
    n = len(reference)
    for j in ((i - 1) % n, (i + 1) % n):
        base, run = _run_at(reference, j)
        if run >= min_run and base in "ACGT":
            return base, run
    return None


def annotate_variants(variants: list[Variant], reference: str) -> list[Variant]:
    """Tag each variant with its context, IN PLACE (returns the same list).

    Derived from the reference alone: a homopolymer run or a Dam/Dcm site, where nanopore
    reads miscall on their own, marks a call *likely_artifact* and is named in *context*.
    Whether an indel shifts a reading frame depends on it being in a coding sequence, which
    only the annotation knows (see _place); nothing is guessed here.
    """
    n = len(reference)
    for v in variants:
        i = (v.pos - 1) % n if n else 0
        hp = _homopolymer(v, reference, i) if n else None
        beside = _beside_run(reference, i) if (n and hp is None and v.kind == "SNP") else None
        v.on_homopolymer = hp is not None or beside is not None
        at = [i] if v.kind == "SNP" else [i, (i + 1) % n if n else 0]
        dam = n and any(_in_dam_dcm(reference, j) for j in at)
        v.on_dam_dcm = bool(dam)
        words = []
        if hp:
            words.append(f"in a run of {hp[1]} {hp[0]}")
        elif beside:
            words.append(f"beside a run of {beside[1]} {beside[0]}")
        if dam:
            motif = "a Dam site (GATC)" if any(
                "GATC" in "".join(reference[(j + k) % n] for k in range(-3, 4)) for j in at
            ) else "a Dcm site (CCWGG)"
            words.append(f"in {motif}")
        v.context = "; ".join(words)
        v.frame_consequence = None
        v.likely_artifact = bool(v.on_homopolymer or v.on_dam_dcm)
    return variants


_COMP = str.maketrans("ACGT", "TGCA")
_CODON = {a + b + c: aa for (a, b, c), aa in zip(
    ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
_AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
        "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
        "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "*"}


def _protein_change(v: Variant, feature, assembly: str) -> str | None:
    """What a substitution inside a coding sequence does to the protein, e.g.
    "missense Leu3Pro", "synonymous Leu3", "nonsense Lys2*", "stop lost *7Gln",
    reading the codon from the delivered plasmid (the gene may be on either strand and may
    cross the origin). None if the codon can't be read."""
    n = len(assembly)
    start, end = feature[2], feature[3]
    strand = feature[4] if len(feature) > 4 else 1
    span = (list(range(start, end + 1)) if start <= end
            else list(range(start, n + 1)) + list(range(1, end + 1)))
    if strand == -1:
        span = span[::-1]
    try:
        k = span.index(v.plasmid_pos)
    except ValueError:
        return None
    codon_pos = span[k - k % 3: k - k % 3 + 3]
    if len(codon_pos) < 3:
        return None
    here = assembly[v.plasmid_pos - 1]
    flip = here != v.alt and here == v.alt.translate(_COMP)
    design_here = v.ref.translate(_COMP) if flip else v.ref       # on the plasmid's strand
    comp = (lambda b: b.translate(_COMP)) if strand == -1 else (lambda b: b)
    clone = "".join(comp(assembly[q - 1]) for q in codon_pos)
    design = "".join(comp(design_here) if q == v.plasmid_pos else comp(assembly[q - 1])
                     for q in codon_pos)
    a, b = _CODON.get(design), _CODON.get(clone)
    if a is None or b is None:
        return None
    no = k // 3 + 1
    if a == b:
        return f"synonymous {_AA3[a]}{no}"
    if b == "*":
        return f"nonsense {_AA3[a]}{no}*"
    if a == "*":
        return f"stop lost *{no}{_AA3[b]}"
    return f"missense {_AA3[a]}{no}{_AA3[b]}"


def _place(variants: list[Variant], features, assembly: str = "") -> None:
    """Name the annotated feature each change falls in (a coding sequence first) and, inside
    a coding sequence, its effect: for an indel whether it keeps the reading frame, for a
    substitution what it does to the protein. *features* are (name, type, start, end[,
    strand]) on the delivered plasmid, 1-based and inclusive; a feature across the origin
    has start > end."""
    for v in variants:
        p = v.plasmid_pos
        if p is None or not features:
            continue
        hits = [f for f in features
                if (f[2] <= p <= f[3] if f[2] <= f[3] else (p >= f[2] or p <= f[3]))]
        hits.sort(key=lambda f: f[1] != "CDS")
        if not hits:
            continue
        v.feature = hits[0][0]
        if v.kind in ("INS", "DEL") and hits[0][1] == "CDS":
            net = abs(len(v.alt) - len(v.ref))
            v.frame_consequence = "in-frame" if net % 3 == 0 else "frameshift"
        elif v.kind == "SNP" and hits[0][1] == "CDS" and assembly:
            v.frame_consequence = _protein_change(v, hits[0], assembly)


def _plasmid_mapper(assembly: str, oriented: str):
    """Map an index in *oriented* (the assembly rotated and maybe reverse-complemented onto
    the reference) back to a 1-based position on the delivered *assembly*, or None."""
    n, k = len(assembly), min(40, len(oriented))
    if n == 0 or k < 12:
        return lambda idx: None
    probe = oriented[:k]
    off = (assembly + assembly).find(probe)
    if off >= 0:
        return lambda idx: ((off + idx) % n) + 1
    rc = revcomp(assembly)
    off = (rc + rc).find(probe)
    if off >= 0:
        return lambda idx: n - ((off + idx) % n)
    return lambda idx: None


@dataclass
class Comparison:
    variants: list[Variant]
    identity: float
    status: str
    ref_covered: float = 0.0
    plasmid_covered: float = 0.0


REGION_FRACTION = 0.5   # a reference under half the plasmid's length checks a region of it


def call_variants(
    assembly: str,
    reference: str,
    *,
    min_coverage: float = 0.5,
) -> tuple[list[Variant], float, str]:
    """Orient *assembly* to *reference*, align (circular-aware), and call variants.

    Returns (variants, identity, status); see compare() for the full comparison.
    """
    c = compare(assembly, reference, min_coverage=min_coverage)
    return c.variants, c.identity, c.status


def compare(
    assembly: str,
    reference: str,
    *,
    min_coverage: float = 0.5,
    features=None,
) -> Comparison:
    """Compare the delivered *assembly* with *reference*: the differences, each with its
    context, its position on the plasmid and the feature it falls in (*features*, see
    _place), the aligned-block identity, and how much of each sequence the alignment covers.
    """
    # Case carries no meaning here (a design exported with lower-case feature regions gave
    # one fake SNP per lower-case base: 6,361 on an exact clone).
    assembly, reference = assembly.upper(), reference.upper()
    reflen = len(reference)
    if reflen == 0:
        return Comparison([], 0.0, "no_alignment")

    # Orient to the reference frame first (rotate + strand + trim seam), so the
    # arbitrary circular start doesn't manufacture end-variants.
    oriented, _cov, _orient_status = reorient_sequence(assembly, reference, min_coverage)
    query = oriented if oriented is not None else assembly

    # Align to the DOUBLED reference so a rotation or a circular over-read in the
    # reference (terminal redundancy) doesn't surface as a spurious terminal indel.
    ref2 = reference + reference
    hit = _best_hit(query, ref2)
    if hit is None:
        return Comparison([], 0.0, "no_alignment")

    identity = hit.mlen / hit.blen if hit.blen else 0.0
    ref_covered = min((hit.r_en - hit.r_st) / reflen, 1.0)
    asm_len = len(query)

    # A minus-strand hit's CIGAR is in the reference-forward frame; walk the reverse
    # complement of the query with a transposed start (mirrors _align.best_alignment).
    # Without this, a reverse-strand assembly whose reorient failed (e.g. below
    # min_coverage) is compared base-for-base in the wrong orientation and every position
    # looks like a SNP -- manufacturing spurious variants.
    if getattr(hit, "strand", 1) == -1:
        walk_query = revcomp(query)
        q_start = len(walk_query) - hit.q_en
    else:
        walk_query = query
        q_start = hit.q_st

    variants = _call_from_cigar(ref2, walk_query, hit, reflen, q_start)
    # An alignment spanning >1 turn can report the same change twice; collapse.
    seen: set[tuple[int, str, str, str]] = set()
    deduped: list[Variant] = []
    for v in variants:
        key = (v.pos, v.ref, v.alt, v.kind)
        if key not in seen:
            seen.add(key)
            deduped.append(v)

    status = _classify_variant_status(ref_covered, bool(deduped), asm_len, reflen, min_coverage)
    plasmid_covered = min((hit.q_en - hit.q_st) / asm_len, 1.0) if asm_len else 0.0
    if reflen < REGION_FRACTION * asm_len and ref_covered >= 0.98:
        status = "region"        # an insert on its own: the result is about that region

    annotate_variants(deduped, reference)
    to_plasmid = _plasmid_mapper(assembly, query)
    minus = getattr(hit, "strand", 1) == -1
    for v in deduped:
        if v.q_idx is not None:
            idx = len(walk_query) - 1 - v.q_idx if minus else v.q_idx
            v.plasmid_pos = to_plasmid(idx)
    _place(deduped, features, assembly)
    return Comparison(deduped, identity, status, ref_covered, plasmid_covered)


def _classify_variant_status(
    ref_covered: float,
    has_variants: bool,
    asm_len: int,
    reflen: int,
    min_coverage: float,
    full_cover: float = 0.98,
) -> str:
    """Pure verdict for the assembly-vs-reference comparison.

    "identical" must mean the WHOLE reference is reproduced -- otherwise a truncated
    assembly reads as a perfect match. A shorter assembly (real deletion) leaves the
    missing arc simply unaligned (no D op, empty variant list) with ``ref_covered`` < 1;
    a longer assembly (insertion beyond one turn) caps ``ref_covered`` at 1 but
    ``asm_len`` exceeds ``reflen``. So "identical" requires near-full coverage AND a
    matching length; otherwise the verdict is "partial" and the truncation/insertion
    surfaces instead of being masked. Reference coverage is checked before the variants: a
    35%-truncated assembly with one real SNP used to be "ok" (a WARN) while the same
    truncation without the SNP was "partial" (a FAIL). A full-coverage assembly whose extra
    length is called as insertions is "ok": the variants describe the difference.
    """
    if reflen <= 0:
        return "no_alignment"
    if ref_covered < min_coverage:
        return "low_coverage"
    if ref_covered < full_cover:
        return "partial"
    if has_variants:
        return "ok"
    length_ok = full_cover <= (asm_len / reflen) <= (2.0 - full_cover)   # ~[0.98, 1.02]x
    return "identical" if length_ok else "partial"


# --------------------------------------------------------------------------- #
# Feature 09 - optional Clair3 read-level backend
#
# The default `call_variants` diffs the ASSEMBLY vs the reference (the deliverable
# comparison, pure-Python/mappy, no heavy deps). Clair3 instead calls variants from the
# READS aligned to the reference, giving per-call quality/depth — the field-leading ONT
# caller now that Medaka's diploid workflow is deprecated. It is a heavy subprocess
# (minimap2 + samtools + Clair3 + a model), so it is opt-in behind --variants-backend and
# degrades GRACEFULLY to the pure-Python diff on any failure: missing tool, no reads, or a
# caller error never crash the stage or change the summary shape.
# --------------------------------------------------------------------------- #
def _parse_vcf_variants(vcf_path: Path) -> list[Variant]:
    """Parse a (Clair3) VCF into ``Variant`` records, classifying SNP/INS/DEL by allele
    length. Handles plain or gzipped VCF; keeps only PASS/'.' calls."""
    import gzip

    variants: list[Variant] = []
    opener = gzip.open if str(vcf_path).endswith(".gz") else open
    with opener(vcf_path, "rt", encoding="utf-8") as fh:  # type: ignore[operator]
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            if len(f) > 6 and f[6] not in (".", "PASS"):
                continue
            try:
                pos = int(f[1])
            except ValueError:
                continue
            ref = f[3].upper()
            alt = f[4].split(",")[0].upper()          # first ALT allele
            if not ref or not alt or alt == ".":
                continue
            if len(ref) == 1 and len(alt) == 1:
                kind = "SNP"
            elif len(alt) > len(ref):
                kind = "INS"
            elif len(alt) < len(ref):
                kind = "DEL"
            else:
                kind = "SNP"
            variants.append(Variant(pos, ref, alt, kind))
    return variants


def _run_clair3(reference: str, reads_path: Path, out_dir: Path,
                model: str | None, clair3_cmd: str, threads: int) -> Path | None:
    """Align reads to the reference and run Clair3; return the merged VCF path, or None if
    the tool chain isn't installed. Raises on a genuine mid-run error (caught by the caller,
    which then falls back to the pure-Python diff)."""
    import shlex
    import shutil as _sh
    import subprocess

    tools = [shlex.split(clair3_cmd)[0], "minimap2", "samtools"]
    if any(_sh.which(t) is None for t in tools):
        return None

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ref_fa = out_dir / "clair3_ref.fa"
    ref_fa.write_text(f">ref\n{reference}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(ref_fa)], check=True, capture_output=True)

    bam = out_dir / "clair3_reads.bam"
    # minimap2 | samtools sort. Popen as a context manager so minimap2 is always closed
    # and reaped even when samtools sort raises (otherwise it leaks as a zombie holding an
    # open pipe). Its __exit__ closes the pipe (SIGPIPE-ing minimap2) before waiting, so no
    # deadlock on the failure path. Also check minimap2's own exit: it could die mid-stream
    # while sort still succeeds on a truncated BAM.
    with subprocess.Popen(
        ["minimap2", "-ax", "map-ont", "-t", str(threads), str(ref_fa), str(reads_path)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    ) as mm:
        subprocess.run(["samtools", "sort", "-@", str(threads), "-o", str(bam)],
                       stdin=mm.stdout, check=True, capture_output=True)
        mm.stdout.close()
        mm.wait()
        if mm.returncode:
            raise subprocess.CalledProcessError(mm.returncode, "minimap2")
    subprocess.run(["samtools", "index", str(bam)], check=True, capture_output=True)

    c3_out = out_dir / "clair3"
    cmd = shlex.split(clair3_cmd) + [
        f"--bam_fn={bam}", f"--ref_fn={ref_fa}", f"--output={c3_out}",
        "--platform=ont", f"--threads={threads}", "--include_all_ctgs",
    ]
    if model:
        cmd.append(f"--model_path={model}")
    subprocess.run(cmd, check=True, capture_output=True)
    vcf = c3_out / "merge_output.vcf.gz"
    return vcf if vcf.exists() else None


def call_variants_clair3(
    assembly: str,
    reference: str,
    reads_path: Path | None,
    out_dir: Path,
    *,
    model: str | None = None,
    clair3_cmd: str = "run_clair3.sh",
    threads: int = 1,
    min_coverage: float = 0.5,
    runner=_run_clair3,
) -> tuple[list[Variant], float, str]:
    """Read-level variant calling with Clair3, falling back to the assembly-vs-reference
    diff on ANY failure. ``identity``/``status`` still come from the assembly-vs-reference
    alignment (the deliverable comparison); Clair3 supplies the read-level variant CALLS."""
    py_variants, identity, status = call_variants(assembly, reference, min_coverage=min_coverage)
    if status in ("no_alignment",) or not reference:
        return py_variants, identity, status
    if not reads_path or not Path(reads_path).exists():
        log.warning("clair3 backend: no reads available; using assembly-vs-reference diff")
        return py_variants, identity, status
    try:
        vcf = runner(reference, Path(reads_path), Path(out_dir), model, clair3_cmd, threads)
    except Exception as exc:                       # any subprocess/env error -> fall back
        log.warning("clair3 backend failed (%s); using assembly-vs-reference diff", exc)
        return py_variants, identity, status
    if vcf is None or not Path(vcf).exists():
        log.info("clair3 not installed / produced no VCF; using assembly-vs-reference diff")
        return py_variants, identity, status
    variants = _parse_vcf_variants(vcf)
    # Preserve a truncated/low-coverage assembly verdict: read-level Clair3 calls do not
    # change the fact that the assembly does not span the whole reference.
    if status not in ("low_coverage", "partial"):
        status = "identical" if not variants else "ok"
    return variants, identity, status


def _vcf_info(v: Variant) -> str:
    """VCF INFO string carrying the Feature 06 confidence context (flags only when set)."""
    parts = [f"TYPE={v.kind}"]
    if v.on_homopolymer:
        parts.append("HOMOPOLYMER")
    if v.on_dam_dcm:
        parts.append("DAM_DCM")
    if v.frame_consequence:
        parts.append(f"FRAME={v.frame_consequence}")
    if v.likely_artifact:
        parts.append("LIKELY_ARTIFACT")
    if v.plasmid_pos is not None:
        parts.append(f"PLASMID_POS={v.plasmid_pos}")
    return ";".join(parts)


def _write_vcf(path: Path, chrom: str, reference: str, variants: list[Variant]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##source=PlasValidate variants (assembly-vs-reference)\n")
        fh.write(f"##contig=<ID={chrom},length={len(reference)}>\n")
        fh.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant type">\n')
        fh.write('##INFO=<ID=HOMOPOLYMER,Number=0,Type=Flag,Description="In a >=4 bp homopolymer run (ONT indel-prone)">\n')
        fh.write('##INFO=<ID=DAM_DCM,Number=0,Type=Flag,Description="In a Dam GATC / Dcm CC[AT]GG methylation motif">\n')
        fh.write('##INFO=<ID=FRAME,Number=1,Type=String,Description="Indel in an annotated coding sequence: in-frame or frameshift">\n')
        fh.write('##INFO=<ID=LIKELY_ARTIFACT,Number=0,Type=Flag,Description="Homopolymer/methylation context: nanopore reads can miscall here on their own">\n')
        fh.write('##INFO=<ID=PLASMID_POS,Number=1,Type=Integer,Description="Position on the delivered plasmid sequence">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for v in sorted(variants, key=lambda x: x.pos):
            fh.write(f"{chrom}\t{v.pos}\t.\t{v.ref}\t{v.alt}\t.\t.\t{_vcf_info(v)}\n")


DIFFERENCES_SUFFIX = "differences.tsv"
_DIFF_COLUMNS = ("ref_pos", "plasmid_pos", "kind", "ref", "alt", "context", "likely_artifact",
                 "feature", "frame")


def _write_differences(path: Path, variants: list[Variant]) -> None:
    """One row per difference, in the delivered plasmid's terms, for QC and the report."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_DIFF_COLUMNS) + "\n")
        for v in sorted(variants, key=lambda x: x.pos):
            fh.write("\t".join(str(x) for x in (
                v.pos, "" if v.plasmid_pos is None else v.plasmid_pos, v.kind, v.ref, v.alt,
                v.context, "yes" if v.likely_artifact else "no", v.feature,
                v.frame_consequence or "")) + "\n")


def load_features(annotate_dir: Path | None, barcode: str) -> list[tuple[str, str, int, int]]:
    """pLannotate's features for *barcode* as (name, type, start, end), 1-based inclusive on
    the delivered plasmid; empty when annotation did not run or finish."""
    if annotate_dir is None or not Path(annotate_dir).is_dir():
        return []
    import csv
    for path in sorted(Path(annotate_dir).glob(f"{barcode}_*.csv")):
        try:
            with open(path, encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
        except (OSError, csv.Error):
            continue
        out = []
        for r in rows:
            try:
                start, end = int(float(r["start location"])) + 1, int(float(r["end location"]))
            except (KeyError, TypeError, ValueError):
                continue
            try:
                strand = -1 if int(float(r.get("strand") or 1)) < 0 else 1
            except ValueError:
                strand = 1
            out.append((r.get("Feature") or r.get("sseqid") or "", r.get("Type") or "",
                        start, end, strand))
        return out
    return []


def variant_barcode(
    barcode: str,
    assembly_path: Path,
    reference_path: Path | None,
    out_path: Path,
    *,
    features=None,
    min_coverage: float = 0.5,
    backend: str = "python",
    reads_path: Path | None = None,
    clair3_model: str | None = None,
    clair3_cmd: str = "run_clair3.sh",
    threads: int = 1,
    alias: str | None = None,
    reference_requested: bool = False,
    progress: "BarcodeProgress | None" = None,
) -> VariantResult:
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    assembly = (_longest_seq(assembly_path) or "").upper()
    if not assembly:
        if progress is not None:
            progress.finish()
        return VariantResult(barcode, None, None, None, status="empty",
                             seconds=time.perf_counter() - start)

    def no_call(status: str) -> VariantResult:
        if progress is not None:
            progress.finish()
        return VariantResult(barcode, None, None, len(assembly), status=status,
                             seconds=time.perf_counter() - start)

    if reference_path is None:
        # Asked for (--references) but nothing matched this barcode: say so, so the sample
        # is not taken for one that was checked against its design.
        return no_call(REFERENCE_NOT_FOUND if reference_requested else "no_reference")
    try:
        reference = load_reference(reference_path, barcode, alias)
    except (ReferenceError, OSError) as exc:
        log.warning("%s: reference not usable: %s", barcode, exc)
        return no_call(REFERENCE_UNUSABLE)
    cmp = compare(assembly, reference, min_coverage=min_coverage, features=features)
    variants, identity, status = cmp.variants, cmp.identity, cmp.status
    if backend == "clair3":
        variants, identity, status = call_variants_clair3(
            assembly, reference, reads_path, out_path.parent,
            model=clair3_model, clair3_cmd=clair3_cmd, threads=threads,
            min_coverage=min_coverage)
        annotate_variants(variants, reference)

    vcf: Path | None = None
    if status in ("ok", "identical", "low_coverage", "partial", "region"):
        _write_vcf(out_path, barcode, reference, variants)
        _write_differences(out_path.with_name(f"{barcode}.{DIFFERENCES_SUFFIX}"), variants)
        vcf = out_path

    n_snp = sum(1 for v in variants if v.kind == "SNP")
    n_ins = sum(1 for v in variants if v.kind == "INS")
    n_del = sum(1 for v in variants if v.kind == "DEL")
    n_artifact = sum(1 for v in variants if v.likely_artifact)

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return VariantResult(
        barcode, vcf, len(reference), len(assembly),
        n_snp, n_ins, n_del, identity, status, elapsed, variants,
        n_likely_artifact=n_artifact,
        ref_covered=cmp.ref_covered, plasmid_covered=cmp.plasmid_covered,
    )


def _variant_worker(task) -> VariantResult:
    (barcode, assembly_path, reference_path, out_path, min_coverage,
     backend, reads_path, clair3_model, clair3_cmd, threads, alias, requested, features) = task
    return variant_barcode(
        barcode, assembly_path, reference_path, out_path, features=features,
        min_coverage=min_coverage, backend=backend, reads_path=reads_path,
        clair3_model=clair3_model, clair3_cmd=clair3_cmd, threads=threads,
        alias=alias, reference_requested=requested, progress=None,
    )


def write_summary(path: Path, results: list[VariantResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tref_len\tasm_len\tn_snp\tn_ins\tn_del\ttotal\t"
                 "likely_artifact\tidentity_pct\tstatus\tref_covered_pct\t"
                 "plasmid_covered_pct\n")
        for r in results:
            ref_len = "" if r.ref_len is None else str(r.ref_len)
            asm_len = "" if r.asm_len is None else str(r.asm_len)
            fh.write(
                f"{r.barcode}\t{ref_len}\t{asm_len}\t{r.n_snp}\t{r.n_ins}\t{r.n_del}\t"
                f"{r.total}\t{r.n_likely_artifact}\t{r.identity * 100:.3f}\t{r.status}\t"
                f"{'' if r.ref_covered is None else f'{r.ref_covered * 100:.1f}'}\t"
                f"{'' if r.plasmid_covered is None else f'{r.plasmid_covered * 100:.1f}'}\n"
            )


def run(
    input_dir: Path,
    output_dir: Path,
    references: Path | None = None,
    *,
    processes: int = 1,
    min_coverage: float = 0.5,
    backend: str = "python",
    reads_dir: Path | None = None,
    clair3_model: str | None = None,
    clair3_cmd: str = "run_clair3.sh",
    threads: int = 1,
    aliases: dict[str, str] | None = None,
    annotate_dir: Path | None = None,
    progress: "BarcodeProgress | None" = None,
) -> list[VariantResult]:
    """Call variants for every FASTA in *input_dir* against a matching reference.

    ``backend`` selects the caller: ``"python"`` (default) is the pure-Python
    assembly-vs-reference diff; ``"clair3"`` is the read-level Clair3 caller, which needs
    the reads (``reads_dir``) and degrades to the Python diff if Clair3 isn't installed.
    *aliases* maps a barcode to its sample-sheet alias, for alias-named references.
    """
    aliases = aliases or {}
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    fastas = sorted(input_dir.glob("*.fasta"))
    if not fastas:
        # No assembly to compare (e.g. the barcode produced none). That is a QC FAIL for the
        # barcode, not a pipeline error: raising here turned it into status="error" and lost
        # the rest of the report (E14).
        log.warning("no FASTAs in %s; nothing to call variants against", input_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        write_summary(output_dir / SUMMARY_FILENAME, [])
        return []

    reads_by_bc = dict(find_barcode_files(reads_dir)) if reads_dir else {}

    output_dir.mkdir(parents=True, exist_ok=True)
    tasks = [
        (fasta.stem, fasta, find_reference(references, fasta.stem, aliases.get(fasta.stem)),
         output_dir / f"{fasta.stem}.vcf", min_coverage,
         backend, reads_by_bc.get(fasta.stem), clair3_model, clair3_cmd, threads,
         aliases.get(fasta.stem), references is not None,
         load_features(annotate_dir, fasta.stem))
        for fasta in fastas
    ]

    results: list[VariantResult] = []
    if processes == 1:
        for (bc, fasta, ref, out_path, min_cov,
             be, reads_path, c3_model, c3_cmd, thr, alias, requested, feats) in tasks:
            results.append(
                variant_barcode(bc, fasta, ref, out_path, features=feats, min_coverage=min_cov,
                                backend=be, reads_path=reads_path, clair3_model=c3_model,
                                clair3_cmd=c3_cmd, threads=thr, alias=alias,
                                reference_requested=requested, progress=progress)
            )
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_variant_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results

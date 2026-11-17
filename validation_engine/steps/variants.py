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

from .reorient import (REFERENCE_NOT_FOUND, REFERENCE_UNUSABLE, ReferenceError, _longest_seq,
                       find_reference, load_reference, load_reference_record, orient, revcomp)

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
    strand: str = "+"                     # "-": the reference reads the plasmid's other strand
    # a long deletion: the design's features it takes bases out of, "name:type:bases:length"
    # joined by ";" (design_features.removed), genes first
    removes: str = ""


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
    ref_name: str = ""                    # the reference's name (its header's first word)
    plasmid_span: tuple[int, int] | None = None   # see Comparison.plasmid_span
    insert: bool = False                  # checked as an insert (a region of the plasmid)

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
        # an inserted run with no run of that base beside it has nothing to miscount
        return (b, run) if run and run + len(added) >= min_run else None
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


# An insertion or deletion longer than this, of more than one base, is never a read error.
READ_ERROR_MAX = 3


def _a_stretch(v: Variant) -> bool:
    if v.kind not in ("INS", "DEL"):
        return False
    changed = (v.ref if v.kind == "DEL" else v.alt)[1:].upper()
    return len(changed) > READ_ERROR_MAX and len(set(changed)) > 1


def annotate_variants(variants: list[Variant], reference: str) -> list[Variant]:
    """Tag each variant with its context, IN PLACE (returns the same list).

    Derived from the reference alone: a homopolymer run or a Dam/Dcm site, where nanopore
    reads miscall on their own, marks a call *likely_artifact* and is named in *context*.
    Whether an indel shifts a reading frame depends on it being in a coding sequence, which
    only the annotation knows (see _place); nothing is guessed here.
    """
    n = len(reference)
    for v in variants:
        if _a_stretch(v):
            # nanopore reads miscall a base or a few, or a run's length: not a stretch of
            # mixed bases (an 861-base deletion was put down to "a run of 6 T" at its edge)
            v.on_homopolymer = v.on_dam_dcm = v.likely_artifact = False
            v.context, v.frame_consequence = "", None
            continue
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


def _design_base(v: Variant, assembly: str) -> str:
    """The reference's base at a substitution, on the delivered plasmid's strand."""
    here = assembly[v.plasmid_pos - 1]
    flip = here != v.alt and here == v.alt.translate(_COMP)
    return v.ref.translate(_COMP) if flip else v.ref


def _protein_change(v: Variant, feature, assembly: str,
                    design_at: dict[int, str] | None = None) -> str | None:
    """What a substitution inside a coding sequence does to the protein, e.g.
    "missense Leu3Pro", "synonymous Leu3", "nonsense Lys2*", "stop lost *7Gln",
    reading the codon from the delivered plasmid (the gene may be on either strand and may
    cross the origin). *design_at* holds the reference's base at every substitution
    (plasmid position -> base), so two changes in one codon are read together. None if the
    codon can't be read. The codon is read by consequence, the validation report's
    translator, so the two reports can't disagree."""
    from ..consequence import _substitution
    design_at = dict(design_at or {})
    design_at.setdefault(v.plasmid_pos, _design_base(v, assembly))
    c = _substitution({"plasmid_pos": v.plasmid_pos, "plasmid": assembly[v.plasmid_pos - 1]},
                      feature, assembly, design_at)
    if c is None:
        return None
    a, b, no = c["aa_ref"].replace("Ter", "*"), c["aa_alt"].replace("Ter", "*"), c["codon_no"]
    if c["effect"] == "synonymous":
        return f"synonymous {a}{no}"
    if c["effect"] == "nonsense":
        return f"nonsense {a}{no}*"
    if c["effect"] == "stop lost":
        return f"stop lost *{no}{b}"
    return f"missense {a}{no}{b}"


def _place(variants: list[Variant], features, assembly: str = "") -> None:
    """Name the annotated feature each change falls in (a coding sequence first) and, inside
    a coding sequence, its effect: for an indel whether it keeps the reading frame, for a
    substitution what it does to the protein. *features* are (name, type, start, end[,
    strand[, partial]]) on the delivered plasmid, 1-based and inclusive; a feature across
    the origin has start > end. *partial* is (bp found, bp in the whole feature) for a
    fragment hit: it starts somewhere inside the gene, so its codons can't be counted and a
    substitution gets no protein change, but an indel's frame effect holds."""
    design_at = {v.plasmid_pos: _design_base(v, assembly) for v in variants
                 if v.kind == "SNP" and v.plasmid_pos and assembly}
    for v in variants:
        p = v.plasmid_pos
        if p is None or not features:
            continue
        hits = [f for f in features
                if (f[2] <= p <= f[3] if f[2] <= f[3] else (p >= f[2] or p <= f[3]))]
        hits.sort(key=lambda f: f[1] != "CDS")
        if not hits:
            continue
        partial = hits[0][5] if len(hits[0]) > 5 else None
        v.feature = hits[0][0] + (f" (partial: {partial[0]} of {partial[1]} bp)"
                                  if partial else "")
        if v.kind in ("INS", "DEL") and hits[0][1] == "CDS":
            net = abs(len(v.alt) - len(v.ref))
            v.frame_consequence = "in-frame" if net % 3 == 0 else "frameshift"
        elif v.kind == "SNP" and hits[0][1] == "CDS" and assembly and not partial:
            v.frame_consequence = _protein_change(v, hits[0], assembly, design_at)


# A deletion this long, or one that takes a whole feature out, is named by what it removes.
REMOVES_MIN = 30


def _name_removed(variants: list[Variant], design_features, reflen: int) -> None:
    """Each long deletion's design features it removes (*design_features* in the design's own
    positions, which are the reference's: ``Variant.pos`` and ``ref``)."""
    if not design_features or not reflen:
        return
    from ..design_features import removed
    for v in variants:
        if v.kind != "DEL" or len(v.ref) < 2:
            continue
        deleted = {((v.pos + j - 1) % reflen) + 1 for j in range(1, len(v.ref))}
        hits = removed(deleted, design_features, reflen)
        if hits and (len(deleted) >= REMOVES_MIN or any(h["bases"] == h["length"] for h in hits)):
            v.removes = ";".join(f"{h['name'].replace(';', ',').replace(':', ' ')}:{h['type']}:"
                                 f"{h['bases']}:{h['length']}" for h in hits[:4])


@dataclass
class Comparison:
    variants: list[Variant]
    identity: float
    status: str
    ref_covered: float = 0.0
    plasmid_covered: float = 0.0
    # the stretch of the delivered plasmid the reference was compared over, 1-based and
    # inclusive on its forward strand (start > end when it crosses base 1); None if nothing
    plasmid_span: tuple[int, int] | None = None


REGION_FRACTION = 0.5   # a reference under half the plasmid's length checks a region of it
# A reference marked as an insert but within this share of the plasmid's own length is the
# whole design: it is compared as one, so an exact clone PASSes and no stretch is left
# unchecked (1.3.4; it was a region check that WARNed "covers the whole plasmid").
WHOLE_FRACTION = 0.05


def checks_region(reflen: int, plasmid_len: int | None, insert: bool = False) -> bool:
    """Whether a reference *reflen* bp long is compared as a region of a *plasmid_len* bp
    plasmid: under half its length, or marked as an insert (*insert*) and not within
    ``WHOLE_FRACTION`` of its length."""
    if not plasmid_len:
        return insert
    if reflen < REGION_FRACTION * plasmid_len:
        return True
    return insert and abs(reflen - plasmid_len) > WHOLE_FRACTION * plasmid_len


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


SEAM_GAP_MAX = 0.05     # an unaligned stretch longer than this share of the reference is a
                        # structural difference: compare() cuts the circles again elsewhere
RECUT_WHOLE = 0.98      # ... and takes that comparison when it covers both sequences this far
RECUT_MAX_CHANGE = 0.25  # and its insertions and deletions add or remove at most this share of
                         # the plasmid: past it the design more likely leaves part of the
                         # plasmid out (or the plasmid is cut short), which the coverage says


def _iupac_equalities() -> list[tuple[str, str]]:
    return [(code, base) for code, bases in _IUPAC.items() if len(bases) > 1 for base in bases]


def _left_align(v: Variant, ref_at, qlen: int | None) -> Variant:
    """Shift an insertion or deletion to its leftmost equivalent place (VCF convention, as
    minimap2 places them), so a change in a run gets the same position wherever it was
    found. It doesn't cross the reference's first base: a VCF record can't wrap. *ref_at*
    gives the reference base at a 0-based index (circular). Takes a record anchored on the
    base before the change; run it once per record."""
    L = ref_at.length
    if v.kind == "DEL":
        seq, start = v.ref[1:], v.pos % L    # first deleted base, 0-based
        # one that runs over the first base is moved right, where an equivalent exists
        while start + len(seq) > L and ref_at(start) == ref_at(start + len(seq)) \
                and start < 2 * L:
            seq = seq[1:] + ref_at(start + len(seq))
            start += 1
            if v.q_idx is not None:
                v.q_idx += 1
        start %= L
        while start >= 2 and ref_at(start - 1) == seq[-1]:
            start -= 1
            seq = ref_at(start) + seq[:-1]
            if v.q_idx is not None:
                v.q_idx -= 1
        if start == 0 and len(seq) < L:
            # the reference's first bases are missing: VCF anchors on the base after
            nxt = ref_at(len(seq))
            v.pos, v.ref, v.alt = 1, seq + nxt, nxt
        else:
            anchor = ref_at(start - 1)
            v.pos, v.ref, v.alt = start, anchor + seq, anchor
    elif v.kind == "INS":
        seq, after = v.alt[1:], (v.pos - 1) % L   # inserted after this 0-based index
        while after >= 1 and ref_at(after) == seq[-1]:
            seq = ref_at(after) + seq[:-1]
            after -= 1
            if v.q_idx is not None:
                v.q_idx -= 1
        anchor = ref_at(after)
        v.pos, v.ref, v.alt = after + 1, anchor, anchor + seq
    if v.q_idx is not None and qlen:
        v.q_idx %= qlen
    return v


def _pos1(idx: int, ref_at) -> int:
    return (idx % ref_at.length) + 1


def _affine_cigar(query: str, target: str, mismatch: int = 4, gap_open: int = 6,
                  gap_extend: int = 1) -> str:
    """Global alignment with affine gaps (Gotoh), as a CIGAR of =, X, I (query only) and D
    (target only). A unit-cost aligner splits one 20-base deletion into a scatter of small
    ones at the same cost; with a price on opening a gap it stays one. For the short
    stretches minimap2 leaves unaligned, so plain Python is fast enough."""
    n, m = len(query), len(target)
    INF = float("inf")
    # M: ends in a match/mismatch; X: ends in a gap in the target (I); Y: gap in query (D)
    M = [[INF] * (m + 1) for _ in range(n + 1)]
    X = [[INF] * (m + 1) for _ in range(n + 1)]
    Y = [[INF] * (m + 1) for _ in range(n + 1)]
    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = gap_open + i * gap_extend
    for j in range(1, m + 1):
        Y[0][j] = gap_open + j * gap_extend
    for i in range(1, n + 1):
        qi = query[i - 1]
        Mi, Mp, Xi, Xp, Yi = M[i], M[i - 1], X[i], X[i - 1], Y[i]
        Yp = Y[i - 1]
        for j in range(1, m + 1):
            cost = 0 if _base_matches(target[j - 1], qi) else mismatch
            Mi[j] = min(Mp[j - 1], Xp[j - 1], Yp[j - 1]) + cost
            Xi[j] = min(Mp[j] + gap_open, Xp[j], Yp[j] + gap_open) + gap_extend
            Yi[j] = min(Mi[j - 1] + gap_open, Yi[j - 1], Xi[j - 1] + gap_open) + gap_extend
    ops: list[str] = []
    i, j = n, m
    state = min(("M", M[n][m]), ("X", X[n][m]), ("Y", Y[n][m]), key=lambda t: t[1])[0]
    while i > 0 or j > 0:
        if state == "M":
            cost = 0 if _base_matches(target[j - 1], query[i - 1]) else mismatch
            ops.append("=" if cost == 0 else "X")
            prev = M[i][j] - cost
            state = "M" if M[i - 1][j - 1] == prev else "X" if X[i - 1][j - 1] == prev else "Y"
            i, j = i - 1, j - 1
        elif state == "X":
            ops.append("I")
            if i - 1 >= 0 and X[i - 1][j] + gap_extend == X[i][j] and i > 1:
                state = "X"
            elif M[i - 1][j] + gap_open + gap_extend == X[i][j]:
                state = "M"
            elif Y[i - 1][j] + gap_open + gap_extend == X[i][j]:
                state = "Y"
            i -= 1
        else:
            ops.append("D")
            if Y[i][j - 1] + gap_extend == Y[i][j] and j > 1:
                state = "Y"
            elif M[i][j - 1] + gap_open + gap_extend == Y[i][j]:
                state = "M"
            elif X[i][j - 1] + gap_open + gap_extend == Y[i][j]:
                state = "X"
            j -= 1
    ops.reverse()
    cigar, run, last = [], 0, ""
    for op in ops:
        if op == last:
            run += 1
        else:
            if last:
                cigar.append(f"{run}{last}")
            last, run = op, 1
    if last:
        cigar.append(f"{run}{last}")
    return "".join(cigar)


def _affine_span(query: str, target: str, mismatch: int = 4, gap_open: int = 5,
                 gap_extend: int = 1) -> int:
    """How much of *target* a whole *query* aligns to when both start together and the
    target may run on (affine gaps; free trailing target). Places the plasmid's end of an
    insert-only reference: with unit costs two extra bases at a junction tie with two
    substitutions, and the insertion was described as SNPs."""
    n, m = len(query), len(target)
    if n == 0:
        return 0
    INF = float("inf")
    prev_m = [INF] * (m + 1)
    prev_x = [INF] * (m + 1)                     # gap in the target (query base unmatched)
    prev_y = [INF] * (m + 1)                     # gap in the query (target base unmatched)
    prev_m[0] = 0
    for j in range(1, m + 1):
        prev_y[j] = gap_open + j * gap_extend
    for i in range(1, n + 1):
        cur_m, cur_x, cur_y = [INF] * (m + 1), [INF] * (m + 1), [INF] * (m + 1)
        cur_x[0] = gap_open + i * gap_extend
        qi = query[i - 1]
        for j in range(1, m + 1):
            cost = 0 if _base_matches(qi, target[j - 1]) else mismatch
            cur_m[j] = min(prev_m[j - 1], prev_x[j - 1], prev_y[j - 1]) + cost
            cur_x[j] = min(prev_m[j] + gap_open, prev_x[j], prev_y[j] + gap_open) + gap_extend
            cur_y[j] = min(cur_m[j - 1] + gap_open, cur_y[j - 1], cur_x[j - 1] + gap_open) \
                + gap_extend
        prev_m, prev_x, prev_y = cur_m, cur_x, cur_y
    ends = [min(prev_m[j], prev_x[j], prev_y[j]) for j in range(m + 1)]
    best = min(ends)
    # on a tie, the span closest to the query's own length
    return min((j for j in range(m + 1) if ends[j] == best), key=lambda j: abs(j - n))


def _calls_between(plasmid_seg: str, ref_seg: str, ref_off: int, q_off: int, ref_at,
                   qlen: int) -> list[Variant]:
    """The differences between a stretch of the plasmid and the stretch of the reference it
    stands for, aligned end to end. *ref_off* and *q_off* are where the stretches start on
    the reference and on the aligned plasmid (0-based, circular)."""
    # The bases the two stretches share at either end match; only the core between differs.
    head = 0
    while head < min(len(plasmid_seg), len(ref_seg)) and _base_matches(ref_seg[head],
                                                                        plasmid_seg[head]):
        head += 1
    tail = 0
    while tail < min(len(plasmid_seg), len(ref_seg)) - head and _base_matches(
            ref_seg[-1 - tail], plasmid_seg[-1 - tail]):
        tail += 1
    q_core = plasmid_seg[head:len(plasmid_seg) - tail]
    r_core = ref_seg[head:len(ref_seg) - tail]
    if not q_core and not r_core:
        return []
    if not q_core:
        core = f"{len(r_core)}D"
    elif not r_core:
        core = f"{len(q_core)}I"
    else:
        core = _affine_cigar(q_core, r_core)
    cigar = (f"{head}=" if head else "") + core + (f"{tail}=" if tail else "")
    out: list[Variant] = []
    i = j = 0                                    # into ref_seg, plasmid_seg
    num = ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
            continue
        n, num = int(num), ""
        if ch in "=X":
            for k in range(n):
                rb, qb = ref_seg[i + k], plasmid_seg[j + k]
                if not _base_matches(rb, qb):
                    out.append(Variant(_pos1(ref_off + i + k, ref_at), rb, qb, "SNP",
                                       q_idx=(q_off + j + k) % qlen))
            i += n
            j += n
        elif ch == "I":                          # bases in the plasmid, not in the reference
            anchor = ref_at(ref_off + i - 1)
            out.append(Variant(_pos1(ref_off + i - 1, ref_at), anchor,
                               anchor + plasmid_seg[j:j + n], "INS", q_idx=(q_off + j) % qlen))
            j += n
        elif ch == "D":                          # reference bases the plasmid lacks
            anchor = ref_at(ref_off + i - 1)
            out.append(Variant(_pos1(ref_off + i - 1, ref_at), anchor + ref_seg[i:i + n],
                               anchor, "DEL", q_idx=(q_off + j - 1) % qlen))
            i += n
    return out


class _RefAt:
    """Circular base lookup on the reference."""
    def __init__(self, reference: str):
        self.reference, self.length = reference, len(reference)

    def __call__(self, idx: int) -> str:
        return self.reference[idx % self.length]


def _seam_calls(query: str, reference: str, r_st: int, r_en: int, q_st: int,
                q_en: int) -> list[Variant]:
    """The differences minimap2 leaves out at the ends of its alignment. The plasmid is
    aligned as a line cut at the reference's first base, so the stretch it leaves unaligned
    at both ends is one piece of each circle: plasmid query[q_en:] + query[:q_st] against
    reference [r_en, r_st + len) (circular). A SNP within ~20 bp of the cut, or a short
    indel within ~40 bp, was soft-clipped and never called, so the clone read as identical."""
    reflen, qlen = len(reference), len(query)
    ref_gap = r_st + reflen - r_en
    q_gap = qlen - (q_en - q_st)
    if q_gap < 0 or max(abs(ref_gap), q_gap) > SEAM_GAP_MAX * reflen:
        return []
    ref_at = _RefAt(reference)
    if ref_gap < 0:
        # The alignment runs past a full turn: its last -ref_gap bases repeat the start of
        # the plasmid, a duplicated seam. They and any unaligned bases are extra.
        k = -ref_gap
        return _calls_between(query[q_en - k:] + query[:q_st], "", r_st, q_en - k, ref_at,
                              qlen)
    if ref_gap == 0 and q_gap == 0:
        return []
    ref_seg = "".join(ref_at(k) for k in range(r_en, r_en + ref_gap))
    plasmid_seg = query[q_en:] + query[:q_st]
    return _calls_between(plasmid_seg, ref_seg, r_en, q_en, ref_at, qlen)


REGION_MAX_EDITS = 0.3   # an insert whose best placement differs in more bases than this
                         # share is not found in the plasmid: no region check is made


def _region_calls(query: str, reference: str):
    """Differences between an insert-only *reference* and the plasmid *query*, checking the
    insert from its first base to its last. The whole insert is placed on the circular
    plasmid, on either strand, by an end-to-end (semi-global) alignment, so a change next to
    either junction is inside the stretch compared; minimap2 aligned it locally and clipped
    those ends, and a change 5-12 bp from the insert's start was missed in 29% of plasmids.
    Returns ``(variants, walk_query, minus, identity, plasmid_share, (start, length))``
    with each variant's q_idx on *walk_query* and the compared stretch's start on it, or
    None when the insert isn't in the plasmid."""
    import edlib
    import mappy

    L, n = len(query), len(reference)
    if n == 0 or L == 0:
        return None
    best = None
    for minus, walk in ((False, query), (True, revcomp(query))):
        hit = edlib.align(reference, walk + walk, mode="HW", task="locations",
                          additionalEqualities=_iupac_equalities())
        if hit["editDistance"] >= 0 and hit["locations"] and (
                best is None or hit["editDistance"] < best[0]):
            best = (hit["editDistance"], minus, walk, hit["locations"][0])
    if best is None or best[0] > REGION_MAX_EDITS * n:
        return None
    dist, minus, walk, (s, e) = best
    # a margin either side, so the ends are placed by the affine alignment below, not by
    # this unit-cost placement
    margin = 30
    s -= margin
    seg = "".join((walk + walk + walk)[L + s + k] for k in range(e + 1 - s + margin))
    ref_at = _RefAt(reference)
    variants: list[Variant] = []
    aln = None
    for preset in _PRESETS:
        aligner = mappy.Aligner(seq=seg, preset=preset)
        if aligner:
            aln = max((h for h in aligner.map(reference) if h.strand == 1),
                      key=lambda h: h.mlen, default=None)
        if aln is not None:
            break
    if aln is None:
        return None
    # the ends minimap2 clipped, each aligned whole against the plasmid beside the hit
    left_ref, right_ref = reference[:aln.q_st], reference[aln.q_en:]
    u = _affine_span(left_ref[::-1], seg[:aln.r_st][::-1])
    variants += _calls_between(seg[aln.r_st - u:aln.r_st], left_ref, 0, s + aln.r_st - u,
                               ref_at, L)
    w = _affine_span(right_ref, seg[aln.r_en:])
    variants += _calls_between(seg[aln.r_en:aln.r_en + w], right_ref, aln.q_en,
                               s + aln.r_en, ref_at, L)
    plasmid_span = aln.r_en + w - (aln.r_st - u)
    qi, ri = aln.q_st, aln.r_st              # into reference, seg
    for length, op in aln.cigar:
        if op == 0:
            for k in range(length):
                rb, pb = reference[qi + k], seg[ri + k]
                if not _base_matches(rb, pb):
                    variants.append(Variant(qi + k + 1, rb, pb, "SNP",
                                            q_idx=(s + ri + k) % L))
            qi += length
            ri += length
        elif op == 1:                        # in the insert, not the plasmid
            anchor = ref_at(qi - 1)
            variants.append(Variant(_pos1(qi - 1, ref_at), anchor + reference[qi:qi + length],
                                    anchor, "DEL", q_idx=(s + ri - 1) % L))
            qi += length
        elif op == 2:                        # in the plasmid, not the insert
            anchor = ref_at(qi - 1)
            variants.append(Variant(_pos1(qi - 1, ref_at), anchor,
                                    anchor + seg[ri:ri + length], "INS",
                                    q_idx=(s + ri) % L))
            ri += length
    identity = 1.0 - dist / n
    return (variants, walk, minus, identity, min(plasmid_span / L, 1.0),
            ((s + aln.r_st - u) % L, min(plasmid_span, L)))


def _span_on_plasmid(start: int, length: int, walk_len: int, minus: bool, to_plasmid,
                     plasmid_len: int) -> tuple[int, int] | None:
    """A stretch of the walked sequence (*start*, *length*; the walk is the oriented
    plasmid, reverse-complemented when *minus*) as (first, last) 1-based on the delivered
    plasmid's forward strand, crossing base 1 when first > last."""
    if length <= 0 or plasmid_len <= 0:
        return None
    if length >= plasmid_len:
        return (1, plasmid_len)
    lo, hi = start, start + length - 1                    # on the walk
    if minus:                                             # back onto the oriented plasmid
        lo, hi = walk_len - 1 - hi, walk_len - 1 - lo
    a, b = to_plasmid(lo % walk_len), to_plasmid(hi % walk_len)
    # to_plasmid may read the oriented plasmid backwards: take whichever end starts the
    # stretch going forward
    if ((a - 1 + length - 1) % plasmid_len) + 1 == b:
        return (a, b)
    return (b, a)


def compare(
    assembly: str,
    reference: str,
    *,
    min_coverage: float = 0.5,
    features=None,
    insert: bool = False,
    design_features=None,
    _recut: bool = False,
) -> Comparison:
    """Compare the delivered *assembly* with *reference*: the differences, each with its
    context, its position on the plasmid and the feature it falls in (*features*, see
    _place), the aligned-block identity, and how much of each sequence the alignment covers.
    *insert* checks the reference as an insert (a region of the plasmid) unless it is about
    the plasmid's own length; a reference under half the plasmid's length is one anyway
    (checks_region).
    *design_features* (the reference's own, in its positions) name what a long deletion
    removes; to name the feature a change falls in, put them, lifted onto the plasmid
    (design_features.lift), in *features*.
    """
    # Case carries no meaning here (a design exported with lower-case feature regions gave
    # one fake SNP per lower-case base: 6,361 on an exact clone).
    assembly, reference = assembly.upper(), reference.upper()
    reflen = len(reference)
    if reflen == 0:
        return Comparison([], 0.0, "no_alignment")

    # Orient to the reference frame first (rotate + strand), so the arbitrary circular
    # start doesn't manufacture end-variants.
    oriented, _cov, _orient_status, to_plasmid = orient(assembly, reference, min_coverage)
    query = oriented if oriented is not None else assembly
    if to_plasmid is None:
        to_plasmid = lambda idx: idx + 1          # noqa: E731 - compared as delivered

    # An insert on its own: the result is about that region, checked end to end.
    region = (_region_calls(query, reference)
              if checks_region(reflen, len(query), insert) else None)
    if region is not None:
        variants, walk_query, minus, identity, plasmid_covered, (w0, wlen) = region
        _finish(variants, reference, walk_query)
        deduped = _dedup(variants)
        annotate_variants(deduped, reference)
        _set_plasmid_pos(deduped, walk_query, minus, to_plasmid)
        _place(deduped, features, assembly)
        _name_removed(deduped, design_features, reflen)
        span = _span_on_plasmid(w0, wlen, len(walk_query), minus, to_plasmid, len(assembly))
        return Comparison(deduped, identity, "region", 1.0, plasmid_covered, span)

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
    q_end = q_start + (hit.q_en - hit.q_st)
    r_st, r_en = hit.r_st % reflen, hit.r_st % reflen + (hit.r_en - hit.r_st)
    if reflen >= REGION_FRACTION * asm_len:
        variants += _seam_calls(walk_query, reference, r_st, r_en, q_start, q_end)
    # (an insert the plasmid doesn't hold end to end is compared as it aligns, and is never
    # called a region match: its ends weren't checked)
    _finish(variants, reference, walk_query)
    deduped = _dedup(variants)

    status = _classify_variant_status(ref_covered, bool(deduped), asm_len, reflen, min_coverage)
    plasmid_covered = min((hit.q_en - hit.q_st) / asm_len, 1.0) if asm_len else 0.0

    # A long stretch left unaligned at the cut (the reference's base 1), too long for the
    # seam calls: an insertion or deletion of more than SEAM_GAP_MAX of the reference near
    # base 1 read as "does not cover the whole reference" or as extra sequence, where the
    # same change elsewhere is one difference. Cut both circles again in the middle of the
    # aligned stretch, so the change falls inside the alignment, and take that comparison
    # when it covers both sequences whole. It changes how the difference is described, not
    # that the plasmid differs.
    q_gap, ref_gap = asm_len - (q_end - q_start), reflen - (r_en - r_st)
    if not _recut and max(q_gap, ref_gap) > SEAM_GAP_MAX * reflen:
        h = (r_st + (r_en - r_st) // 2) % reflen
        again = compare(assembly, reference[h:] + reference[:h], min_coverage=min_coverage,
                        features=features, _recut=True)
        changed = sum(abs(len(v.alt) - len(v.ref)) for v in again.variants)
        if (again.status in ("ok", "identical") and again.ref_covered >= RECUT_WHOLE
                and again.plasmid_covered >= RECUT_WHOLE
                and changed <= RECUT_MAX_CHANGE * len(assembly)):
            for v in again.variants:
                v.pos = (v.pos - 1 + h) % reflen + 1          # back to the reference's own
            again.variants.sort(key=lambda v: v.pos)
            _name_removed(again.variants, design_features, reflen)
            return again

    annotate_variants(deduped, reference)
    minus = getattr(hit, "strand", 1) == -1
    _set_plasmid_pos(deduped, walk_query, minus, to_plasmid)
    _place(deduped, features, assembly)
    _name_removed(deduped, design_features, reflen)
    span = _span_on_plasmid(q_start, q_end - q_start, len(walk_query), minus, to_plasmid,
                            len(assembly))
    return Comparison(deduped, identity, status, ref_covered, plasmid_covered, span)


def _finish(variants: list[Variant], reference: str, walk_query: str) -> None:
    """Left-align every indel (VCF convention, as minimap2 places them)."""
    ref_at = _RefAt(reference)
    for v in variants:
        if v.kind in ("INS", "DEL"):
            _left_align(v, ref_at, len(walk_query))


def _dedup(variants: list[Variant]) -> list[Variant]:
    """An alignment spanning more than one turn can report a change twice: once each."""
    seen: set[tuple[int, str, str, str]] = set()
    out: list[Variant] = []
    for v in variants:
        key = (v.pos, v.ref, v.alt, v.kind)
        if key not in seen:
            seen.add(key)
            out.append(v)
    out.sort(key=lambda v: v.pos)
    return out


def _set_plasmid_pos(deduped: list[Variant], walk_query: str, minus: bool, to_plasmid) -> None:
    """Each change's 1-based position on the delivered plasmid, read on its own strand."""
    L = len(walk_query)
    for v in deduped:
        if v.q_idx is None:
            continue
        idx = v.q_idx
        if minus:
            # read on the plasmid's own strand: an insertion by its first base there, a
            # deletion by the base before the gap there (the base after it on the walk)
            v.strand = "-"
            if v.kind == "INS":
                idx = L - 1 - (v.q_idx + len(v.alt) - 2)
            elif v.kind == "DEL":
                idx = L - 1 - (v.q_idx + 1)
            else:
                idx = L - 1 - v.q_idx
        v.plasmid_pos = to_plasmid(idx % L)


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


def _vcf_info(v: Variant) -> str:
    """VCF INFO string carrying the Feature 06 confidence context (flags only when set)."""
    parts = [f"TYPE={v.kind}"]
    if v.on_homopolymer:
        parts.append("HOMOPOLYMER")
    if v.on_dam_dcm:
        parts.append("DAM_DCM")
    if v.frame_consequence:
        parts.append(f"FRAME={v.frame_consequence.replace(' ', '_')}")   # VCF INFO: no spaces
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
        fh.write('##INFO=<ID=FRAME,Number=1,Type=String,Description="Effect in an annotated coding sequence: in-frame or frameshift for an indel, the protein change for a substitution (e.g. missense_Leu3Pro)">\n')
        fh.write('##INFO=<ID=LIKELY_ARTIFACT,Number=0,Type=Flag,Description="Homopolymer/methylation context: nanopore reads can miscall here on their own">\n')
        fh.write('##INFO=<ID=PLASMID_POS,Number=1,Type=Integer,Description="Position on the delivered plasmid sequence">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for v in sorted(variants, key=lambda x: x.pos):
            fh.write(f"{chrom}\t{v.pos}\t.\t{v.ref}\t{v.alt}\t.\t.\t{_vcf_info(v)}\n")


DIFFERENCES_SUFFIX = "differences.tsv"
_DIFF_COLUMNS = ("ref_pos", "plasmid_pos", "kind", "ref", "alt", "context", "likely_artifact",
                 "feature", "frame", "strand", "removes")


def _aid_fields(v: Variant, assembly: str, reference: str) -> dict:
    """Primers either side of *v* and a digest that tells it from the design (confirm), as
    the table's columns; empty when there is no sequence or position."""
    from .. import confirm
    if not assembly or v.plasmid_pos is None:
        return confirm.table_fields(None)
    # the changed bases without the VCF anchor; confirm takes them on either strand
    ref, alt = (v.ref, v.alt) if v.kind == "SNP" else (v.ref[1:], v.alt[1:])
    try:
        aid = confirm.aids(assembly, v.plasmid_pos, ref, alt, v.kind, design=reference or None)
    except Exception as exc:          # the aids inform; never lose the differences to them
        log.warning("primers and digest not worked out at %s: %s", v.plasmid_pos, exc)
        aid = None
    return confirm.table_fields(aid)


def _write_differences(path: Path, variants: list[Variant], assembly: str = "",
                       reference: str = "") -> None:
    """One row per difference, in the delivered plasmid's terms, for QC and the report; with
    the *assembly* (and its *reference*), primers either side and a digest (confirm)."""
    from ..confirm import MAX_DIFFERENCES, TABLE_COLUMNS
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_DIFF_COLUMNS + TABLE_COLUMNS) + "\n")
        for j, v in enumerate(sorted(variants, key=lambda x: x.pos)):
            # the first MAX_DIFFERENCES: a clone further from its design is another plasmid
            aid = _aid_fields(v, assembly if j < MAX_DIFFERENCES else "", reference)
            fh.write("\t".join(str(x).replace("\t", " ") for x in (
                v.pos, "" if v.plasmid_pos is None else v.plasmid_pos, v.kind, v.ref, v.alt,
                v.context, "yes" if v.likely_artifact else "no", v.feature,
                v.frame_consequence or "", v.strand, v.removes,
                *(aid[k] for k in TABLE_COLUMNS))) + "\n")


def load_features(annotate_dir: Path | None, barcode: str) -> list[tuple]:
    """pLannotate's features for *barcode* as (name, type, start, end, strand, partial),
    1-based inclusive on the delivered plasmid; *partial* is (bp found, bp in the whole
    feature) for a fragment hit, else None. Empty when annotation did not run or finish."""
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
            partial = None
            if (r.get("fragment") or "").strip().lower() == "true":
                try:
                    partial = (int(float(r["length of found feature"])),
                               int(float(r["full length of feature in db"])))
                except (KeyError, TypeError, ValueError):
                    partial = (end - start + 1, 0)
            out.append((r.get("Feature") or r.get("sseqid") or "", r.get("Type") or "",
                        start, end, strand, partial))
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
    alias: str | None = None,
    reference_requested: bool = False,
    inserts=(),
    progress: "BarcodeProgress | None" = None,
    design_annotator=None,
) -> VariantResult:
    """Compare one barcode's plasmid with its reference. *design_annotator*
    (design_features.DesignAnnotator) gives the reference's own features: lifted onto the
    plasmid, they come first in naming where a change falls, and they name what a long
    deletion removes."""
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
        ref_name, reference = load_reference_record(reference_path, barcode, alias)
    except (ReferenceError, OSError) as exc:
        log.warning("%s: reference not usable: %s", barcode, exc)
        return no_call(REFERENCE_UNUSABLE)
    insert = ref_name in set(inserts or ())
    design_feats = []
    if design_annotator is not None:
        try:
            from ..design_features import lift
            design_feats = design_annotator(ref_name, reference) or []
            features = lift(design_feats, reference, assembly) + list(features or ())
        except Exception as exc:          # the design is still compared without them
            log.warning("%s: the design's features weren't used: %s", barcode, exc)
            design_feats = []
    cmp = compare(assembly, reference, min_coverage=min_coverage, features=features,
                  insert=insert, design_features=design_feats)
    if design_annotator is not None:
        from ..design_features import save_used
        try:
            save_used(Path(out_path).parent, barcode, design_feats)
        except OSError as exc:
            log.warning("%s: the design's features weren't kept: %s", barcode, exc)
    variants, identity, status = cmp.variants, cmp.identity, cmp.status

    vcf: Path | None = None
    if status in ("ok", "identical", "low_coverage", "partial", "region"):
        _write_vcf(out_path, barcode, reference, variants)
        _write_differences(out_path.with_name(f"{barcode}.{DIFFERENCES_SUFFIX}"), variants,
                           assembly, reference)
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
        ref_name=ref_name, plasmid_span=cmp.plasmid_span,
        insert=(insert and checks_region(len(reference), len(assembly), True))
               or cmp.status == "region",
    )


def _variant_worker(task) -> VariantResult:
    (barcode, assembly_path, reference_path, out_path, min_coverage,
     alias, requested, features, inserts, annotator) = task
    return variant_barcode(
        barcode, assembly_path, reference_path, out_path, features=features,
        min_coverage=min_coverage, alias=alias, reference_requested=requested,
        inserts=inserts, progress=None, design_annotator=annotator,
    )


def write_summary(path: Path, results: list[VariantResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tref_len\tasm_len\tn_snp\tn_ins\tn_del\ttotal\t"
                 "likely_artifact\tidentity_pct\tstatus\tref_covered_pct\t"
                 "plasmid_covered_pct\tref_name\tinsert\tplasmid_span\n")
        for r in results:
            ref_len = "" if r.ref_len is None else str(r.ref_len)
            asm_len = "" if r.asm_len is None else str(r.asm_len)
            span = f"{r.plasmid_span[0]}-{r.plasmid_span[1]}" if r.plasmid_span else ""
            # a name is the first word of a header, so it holds no tab; keep the row whole
            name = (r.ref_name or "").replace("\t", " ").replace("\n", " ")
            fh.write(
                f"{r.barcode}\t{ref_len}\t{asm_len}\t{r.n_snp}\t{r.n_ins}\t{r.n_del}\t"
                f"{r.total}\t{r.n_likely_artifact}\t{r.identity * 100:.3f}\t{r.status}\t"
                f"{'' if r.ref_covered is None else f'{r.ref_covered * 100:.1f}'}\t"
                f"{'' if r.plasmid_covered is None else f'{r.plasmid_covered * 100:.1f}'}\t"
                f"{name}\t{'yes' if r.insert else 'no'}\t{span}\n"
            )


def run(
    input_dir: Path,
    output_dir: Path,
    references: Path | None = None,
    *,
    processes: int = 1,
    min_coverage: float = 0.5,
    aliases: dict[str, str] | None = None,
    annotate_dir: Path | None = None,
    inserts=(),
    match: str = "name",
    progress: "BarcodeProgress | None" = None,
    design_annotator=None,
) -> list[VariantResult]:
    """Call variants for every FASTA in *input_dir* against a matching reference.

    *aliases* maps a barcode to its sample-sheet alias, for alias-named references;
    *inserts* names the references to check as inserts (a region of the plasmid); *match*
    "closest" takes, for each sequence, the reference it differs from least.
    *design_annotator* gives each reference's own features (see variant_barcode).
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

    output_dir.mkdir(parents=True, exist_ok=True)

    def reference_for(fasta: Path) -> Path | None:
        if match == "closest" and references is not None:
            from ..reference_match import resolve
            picked = resolve(references, fasta.stem, _longest_seq(fasta) or "",
                             output_dir / "reference_match", mode="closest",
                             alias=aliases.get(fasta.stem), inserts=inserts)
            if picked is not None:
                return picked
        return find_reference(references, fasta.stem, aliases.get(fasta.stem))

    tasks = [
        (fasta.stem, fasta, reference_for(fasta),
         output_dir / f"{fasta.stem}.vcf", min_coverage,
         aliases.get(fasta.stem), references is not None,
         load_features(annotate_dir, fasta.stem), tuple(inserts or ()), design_annotator)
        for fasta in fastas
    ]

    results: list[VariantResult] = []
    if processes == 1:
        for (bc, fasta, ref, out_path, min_cov, alias, requested, feats, ins, ann) in tasks:
            results.append(
                variant_barcode(bc, fasta, ref, out_path, features=feats, min_coverage=min_cov,
                                alias=alias, reference_requested=requested, inserts=ins,
                                progress=progress, design_annotator=ann)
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

"""Mixed-clone / heterogeneity verdict (Feature 04).

A prep with two plasmid species is otherwise averaged into one confident-but-wrong consensus -
a silent, retraction-grade failure. We already align every read to the recovered sequence
(refine/support); here we reuse that to ask: is the minority disagreement *coordinated*?

The distinguisher is **co-segregation**. Random basecall error scatters - each read disagrees
with the consensus at a few *different* positions. A genuine second species concentrates - the
SAME reads carry an alternate base across MANY positions (its species-specific SNPs). So:

  1. find VARIABLE positions: a consistent alternate base held by a substantial minority
     (~20-50%) of >= ``min_depth`` reads;
  2. phase reads across those positions: a read that carries the alternate at >= ``coseg``
     of the variable positions it covers is a "minority-haplotype" read;
  3. call **mixed** only when there are >= ``min_variable`` such positions AND the minority
     haplotype is >= ``min_fraction`` of phased reads (i.e. purity < 1 - min_fraction).

Random error can't produce reads that carry ~all the alternates, so clean clones stay
homogeneous. ``classify`` is pure (no mappy) and unit-tested; ``analyze_barcode`` does the one
alignment pass. Read-length multimodality (predict.find_candidate_peaks) is an independent
corroborating signal, recorded but not required.

Phasing only sees reads that align to the consensus, so a second plasmid that differs from it
by more than a few SNPs (a different insert on the same backbone: barcode11 and barcode17 in
the benchmark) is invisible to it. The same pass therefore also places EVERY informative read
(>= ``informative_frac`` of the plasmid length) on the delivered sequence: reads it explains
end to end count for it, reads it mostly does not explain are foreign, and foreign reads that
overlap each other are a second molecule at plasmid depth. Host DNA from a genome thousands of
times larger almost never overlaps itself, so it drops out. ``second_species_share`` =
coherent foreign / (explained + coherent foreign); QC fails a sample above 10%.

A second plasmid under ``informative_frac`` of the delivered one's length was missed that way:
its whole reads are too short to be informative, so a 2.7 kb plasmid in 30% of the molecules of
a 12.2 kb one came out as a single plasmid. Reads that barely align to the plasmid, shorter than
that and at least ``coherent_overlap`` long, go through the same overlap test, less those that
map to E. coli (a heavy host contamination's sampled reads can start to overlap), and the ones
that overlap count as foreign too.
"""

from __future__ import annotations

import logging
from collections import Counter
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from .. import crosscheck
from . import coseg
from ..config import HET_MIN_SITES
from ..fastq import find_barcode_files, hash_ordered_reads, iter_records

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "heterogeneity_summary.tsv"
# E. coli K-12 MG1655 (NCBI RefSeq NC_000913.3): how much of the non-plasmid DNA is the host
ECOLI_FASTA = Path(__file__).resolve().parents[1] / "data" / "ecoli_k12_mg1655.fasta.gz"
_BASES = "ACGT"


@dataclass(frozen=True)
class HetParams:
    min_depth: int = 5           # a variable position needs at least this many reads
    minor_lo: float = 0.20       # candidate second-species SNP: alt fraction in [lo, hi]
    minor_hi: float = 0.50
    # ... and on EACH strand with min_depth reads, at least this share: a strand-linked miscall
    # at methylated motifs (one strand wrong about half the time, the other right) pools into
    # the band and co-segregates by strand, which read as a second clone.
    min_strand_frac: float = 0.10
    min_variable: int = 3        # need this many co-segregating positions to call mixed
    min_covered: int = HET_MIN_SITES   # a read must cover this many variable positions to be phased
    coseg: float = 0.80          # a minority-haplotype read carries alt at >= this fraction of them
    min_fraction: float = 0.10   # the minority haplotype must be at least this share of reads
    min_minority_reads: int = 2  # >=2 reads must co-segregate: a single noisy read is not a clone
    max_coverage: float = 300.0  # cap the alignment pass (0 = no cap); detection needs few reads
    # the exact co-segregation test (steps/coseg.py): a flagged sample WARNs (1.2 #8)
    coseg_test: bool = True
    # second-species share (see the module docstring)
    informative_frac: float = 0.3    # a read >= this x the plasmid length is informative
    explained_span: float = 0.9      # explained: >= this x min(read, plasmid) aligns ...
    explained_identity: float = 0.8  # ... at >= this identity
    foreign_max_span: float = 0.5    # foreign: < this x the read aligns to the plasmid at all
    coherent_partners: int = 3       # a foreign read overlapped by >= this many other foreign
    coherent_overlap: int = 1000     # reads, by >= this many bp, is part of a second molecule
    foreign_sample: int = 200        # foreign reads kept for the overlap test (bounds its cost)
    small_sample: int = 200          # the same for shorter non-plasmid reads (a smaller plasmid)
    # unexplained plasmid-length reads kept for the run-level source check (crosscheck.py)
    unexplained_sample: int = 300
    # the non-plasmid share split into E. coli and other DNA: a sample of the non-plasmid reads
    # mapped to this genome (None: no split)
    ecoli_fasta: str | None = str(ECOLI_FASTA)
    nonplasmid_sample: int = 500
    # read-alignment gate (shared spirit with refine/support)
    min_mapq: int = 0
    min_identity: float = 0.90
    min_read_frac: float = 0.80


@dataclass
class HetResult:
    barcode: str
    verdict: str = "homogeneous"     # homogeneous | mixed | undetermined
    minority_fraction: float = 0.0   # estimated share of the minority species (0..0.5)
    purity: float = 1.0              # 1 - minority_fraction
    n_variable: int = 0              # co-segregating variable positions found
    reads_phased: int = 0
    n_peaks: int = 1                 # read-length histogram peaks (independent corroboration)
    status: str = "ok"               # ok | no_seq | no_reads
    second_species_share: float = 0.0    # plasmid reads from a molecule this one doesn't explain
    reads_informative: int = 0           # reads >= informative_frac x the plasmid length
    reads_explained: int = 0             # of those, explained end to end by the sequence
    foreign_coherent: int = 0            # foreign reads (in the sample) overlapping other foreign reads
    reads_seen: int = 0                  # every read the pass looked at (any length)
    reads_nonplasmid: int = 0            # of those, reads that barely align to this plasmid at all
    reads_ecoli: int | None = None       # of those, E. coli (estimated from a sample; None: no split)
    reads_small_foreign: int = 0         # reads of a smaller second molecule (estimated; in the share)
    # the exact co-segregation test (1.2 #8): a flagged sample WARNs as a possible minority clone
    coseg_p: float | None = None
    coseg_fraction: float | None = None
    coseg_sites: int | None = None
    coseg_flagged: bool | None = None
    coseg_positions: list = field(default_factory=list)   # 1-based, the sites that move together

    @property
    def label(self) -> str:
        if self.verdict != "mixed":
            return "homogeneous"
        maj = 1.0 - self.minority_fraction
        return f"mixed (~{maj * 100:.0f}% : {self.minority_fraction * 100:.0f}%)"


def find_variable_positions(counts, consensus: str, p: HetParams, strand_counts=None):
    """Positions where a consistent alternate base is held by a ``minor_lo``..``minor_hi``
    minority of >= ``min_depth`` reads. With *strand_counts* (per position, ``[forward,
    reverse]`` base counts) the alternate must also reach ``min_strand_frac`` on each strand
    that has ``min_depth`` reads (a strand below that abstains). Returns ``[(pos, alt_base)]``."""
    out = []
    for pos, c in enumerate(counts):
        depth = sum(c.values())
        if depth < p.min_depth:
            continue
        cons = consensus[pos] if pos < len(consensus) else None
        alts = [(b, n) for b, n in c.items() if b != cons and b in _BASES]
        if not alts:
            continue
        alt_base, alt_n = max(alts, key=lambda x: x[1])
        frac = alt_n / depth
        if not p.minor_lo <= frac <= p.minor_hi:
            continue
        if strand_counts is not None:
            judged = [sc for sc in strand_counts[pos] if sum(sc.values()) >= p.min_depth]
            if any(sc[alt_base] / sum(sc.values()) < p.min_strand_frac for sc in judged):
                continue                  # one strand doesn't carry it: a strand artefact
        out.append((pos, alt_base))
    return out


def _phase(variable, reads, p: HetParams, L: int | None = None):
    """Fraction of phased reads that belong to the MINORITY haplotype (carry the alternate at
    >= ``coseg`` of the variable positions they cover). Returns ``(minority_fraction,
    reads_phased)``. Only reads covering >= ``min_covered`` variable positions are phased.
    With *L* (the circle's length) a read's span may run past L, across the origin."""
    vmap = {pos: alt for pos, alt in variable}
    vpos = list(vmap)
    minority = phased = 0
    for r_st, r_en, mm in reads:
        covered = [pos for pos in vpos
                   if r_st <= pos < r_en or (L is not None and r_st <= pos + L < r_en)]
        if len(covered) < p.min_covered:
            continue
        phased += 1
        alt_hits = sum(1 for pos in covered if mm.get(pos) == vmap[pos])
        if alt_hits / len(covered) >= p.coseg:
            minority += 1
    if phased == 0:
        return 0.0, 0
    return minority / phased, phased


def classify(barcode: str, consensus: str, counts, reads, p: HetParams,
             n_peaks: int = 1, strand_counts=None) -> HetResult:
    """Pure heterogeneity verdict from the per-position base counts + per-read mismatch data.

    ``counts``: list of ``{base: n}`` per consensus position. ``reads``: list of
    ``(r_st, r_en, {pos: alt_base})`` - each read's aligned span and the positions where it
    differs from the consensus. No mappy: unit-testable directly."""
    if not reads:
        # Zero aligned reads: we could not assess this prep at all. Report 'undetermined'
        # explicitly rather than defaulting to a clean 'homogeneous' verdict - a silent
        # false-clean that would pass an unvalidated barcode off as a single clone.
        return HetResult(barcode, verdict="undetermined", n_peaks=n_peaks, status="no_reads")
    variable = find_variable_positions(counts, consensus, p, strand_counts)
    res = HetResult(barcode, n_variable=len(variable), n_peaks=n_peaks)
    if len(variable) < p.min_variable:
        return res                                   # too few coordinated positions -> clean
    frac, phased = _phase(variable, reads, p, L=len(consensus))
    res.reads_phased = phased
    res.minority_fraction = round(frac, 3)
    res.purity = round(1.0 - frac, 3)
    # Require the minority haplotype to carry >= min_minority_reads: at low local depth a
    # single noisy read (its error-riddled tail hitting a few positions) otherwise reaches
    # min_fraction (1/5 = 0.20) and manufactures a false "mixed clone" call.
    minority_reads = round(frac * phased)
    if phased and frac >= p.min_fraction and minority_reads >= p.min_minority_reads:
        res.verdict = "mixed"
    return res


def _load_single_fasta(path: Path) -> str:
    seq = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


_KMER = 15
_KMER_SAMPLE = 8              # keep ~1 in 8 k-mers, chosen by content so reads agree on them
_COMP = str.maketrans("ACGT", "TGCA")
# byte -> base code (A0 C1 G2 T3), 255 for any other letter
_CODE = np.full(256, 255, dtype=np.uint8)
for _i, _ch in enumerate("ACGT"):
    _CODE[ord(_ch)] = _i


def _sampled_kmers(seq: str) -> set:
    """A deterministic, content-based sample of *seq*'s canonical 15-mers (both strands
    counted as one), so two reads from the same stretch of a molecule keep the same k-mers.
    crc32 rather than hash(): Python randomises str hashing per process."""
    import zlib

    rc = seq.translate(_COMP)[::-1]
    n = len(seq)
    out = set()
    for i in range(n - _KMER + 1):
        fwd = seq[i:i + _KMER]
        rev = rc[n - i - _KMER:n - i]
        kmer = fwd if fwd <= rev else rev
        b = kmer.encode()
        if zlib.crc32(b) % _KMER_SAMPLE == 0:
            out.add(b)
    return out


def _canonical_codes(seq: str):
    """Every canonical 15-mer of *seq* as a 30-bit integer (A0 C1 G2 T3, first base highest),
    or None when *seq* holds anything but A/C/G/T. For such k-mers the integers sort as the
    strings do, so the smaller of a k-mer's and its reverse complement's code is the canonical
    one :func:`_sampled_kmers` takes."""
    n = len(seq)
    if n < _KMER:
        return np.empty(0, dtype=np.int64)
    c = _CODE[np.frombuffer(seq.encode("latin-1", "replace"), dtype=np.uint8)]
    if (c > 3).any():
        return None
    c = c.astype(np.int64)
    w = n - _KMER + 1
    fwd = np.zeros(w, dtype=np.int64)
    rev = np.zeros(w, dtype=np.int64)
    for i in range(_KMER):
        s = c[i:i + w]
        fwd = (fwd << 2) | s                      # base i of the k-mer, most significant first
        rev |= (3 - s) << (2 * i)                 # its complement, at the mirrored place
    return np.minimum(fwd, rev)


@lru_cache(maxsize=1)
def _crc_tables():
    """zlib.crc32 is affine on messages of one length: crc(m) = crc(0) ^ XOR of each byte's
    own term. These are crc(0)'s and every (place, base) term's low 3 bits, which are all a
    k-mer's ``crc32 % _KMER_SAMPLE`` needs."""
    import zlib

    zero = bytes(_KMER)
    crc0 = zlib.crc32(zero)
    table = np.zeros((_KMER, 4), dtype=np.int64)
    for i in range(_KMER):
        for b, ch in enumerate(_BASES):
            m = bytearray(zero)
            m[i] = ord(ch)
            table[i, b] = (zlib.crc32(bytes(m)) ^ crc0) % _KMER_SAMPLE
    return crc0 % _KMER_SAMPLE, table


def _code_of(kmer: bytes) -> int:
    code = 0
    for ch in kmer:
        code = (code << 2) | _BASES.index(chr(ch))
    return code


def _sampled_ids(seq: str, other: dict) -> "np.ndarray":
    """:func:`_sampled_kmers` of *seq* as sorted unique integers, the k-mer's code: the same
    k-mers (crc32 % 8 == 0 on the canonical k-mer's ASCII), counted in numpy. A read with any
    other letter is sampled by :func:`_sampled_kmers` itself; a k-mer holding such a letter
    gets an id of its own from *other* (above every code), so no two k-mers share an id."""
    codes = _canonical_codes(seq)
    if codes is None:
        ids = []
        for kmer in _sampled_kmers(seq):
            if all(ch in b"ACGT" for ch in kmer):
                ids.append(_code_of(kmer))
            else:
                ids.append(other.setdefault(kmer, (1 << (2 * _KMER)) + len(other)))
        return np.unique(np.array(ids, dtype=np.int64))
    crc0, table = _crc_tables()
    h = np.full(len(codes), crc0, dtype=np.int64)
    for i in range(_KMER):
        h ^= table[i][(codes >> (2 * (_KMER - 1 - i))) & 3]
    return np.unique(codes[h == 0])


def _shared_counts(ids: list) -> "np.ndarray":
    """``shared[i, j]``: how many k-mers reads i and j (i != j) have in common, from each
    read's unique k-mer ids; the diagonal is 0. The k-mers held by two reads or more make a
    0/1 table (k-mer x read); read i's row of counts is the sum of its k-mers' rows."""
    n = len(ids)
    shared = np.zeros((n, n), dtype=np.int64)
    lens = [len(a) for a in ids]
    if not n or not sum(lens):
        return shared
    reads = np.repeat(np.arange(n, dtype=np.int64), lens)      # sorted: read 0's, read 1's ...
    _, kmer, held = np.unique(np.concatenate(ids), return_inverse=True, return_counts=True)
    keep = held[kmer] >= 2                        # a k-mer in one read pairs it with none
    reads, kmer = reads[keep], kmer[keep]
    if not len(kmer):
        return shared
    _, kmer = np.unique(kmer, return_inverse=True)            # numbered 0 .. k-1
    table = np.zeros((int(kmer.max()) + 1, n), dtype=np.uint8)
    table[kmer, reads] = 1
    bounds = np.searchsorted(reads, np.arange(n + 1))
    for i in range(n):
        rows = kmer[bounds[i]:bounds[i + 1]]
        if len(rows):
            shared[i] = table[rows].sum(axis=0, dtype=np.int64)
    np.fill_diagonal(shared, 0)
    return shared


def _coherent_count(foreign: list[str], p: HetParams) -> int:
    """How many of the *foreign* reads are overlapped by >= ``coherent_partners`` other foreign
    reads, each sharing enough sampled k-mers for ~``coherent_overlap`` bp of overlap: reads of
    one molecule sequenced many times over. A k-mer count rather than an alignment: only
    whether reads overlap matters, and aligning every pair of a real second plasmid's reads
    took 40 s on barcode17. The k-mers are sampled and the pairs counted in numpy (the same
    numbers as a Python loop over each read's k-mers, about 20 times faster)."""
    if len(foreign) <= p.coherent_partners:
        return 0
    # ~1 kb of overlap between two reads with ~1-2% error each shares ~60-90 sampled
    # 15-mers; unrelated sequences share essentially none.
    need = max(10, p.coherent_overlap // 32)
    other: dict = {}
    shared = _shared_counts([_sampled_ids(s, other) for s in foreign])
    return int(((shared >= need).sum(axis=1) >= p.coherent_partners).sum())


class HetPass:
    """The mixed-clone check's walk over the reads, one read at a time: :meth:`feed` takes
    each read in hash order with its hits on the DOUBLED consensus (``aligner.map`` of the
    upper-cased read; one map call, both strands) until it returns True, the check's depth
    cap reached. The support pileup walks the same reads in the same order against the same
    doubled sequence, so it maps each read once for both (support.pileup_barcode's
    ``passes``); :func:`_pileup` walks them on its own."""

    cs = False                  # the check reads no cs tag
    finished = False            # set by the walk once the pass has had all its reads

    def __init__(self, consensus: str, p: HetParams):
        self.consensus, self.p = consensus, p
        L = self.L = len(consensus)
        self.counts = [Counter() for _ in range(L)]
        self.strand_counts = [[Counter(), Counter()] for _ in range(L)]
        self.reads: list = []
        self.strands: list = []      # each pileup read's strand (0 forward, 1 reverse), for coseg
        self.explained = self.informative = self.foreign_seen = 0
        self.seen = self.nonplasmid = 0
        self.foreign: list[str] = []
        self.unexplained: list[str] = []
        self.nonplasmid_reads: list[str] = []
        self.small: list[str] = []
        self.small_seen = 0
        self.covered_bp = 0
        self.cap_bp = p.max_coverage * L if (p.max_coverage and p.max_coverage > 0) else None
        self.done = False

    def feed(self, q0: str, hits: list) -> bool:
        """Count one read; True once the check has all the reads it takes."""
        from ._align import pick_best

        p, L, consensus = self.p, self.L, self.consensus
        counts, strand_counts = self.counts, self.strand_counts
        qlen = len(q0) or 1
        self.seen += 1
        # a read of any length that barely aligns to the plasmid is not this plasmid
        if max((h.q_en - h.q_st for h in hits), default=0) < p.foreign_max_span * qlen:
            self.nonplasmid += 1
            if len(self.nonplasmid_reads) < p.nonplasmid_sample:
                self.nonplasmid_reads.append(q0)
            # too short to be informative, long enough for the overlap test: a smaller plasmid?
            if p.coherent_overlap <= qlen < p.informative_frac * L:
                self.small_seen += 1
                if len(self.small) < p.small_sample:
                    self.small.append(q0)

        if qlen >= p.informative_frac * L:
            self.informative += 1
            longest = max(hits, key=lambda h: h.q_en - h.q_st, default=None)
            span = (longest.q_en - longest.q_st) if longest is not None else 0
            if (longest is not None and span >= p.explained_span * min(qlen, L)
                    and longest.mlen / max(1, longest.blen) >= p.explained_identity):
                self.explained += 1
            else:
                if len(self.unexplained) < p.unexplained_sample:
                    self.unexplained.append(q0)
                if span < p.foreign_max_span * qlen:
                    self.foreign_seen += 1
                    if len(self.foreign) < p.foreign_sample:
                        self.foreign.append(q0)

        # a reverse hit returns the reverse-complemented query so its bases are walked in the
        # aligned orientation.
        picked = pick_best(hits, q0, qlen, min_mapq=p.min_mapq,
                           min_identity=p.min_identity, min_read_frac=p.min_read_frac)
        if picked is not None:
            best, q, r, qi = picked
            si = 0 if best.strand == 1 else 1
            mm: dict = {}
            r_start = r
            span_cap = min(sum(ln for ln, op in best.cigar if op in (0, 2, 3)), L)
            for length, op in best.cigar:
                if (r - r_start) >= span_cap:
                    break                        # one pass over the circle: drop a dimer's repeat
                if op == 0:                              # M
                    for i in range(min(length, span_cap - (r - r_start))):
                        pos = (r + i) % L
                        b = q[qi + i]
                        if b in _BASES:
                            counts[pos][b] += 1
                            strand_counts[pos][si][b] += 1
                            if b != consensus[pos]:
                                mm[pos] = b
                    r += length
                    qi += length
                elif op == 1:                            # I
                    qi += length
                elif op in (2, 3):                       # D/N
                    r += length
            st = r_start % L
            self.reads.append((st, st + min(r - r_start, L), mm))
            self.strands.append(si)
            self.covered_bp += best.q_en - best.q_st
        if self.cap_bp is not None and self.covered_bp >= self.cap_bp:
            self.done = True
        return self.done

    def result(self) -> tuple:
        """What :func:`_pileup` returns."""
        return (self.counts, self.reads, self.explained, self.informative, self.foreign,
                self.foreign_seen, self.strand_counts, self.seen, self.nonplasmid,
                self.unexplained, self.nonplasmid_reads, self.small, self.small_seen,
                self.strands)


def _pileup(consensus: str, reads_path: Path, p: HetParams):
    """One alignment pass over the reads against the DOUBLED consensus, so reads running across
    the origin keep their depth there. Returns ``(counts, reads, explained, informative,
    foreign_sample, foreign_seen)``: per-position base counts and per-read mismatch sets for
    phasing (each read capped at one pass of the circle), and the counts behind the
    second-species share, and the unexplained plasmid-length reads kept for the run-level
    source check."""
    import mappy  # lazy - worker env only

    L = len(consensus)
    aligner = mappy.Aligner(seq=consensus + consensus, preset="map-ont")
    if not aligner:
        return [], [], 0, 0, [], 0, [], 0, 0, [], [], [], 0, []
    buf = mappy.ThreadBuffer()
    walk = HetPass(consensus, p)
    # reads met in hash order, so the same reads in any file order give the same answer,
    # first-N samples included (FBC24981 barcode68's WARN came and went with the file order;
    # FBC27737 barcode26's second-plasmid share was 6-58%). The pass stops on the plasmid
    # bases aligned, not a share of all the bases: half the bases from host DNA gave it half
    # the plasmid depth.
    for rec in hash_ordered_reads(reads_path, L, p.max_coverage):
        q0 = rec.seq.upper()
        if walk.feed(q0, list(aligner.map(q0, buf=buf))):
            break
    return walk.result()


@lru_cache(maxsize=2)
def _genome_aligner(path: str):
    import mappy  # lazy - worker env only
    aligner = mappy.Aligner(path, preset="map-ont")
    return aligner if aligner else None


def _ecoli_flags(sample: list[str], p: HetParams) -> list[bool] | None:
    """Per read of *sample*: does it map to ``p.ecoli_fasta`` (most of the read aligned at >=
    80% identity)? None without a genome."""
    if not p.ecoli_fasta or not Path(p.ecoli_fasta).is_file():
        return None
    if not sample:
        return []
    import mappy  # lazy - worker env only
    aligner = _genome_aligner(p.ecoli_fasta)
    if aligner is None:
        return None
    buf = mappy.ThreadBuffer()
    return [any((h.q_en - h.q_st) >= p.foreign_max_span * len(q) and h.mlen >= 0.8 * h.blen
                for h in aligner.map(q, buf=buf)) for q in sample]


def _ecoli_reads(sample: list[str], total: int, p: HetParams) -> int | None:
    """How many of the *total* non-plasmid reads are E. coli, from *sample* of them mapped to
    ``p.ecoli_fasta``. None without a genome."""
    flags = _ecoli_flags(sample, p)
    if flags is None:
        return None
    return round(sum(flags) / len(flags) * total) if flags else 0


def analyze_barcode(barcode: str, final_fasta: Path, reads_path: Path, out_dir: Path,
                    p: HetParams | None = None, n_peaks: int = 1,
                    walked: "HetPass | None" = None) -> HetResult:
    """One alignment pass over the reads vs the FINAL consensus (doubled, so reads across the
    origin count there): build per-position base counts + per-read mismatch sets and classify,
    then measure the share of plasmid reads that come from a molecule this sequence does not
    explain (see the module docstring). *walked* is that pass already made, alongside the
    support pileup's (:class:`HetPass`); it is used when it was made on this sequence with
    these settings."""
    p = p or HetParams()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    consensus = _load_single_fasta(Path(final_fasta))
    L = len(consensus)
    if L == 0:
        return HetResult(barcode, status="no_seq")

    if (walked is not None and walked.finished and walked.consensus == consensus
            and walked.p == p):
        pileup = walked.result()
    else:
        pileup = _pileup(consensus, Path(reads_path), p)
    (counts, reads, explained, informative, foreign, foreign_seen, strand_counts,
     seen, nonplasmid, unexplained, nonplasmid_reads, small, small_seen, strands) = pileup
    crosscheck.write_sample(out_dir, barcode, unexplained,
                            unexplained=informative - explained, informative=informative)
    res = classify(barcode, consensus, counts, reads, p, n_peaks=n_peaks,
                   strand_counts=strand_counts)
    if p.coseg_test and reads:
        cs = coseg.coseg_check(consensus, reads, strands)
        if cs.status == "ok":
            res.coseg_p, res.coseg_fraction = cs.p_value, cs.fraction
            res.coseg_sites, res.coseg_flagged = len(cs.sites), cs.flagged
            res.coseg_positions = sorted(pos + 1 for pos in cs.sites)
    coherent = _coherent_count(foreign, p)
    # the overlap test ran on a bounded sample of the foreign reads: scale it to all of them
    coherent_est = coherent / len(foreign) * foreign_seen if foreign else 0.0
    res.reads_informative = informative
    res.reads_explained = explained
    res.foreign_coherent = coherent
    res.reads_seen, res.reads_nonplasmid = seen, nonplasmid
    res.reads_ecoli = _ecoli_reads(nonplasmid_reads, nonplasmid, p)
    # a smaller second plasmid: the short non-plasmid reads that overlap each other, less E. coli
    flags = _ecoli_flags(small, p) or [False] * len(small)
    small_coherent = _coherent_count([q for q, e in zip(small, flags) if not e], p)
    small_est = small_coherent / len(small) * small_seen if small else 0.0
    res.reads_small_foreign = round(small_est)
    foreign_est = coherent_est + small_est
    res.second_species_share = (round(foreign_est / (explained + foreign_est), 4)
                                if (explained + foreign_est) else 0.0)
    return res


def _blank(v) -> str:
    return "" if v is None else str(v)


def write_summary(path: Path, results: list[HetResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tverdict\tminority_fraction\tpurity\tn_variable\treads_phased\t"
                 "n_peaks\tstatus\tsecond_species_share\treads_informative\treads_explained\t"
                 "foreign_coherent\treads_seen\treads_nonplasmid\treads_ecoli\t"
                 "reads_small_foreign\tcoseg_p\tcoseg_fraction\t"
                 "coseg_sites\tcoseg_flagged\tcoseg_positions\n")
        for r in results:
            fh.write(f"{r.barcode}\t{r.verdict}\t{r.minority_fraction}\t{r.purity}\t"
                     f"{r.n_variable}\t{r.reads_phased}\t{r.n_peaks}\t{r.status}\t"
                     f"{r.second_species_share}\t{r.reads_informative}\t{r.reads_explained}\t"
                     f"{r.foreign_coherent}\t{r.reads_seen}\t{r.reads_nonplasmid}\t"
                     f"{'' if r.reads_ecoli is None else r.reads_ecoli}\t"
                     f"{r.reads_small_foreign}\t"
                     f"{_blank(r.coseg_p)}\t{_blank(r.coseg_fraction)}\t{_blank(r.coseg_sites)}\t"
                     f"{'' if r.coseg_flagged is None else ('yes' if r.coseg_flagged else 'no')}\t"
                     f"{','.join(str(x) for x in r.coseg_positions)}\n")


def run(final_dir: Path, reads_dir: Path, output_dir: Path, *, params: HetParams | None = None,
        peaks_by_bc: dict[str, int] | None = None,
        walked: "dict[str, HetPass] | None" = None) -> list[HetResult]:
    """Heterogeneity verdict for every final FASTA in *final_dir* against *reads_dir*.
    *walked* holds, by barcode, passes the support pileup has already made (see HetPass)."""
    final_dir, reads_dir, output_dir = Path(final_dir), Path(reads_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    reads_by_bc = dict(find_barcode_files(reads_dir))
    peaks_by_bc = peaks_by_bc or {}

    results: list[HetResult] = []
    for fa in sorted(final_dir.glob("*.fasta")):
        bc = fa.stem
        reads = reads_by_bc.get(bc)
        if reads is None:
            results.append(HetResult(bc, verdict="undetermined", status="no_reads"))
            continue
        results.append(analyze_barcode(bc, fa, reads, output_dir, params,
                                       n_peaks=peaks_by_bc.get(bc, 1),
                                       walked=(walked or {}).get(bc)))
    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results

"""Per-barcode QC verdict — the analysis output that feeds the client report.

Aggregates the pipeline's per-stage summaries into one PASS / WARN / FAIL verdict
per sample, with the reasons spelled out. Uses EPI2ME's acceptance thresholds
(expected_identity 99, expected_coverage 95) when a reference comparison exists
(the ``variants`` stage), and intrinsic checks otherwise (assembled? circular?
size vs the operator's approx_size? adequate depth?).

Reads the stage summaries already on disk, so it runs in a blink and needs no
re-computation:

  04_predict/predicted_sizes.tsv   05_subsample/subsample_summary.tsv
  08_reconcile/reconcile_summary.tsv   09_polish/polish_summary.tsv
  11_annotate/annotation_summary.tsv   12_variants/variant_summary.tsv (optional)
"""

from __future__ import annotations

import json
import statistics
from dataclasses import dataclass, field
from pathlib import Path

from . import crosscheck
from .config import GPU_ERRORS, HET_MIN_SITES, HYBRID_PASS_FAILED
from .reference_support import describe_differences, summarise
from .split_sites import MOST_READS, decode_sites
from .steps import control as control_step
from .steps import second_plasmid
from .steps.assemble import MEMORY_LIMIT_FILE as _MEMORY_LIMIT_FILE
from .tsv import read_tsv

# EPI2ME wf-clone-validation acceptance threshold (params.json). The coverage side is
# enforced categorically via the variants stage's partial/low_coverage status, not a %.
EXPECTED_IDENTITY = 99.0     # percent identity to the reference
DEFAULT_MEDAKA_MODEL = "r1041_e82_400bps_bacterial_methylation"   # polish._BACTERIAL_MODEL
DEFAULT_MIN_CONSENSUS_DEPTH = 60.0   # the default target coverage (config.target_coverage)
MIN_COVERAGE_WARN = 30.0     # warn below this achieved fold-coverage
# From this share of the default floor (the target coverage) up, a sample whose only failure
# is the consensus depth, and whose sequence matches the supplied design exactly with every
# other check passed, WARNs ("LOW DEPTH, sequence likely right") instead of FAILing (1.3.1 K1,
# tuned and tested on the remade depth tiers, scripts/benchmark/README.md "Low depth").
LOW_DEPTH_WARN_FRAC = 0.25
# Read diversity: the DISTINCT coverage across all subsamples must exceed the per-
# subsample depth by at least this factor. If not, the subsamples reused the same reads
# (correlated, not independent replicates) — the per-subsample "60x" is misleading.
SUBSAMPLE_DIVERSITY_MIN = 2.0
# Read-length prediction vs expected size: the read-length peak IS the molecule the
# reads came from. If it disagrees with the operator's expected size, the expected size
# (or the sample) is wrong — flag it, rather than silently forcing the operator's size.
PREDICT_WARN = 0.15          # warn if read peak is >15% off expected
PREDICT_FAIL = 0.30          # fail if read peak is >30% off expected
MIN_CREDIBLE_PEAK = 1000     # a read peak below this is fragment noise, not a molecule
                             # (large plasmids legitimately collapse here → don't flag)
# A sample is not a single plasmid when more than this share of its plasmid reads come from a
# molecule the delivered sequence does not explain (heterogeneity.second_species_share). On
# the benchmark the two-plasmid mixtures sit at 0.30-0.55 on every flow cell and every clean
# clone at or below 0.085 (barcode26 carries a ~5-8% second plasmid of its own).
SECOND_SPECIES_FAIL = 0.10
MIN_INFORMATIVE_READS = 50   # phased reads needed to read the mixed-clone check as it stands
MIN_SPANNING_READS = 5       # whole-molecule reads that resolve near-identical copies
MIN_CALL_READS = 25          # from here a second plasmid is called when clearly above the line
# The declared size limit (1.3.1): the largest plasmid the benchmarks and the ELP set hold is
# TESTED_UP_TO_BP (p12); above UNTESTED_ABOVE_BP a sample WARNs, since every check leans on reads
# that span the whole plasmid, and those thin out as plasmids grow. 1.3.5: the line is the tested
# size itself (it was 30 kb, which left 22-30 kb untested with no warning).
TESTED_UP_TO_BP = 22_256
UNTESTED_ABOVE_BP = TESTED_UP_TO_BP


@dataclass
class QCRecord:
    barcode: str
    alias: str = ""
    expected_size: int | None = None
    assembled: bool = False
    length: int | None = None
    circular: bool = False
    # the assembler called it circular but the reads crossing its ends don't back that:
    # (reads across, mean depth) for the reason; None otherwise
    circular_unsupported: tuple[int, float] | None = None
    coverage: float | None = None          # per-subsample achieved depth (~target)
    unique_coverage: float | None = None   # distinct depth across ALL subsamples
    features: int | None = None
    read_estimate: int | None = None       # read-length peak (before any approx fallback)
    predict_source: str = ""               # "reads" | "approx_size"
    predicted_size: int | None = None      # the size used to drive assembly (predict/approx)
    agree_columns: int | None = None       # covered consensus columns (read-anchored step)
    low_agree_columns: int | None = None   # covered columns below the agreement floor
    reads_in_window: int | None = None     # full-length-window reads offered to refine
    reads_aligned: int | None = None       # of those, how many aligned to the consensus
    consensus_depth: float | None = None   # mean depth of the aligned reads over the consensus
    target_coverage: float | None = None   # the run's target coverage (subsampling)
    depth_floor: float | None = None       # the consensus-depth floor QC held it to
    size_conflict: bool = False            # reconcile's replicates matched no size anchor
    repeat_collapse_unrescued: bool = False  # replicates collapsed a long repeat, not replaced
    pipeline_error: str = ""                 # the error a barcode stopped on (_error.json)
    pipeline_error_stage: str = ""
    draw_status: str = ""                    # the pool draw: ok | low_coverage | too_small | no_size
    draw_coverage: float | None = None       # fold-coverage the reads offered the draw
    flye_memory_gb: float | None = None      # the memory cap a Flye run of this barcode ran out of
    salvaged: list = field(default_factory=list)   # [(chunk, reads kept)] from damaged read files
    annotation_failed: bool = False        # pLannotate did not complete (features unknown)
    tandem_copies: int = 1                 # k>1 = a concatemer: k copies of one unit (the true size)
    tandem_unit: int | None = None         # length of the repeated unit (the likely true size)
    duplicate_copies: int = 1              # k>1 = k near-identical copies, reads at the full length
    duplicate_unit: int | None = None
    full_span_reads: int = 0               # reads aligned end to end across the whole molecule
    uncertain_homopolymers: list = field(default_factory=list)   # UncertainRun, all of them
    # tandem repeat arrays whose copy number the reads don't back, or can't check (repeats.py)
    repeat_problems: list = field(default_factory=list)
    ref_identity: float | None = None      # from the variants stage, if run
    ref_variants: int | None = None
    ref_status: str | None = None          # variants verdict: ok|identical|partial|low_coverage|...
    ref_differences: list[str] = field(default_factory=list)   # each difference, in a sentence
    ref_described: list[dict] = field(default_factory=list)    # reference_support.describe dicts
    ref_len: int | None = None
    ref_plasmid_covered: float | None = None   # share of the plasmid the reference covers
    ref_covered: float | None = None           # share of the reference the plasmid covers
    # how the plasmid compares with its design, apart from QC (1.3.5):
    # reference_validation.validation, "" without a design
    validation: str = ""                       # MATCH|DIFFERS|PARTIAL|NO_MATCH|NOT_COMPARED
    validation_reason: str = ""                # validation_text: the label, why and any notes
    polish_failed: bool = False            # Medaka polish failed; un-polished draft delivered
    polish_model: str = ""                 # the model Medaka polished with (polish summary)
    polish_note: str = ""                  # the Medaka failure reason (for the WARN message)
    # the re-polish after rotation (10b_polish) failed, and why; the first polish, rotated,
    # is delivered
    repolish_failed: bool = False
    repolish_note: str = ""
    heterogeneous: bool = False            # two plasmid populations detected (mixed clone)
    # positions where a share of the reads carries another base (split_sites.py), as labels
    split_sites: list[str] = field(default_factory=list)
    # the same, where MOST reads carry the other base: the sequence is likely wrong there
    disagree_sites: list[str] = field(default_factory=list)
    mixed_fraction: float = 0.0            # estimated minority-species fraction (0..0.5)
    het_label: str = ""                    # e.g. "mixed (~70% : 30%)"
    second_species_share: float | None = None  # plasmid reads from another molecule (0..1)
    reads_informative: int | None = None   # plasmid-length reads that share was measured on
    # most of that share is a smaller molecule's reads (under 0.3x this plasmid's length)
    second_species_small: bool = False
    # What the reads are made of (informative only, no verdict): from the mixed-clone pass.
    reads_explained: int | None = None     # plasmid-length reads explained end to end
    reads_seen: int | None = None          # every read that pass looked at
    reads_nonplasmid: int | None = None    # reads that barely align to the plasmid at all
    reads_ecoli: int | None = None         # of those, E. coli (K-12 genome; None: no split)
    # Where the unexplained reads come from among the run's other plasmids (crosscheck.py;
    # labels only): every source, and those above the run's bleed level for the reasons.
    second_plasmid_source: str | None = None
    second_plasmid_above: str = ""
    same_plasmid_as: str | None = None     # another sample of the run delivered the same plasmid
    # what the reads the delivered sequence leaves assembled into (1.2 #42; labels only)
    second_assembly: str = ""
    # the exact co-segregation test for a minority clone (1.2 #8): a flagged sample WARNs
    coseg_p: float | None = None
    coseg_fraction: float | None = None
    coseg_sites: int | None = None
    coseg_flagged: bool = False
    coseg_positions: list = field(default_factory=list)
    het_undetermined: bool = False         # the mixed-clone check had no reads at all
    het_variable: int = 0                  # positions that vary, which the check phases
    het_phased: int = 0                    # reads it phased across them
    structural: bool = False               # a subpopulation structural variant was detected
    structural_label: str = ""             # e.g. "del ~1200 bp near 3400 bp (~22% of the reads that span it)"
    structural_confident: bool = False     # 20%+ of spanning reads, 10+ reads, both strands
    # the structural check ran but too few reads aligned to judge (its depth floor), and
    # the depth they gave (None: none aligned)
    structural_undetermined: bool = False
    structural_depth: float | None = None
    # a blank well (sample sheet type negative_control): its reads, of them 1 kb or more, and
    # what the run-level check found in them (the verdict's words, a PASS's too)
    control: bool = False
    control_reads: int | None = None
    control_reads_long: int | None = None
    control_reads_ecoli: int = 0
    control_note: str = ""
    # the preset the sample ran with (config.PRESETS) and the checks it didn't run (1.3.1):
    # named in qc_summary.tsv, the report and the run page, never as a verdict reason
    preset: str = "default"
    not_run: list = field(default_factory=list)
    verdict: str = "FAIL"                   # PASS | WARN | FAIL
    reasons: list = field(default_factory=list)
    failures: list = field(default_factory=list)   # hard-fail reasons only
    warnings: list = field(default_factory=list)   # soft-warn reasons only

    @property
    def plasmid_purity(self) -> float | None:
        """Share of plasmid-length reads the delivered sequence explains end to end."""
        if not self.reads_informative or self.reads_explained is None:
            return None
        return round(self.reads_explained / self.reads_informative, 4)

    @property
    def ecoli_share(self) -> float | None:
        """Share of the reads looked at that are E. coli (part of the non-plasmid share)."""
        if not self.reads_seen or self.reads_ecoli is None:
            return None
        return round(self.reads_ecoli / self.reads_seen, 4)

    @property
    def nonplasmid_share(self) -> float | None:
        """Share of the reads looked at that barely align to the plasmid (host DNA, debris)."""
        if not self.reads_seen or self.reads_nonplasmid is None:
            return None
        return round(self.reads_nonplasmid / self.reads_seen, 4)

    @property
    def size_ratio(self) -> float | None:
        if self.expected_size and self.expected_size > 0 and self.length:
            return self.length / self.expected_size
        return None


_FASTA_SUFFIXES = (".fasta", ".fa", ".fna")


def _load_final_seq(run_dir: Path, barcode: str) -> str | None:
    """The published sequence (reorient if it ran, else the Medaka polish)."""
    for sub in ("10b_polish", "10_reorient", "09_polish"):
        for suf in _FASTA_SUFFIXES:
            p = run_dir / sub / f"{barcode}{suf}"
            if p.exists():
                seq = []
                with open(p, encoding="utf-8") as fh:
                    for line in fh:
                        if not line.startswith(">"):
                            seq.append(line.strip())
                return "".join(seq).upper()
    return None


# A candidate tandem at all: consecutive copies of period L/k differ by at most this share of
# the unit (edits, indels allowed), i.e. they are at least 90% identical.
_TANDEM_MAX_DIVERGENCE = 0.10
# Copies that differ by no more than this are ONE sequence twice (a concatemer, or a long
# repeat an assembler collapsed and doubled), not a plasmid built from a repeat. Measured on
# the benchmark: the doubled collapses shipped for barcode75 differ by 0-3 edits per
# 2,345 bp copy, barcode75's own design copies by 14 (20 as counted here, with the differing
# junction soft-clipped), and every other final sequence by at least 20% of the unit.
_DUPLICATE_MAX_EDITS = 5
_DUPLICATE_MAX_FRAC = 0.001


def _copy_edits(a: str, b: str) -> int | None:
    """Edits (mismatches, indel bases and unaligned ends) between copy *a* and copy *b*, or
    None when *a* does not align to *b* on the forward strand. *b* should run a little past
    the copy so an indel that shifts the boundary costs nothing extra."""
    import mappy

    aligner = mappy.Aligner(seq=b, preset="map-ont")
    if not aligner:
        return None
    best = None
    for hit in aligner.map(a):
        if hit.strand == 1 and (best is None or hit.mlen > best.mlen):
            best = hit
    if best is None:
        return None
    return best.NM + best.q_st + (len(a) - best.q_en)


def copy_divergence(seq: str, k: int) -> int | None:
    """The most edits between any two consecutive copies of a circular *seq* cut into *k*
    copies, or None when some pair does not align. Unlike a position-by-position comparison
    this survives an indel between the copies, which shifts every later position."""
    L = len(seq)
    p = round(L / k)
    slack = max(20, p // 30)
    dbl = seq + seq
    worst = 0
    for i in range(k - 1):
        e = _copy_edits(dbl[i * p:(i + 1) * p], dbl[(i + 1) * p:(i + 2) * p + slack])
        if e is None:
            return None
        worst = max(worst, e)
    return worst


def _tandem_candidate(seq: str, ks=(6, 5, 4, 3, 2),
                      min_identity: float = 1.0 - _TANDEM_MAX_DIVERGENCE):
    """``(copies, unit, edits)`` for the largest k whose copies are at least *min_identity*
    alike, else ``(1, len, None)``."""
    L = len(seq)
    if L < 400:
        return 1, L, None
    for k in ks:
        p = round(L / k)
        if p < 100:
            continue
        d = copy_divergence(seq, k)
        if d is not None and d <= (1.0 - min_identity) * p:
            return k, p, d
    return 1, L, None


def detect_tandem(seq: str, ks=(6, 5, 4, 3, 2), min_identity: float = 0.90) -> tuple[int, int]:
    """Is a (circular) sequence k copies of a shorter unit, at least *min_identity* alike?
    Returns ``(copies, unit_len)``, or ``(1, len)`` if not. Tests the largest k first so the
    smallest (fundamental) unit wins. This only finds the repeat: :func:`classify_tandem`
    decides whether it is one molecule duplicated or a plasmid built from a repeat."""
    k, p, _ = _tandem_candidate(seq, ks, min_identity)
    return k, p


def classify_tandem(seq: str, read_estimate: int | None) -> tuple[str, int, int]:
    """``(kind, copies, unit)`` for a circular sequence:

    * ``"none"``: not k copies of a unit.
    * ``"distinct"``: k copies that really differ (more than polishing noise), so a plasmid
      built from a long repeat, like barcode75's design. Never a concatemer, whatever the
      reads show, since a concatemer is copies of ONE molecule.
    * ``"concatemer"``: near-identical copies and the reads' full-length peak sits at the
      unit (or no read estimate): the plasmid is the unit, assembled k times over.
    * ``"duplicate"``: near-identical copies, but the reads show whole molecules nearer the
      full length: a k-copy form in the prep, or a long repeat collapsed and doubled.
    """
    k, p, edits = _tandem_candidate(seq)
    if k < 2:
        return "none", 1, len(seq)
    if edits > max(_DUPLICATE_MAX_EDITS, _DUPLICATE_MAX_FRAC * p):
        return "distinct", k, p
    if read_estimate and abs(len(seq) - read_estimate) < abs(p - read_estimate):
        return "duplicate", k, p
    return "concatemer", k, p


def read_supported_tandem(seq: str, read_estimate: int | None) -> tuple[int, int]:
    """The portal's question: is this a concatemer to re-run at the unit size? ``(copies,
    unit)`` for a :func:`classify_tandem` concatemer, else ``(1, len)``. A duplicate whose
    reads peak at the full length is not re-run at the unit: those reads hold no unit-sized
    molecules to assemble (QC fails it separately)."""
    kind, copies, unit = classify_tandem(seq, read_estimate)
    if kind == "concatemer":
        return copies, unit
    return 1, len(seq)


def tandem_of(run_dir: Path, barcode: str) -> tuple[int, int] | None:
    """:func:`read_supported_tandem` for a barcode's published sequence, with the read
    estimate from its predict stage. None when there is no sequence."""
    seq = _load_final_seq(run_dir, barcode)
    if not seq:
        return None
    pred = _read_tsv(Path(run_dir) / "04_predict" / "predicted_sizes.tsv").get(barcode, {})
    return read_supported_tandem(seq, _to_int(pred.get("read_estimate")))


_GPU_HINT = ("; the GPU ran out of memory (it was in use elsewhere): run again with the GPU "
             "free, or hide it from Medaka with CUDA_VISIBLE_DEVICES=''")


def _gpu(note: str) -> bool:
    """Whether a Medaka failure's note says the GPU was the cause."""
    return any(k in (note or "") for k in GPU_ERRORS)


def _read_tsv(path: Path) -> dict[str, dict[str, str]]:
    """Read a TSV keyed by the first column."""
    rows: dict[str, dict[str, str]] = {}
    if not path.exists():
        return rows
    header, records = read_tsv(path)
    for parts in records:
        if not parts or not parts[0]:
            continue
        rows[parts[0]] = dict(zip(header, parts))
    return rows


def _read_rows(path: Path) -> list[dict[str, str]]:
    """Every row of a TSV as a dict (unlike _read_tsv, not keyed by the first column)."""
    header, records = read_tsv(path)
    return [dict(zip(header, parts)) for parts in records if parts]


def _minority_clone_text(record: "QCRecord") -> str:
    share = (f"about {record.coseg_fraction * 100:.0f}% of the molecules"
             if record.coseg_fraction else "a small share of the molecules")
    pos = [f"{x:,}" for x in record.coseg_positions]
    n = record.coseg_sites or len(pos)
    where = ""
    if pos:
        shown = pos[:5]
        more = f" and {len(pos) - 5} more" if len(pos) > 5 else ""
        listed = (", ".join(shown[:-1]) + " and " + shown[-1]) if len(shown) > 1 and not more \
            else ", ".join(shown)
        where = f" (at bases {listed}{more})"
    return (f"possible minority clone: {share} carry {n} differences together{where}, "
            f"so the colony may hold a second version of the plasmid; another colony avoids it")


def _to_int(v: str | None) -> int | None:
    try:
        return int(v) if v not in (None, "") else None
    except ValueError:
        return None


def _to_float(v: str | None) -> float | None:
    try:
        return float(v) if v not in (None, "") else None
    except ValueError:
        return None


@dataclass
class QCThresholds:
    """Configurable QC verdict thresholds (from the pipeline config; defaults match the
    module constants). Loaded per-run from ``qc_config.json`` so the worker verdict and
    the report checklist agree."""
    predict_size_warn: float = 0.30       # WARN if |length - predicted| / predicted > this
    size_window_lo: float = 0.8           # FAIL if length outside [expected*lo, expected*hi]
    size_window_hi: float = 1.5
    min_agree_columns: float = 0.9        # FAIL if < this fraction of columns meet the floor
    min_agreement: float = 0.7            # the per-column agreement floor (for the message)
    # The read-anchored consensus must be supported to at least this fold-depth by the reads
    # that actually aligned to it. We don't fail on the FRACTION of window reads that aligned
    # — only on whether the aligned reads reach our coverage target. None = check disabled.
    target_coverage: float | None = None
    disable_tandem: bool = False          # True = don't FAIL on a tandem-repeat assembly
    # The consensus-depth floor as its own setting. 0 = the target coverage, or
    # DEFAULT_MIN_CONSENSUS_DEPTH when the target is 0: "keep every read" turned the check off.
    min_consensus_depth: float = 0.0
    het_enabled: bool = True              # the mixed-clone and second-plasmid checks ran
    structural_enabled: bool = True       # the structural and read-circularity checks ran
    preset: str = "default"               # the preset the run used (config.PRESETS)
    not_run: tuple = ()                   # the checks that preset didn't run

    def consensus_depth_floor(self) -> tuple[float, str] | None:
        """(floor, what it is called) for the consensus-depth FAIL, or None for a run with
        no recorded settings (the check is off, as it always was)."""
        if self.min_consensus_depth and self.min_consensus_depth > 0:
            return self.min_consensus_depth, "minimum consensus depth"
        if self.target_coverage is None:
            return None
        if self.target_coverage > 0:
            return self.target_coverage, "target coverage"
        return DEFAULT_MIN_CONSENSUS_DEPTH, "minimum consensus depth"

    @classmethod
    def from_file(cls, path: Path) -> "QCThresholds":
        import json
        try:
            d = json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return cls()
        return cls(
            predict_size_warn=d.get("qc_predict_size_warn", cls.predict_size_warn),
            size_window_lo=d.get("qc_size_window_lo", cls.size_window_lo),
            size_window_hi=d.get("qc_size_window_hi", cls.size_window_hi),
            min_agree_columns=d.get("qc_min_agree_columns", cls.min_agree_columns),
            min_agreement=d.get("refine_min_agreement", cls.min_agreement),
            target_coverage=d.get("target_coverage", cls.target_coverage),
            disable_tandem=d.get("qc_disable_tandem_fail", cls.disable_tandem),
            min_consensus_depth=d.get("qc_min_consensus_depth") or 0.0,
            het_enabled=(d.get("qc_settings") or {}).get("het_enabled", True),
            structural_enabled=(d.get("qc_settings") or {}).get("structural_enabled", True),
            preset=str(d.get("preset") or "default"),
            not_run=tuple(str(x) for x in (d.get("not_run") or ())),
        )


# A run's length is uncertain when a longer length has this share of the delivered length's
# reads or more, or a shorter length this share (1.3.3, #8; one 0.7 either way before): reads
# undercount runs, so a shorter length needs more reads before it says the run is too long.
# Set on one-base errors planted in the benchmark's runs (scripts/benchmark/homopolymer).
HOMOPOLYMER_LONGER = 0.7
HOMOPOLYMER_SHORTER = 0.9
HOMOPOLYMER_MIN_READS = 20


@dataclass
class UncertainRun:
    start: int            # 1-based, on the delivered sequence
    base: str
    length: int
    alt_length: int       # the other length the most reads show (of the stretch, if wide)
    here: float           # share of reads showing the delivered length
    alt: float            # share showing the other one
    wide: int = 0         # the run and the bases either side: this stretch's length, else 0

    def label(self) -> str:
        if self.wide:
            return (f"base {self.start:,}: the sequence has {self.length} {self.base}, but the "
                    f"reads disagree on the bases around it ({self.alt * 100:.0f}% show the "
                    f"{self.wide} bases from {self.start - (self.wide - self.length) // 2:,} as "
                    f"{self.alt_length}, {self.here * 100:.0f}% as {self.wide})")
        return (f"base {self.start:,}: the sequence has {self.length} {self.base}, but the reads "
                f"disagree ({self.alt * 100:.0f}% show {self.alt_length}, {self.here * 100:.0f}% "
                f"show {self.length})")

    def short(self) -> str:
        if self.wide:
            return (f"base {self.start:,} ({self.length} {self.base}; {self.alt * 100:.0f}% of "
                    f"reads show the {self.wide} bases around it as {self.alt_length}, "
                    f"{self.here * 100:.0f}% as {self.wide})")
        return (f"base {self.start:,} ({self.length} {self.base}; {self.alt * 100:.0f}% of reads "
                f"show {self.alt_length}, {self.here * 100:.0f}% show {self.length})")


def _at_origin(row: dict, length: int | None) -> bool:
    """A homopolymers.tsv row whose run crosses base 1 (its end is before its start), or
    starts at base 1 or ends at the last base."""
    try:
        start, end = int(row["start"]), int(row["end"])
    except (KeyError, ValueError):
        return False
    return end < start or start == 1 or (length is not None and end == length)


def _counts(text: str) -> dict[int, int]:
    return {int(k): int(v) for k, v in (x.split(":") for x in (text or "").split(";") if x)}


def _disputed(counts: dict[int, int], length: int) -> tuple[int, int] | None:
    """(reads, length) of the other length that says *length* is wrong, or None: a longer
    length with HOMOPOLYMER_LONGER of its reads or more, or a shorter one with
    HOMOPOLYMER_SHORTER; the one with more reads when both do, the nearer on a tie."""
    here = counts.get(length, 0)
    hits = []
    for side, share in ((1, HOMOPOLYMER_LONGER), (-1, HOMOPOLYMER_SHORTER)):
        alts = [(v, -abs(k - length), k) for k, v in counts.items()
                if v and (k - length) * side > 0]
        if alts and max(alts)[0] >= share * here:
            hits.append(max(alts))
    if not hits:
        return None
    alt_n, _, alt_len = max(hits)
    return alt_n, alt_len


def uncertain_homopolymers(rows: list[dict], length: int | None = None) -> list[UncertainRun]:
    """Runs whose delivered length the reads don't back (_disputed), judged on the run and on
    the run with HOMOPOLYMER_WIDE_PAD bases either side (the wide_ columns, when the stretch
    lies inside the sequence of *length*). *rows* are the support step's homopolymers.tsv.
    Set on the benchmark's runs with one-base errors planted, tuned on half of the designs and
    tested on the other half (scripts/benchmark/homopolymer): on that half it caught 350 of
    350 hac and 362 of 364 sup wrong runs (1.3.2's rule 260 and 255) and warned 16 of 193
    correct hac and 8 of 200 sup clones (23 and 9)."""
    out: list[UncertainRun] = []
    for r in rows:
        try:
            n, run_len = int(r["reads"]), int(r["length"])
            counts = _counts(r.get("lengths"))
        except (KeyError, ValueError):
            continue
        hit = _disputed(counts, run_len) if n >= HOMOPOLYMER_MIN_READS else None
        if hit:
            out.append(UncertainRun(int(r["start"]), r.get("base", ""), run_len, hit[1],
                                    counts.get(run_len, 0) / n, hit[0] / n))
            continue
        try:
            ws, we, wn = int(r["wide_start"]), int(r["wide_end"]), int(r["wide_reads"])
            wide = _counts(r.get("wide_lengths"))
        except (KeyError, ValueError, TypeError):
            continue
        if wn < HOMOPOLYMER_MIN_READS or not 1 < ws <= we or (length and we >= length):
            continue
        hit = _disputed(wide, we - ws + 1)
        if hit:
            out.append(UncertainRun(int(r["start"]), r.get("base", ""), run_len, hit[1],
                                    wide.get(we - ws + 1, 0) / wn, hit[0] / wn,
                                    wide=we - ws + 1))
    return out


def repeat_problems(rows: list[dict]) -> list[str]:
    """The support step's repeats.tsv rows as QC reasons (repeats.ArrayCheck.problem)."""
    from collections import Counter

    from .repeats import Array, check
    out = []
    for r in rows:
        try:
            a = Array(int(r["start"]) - 1, int(r["end"]) - 1, int(r["period"]))
            lengths = Counter({int(k): int(v) for k, v in
                               (x.split(":") for x in (r.get("lengths") or "").split(";") if x)})
        except (KeyError, ValueError):
            continue
        problem = check(a, lengths).problem()
        if problem:
            out.append(problem)
    return out


def _lower_bound(k: int, n: int, alpha: float = 0.05) -> float:
    """Clopper-Pearson lower end of the two-sided (1 - alpha) interval for k of n. The
    binomial tail is summed in logs, so a deep sample (thousands of reads) doesn't overflow."""
    from math import exp, lgamma, log, log1p
    if k <= 0:
        return 0.0
    k = min(k, n)
    lc = lgamma(n + 1)
    terms = [lc - lgamma(i + 1) - lgamma(n - i + 1) for i in range(k, n + 1)]

    def tail(p: float) -> float:                    # P(X >= k), X ~ Binomial(n, p)
        lp, lq = log(p), log1p(-p)
        return sum(exp(t + i * lp + (n - i) * lq) for t, i in zip(terms, range(k, n + 1)))

    lo, hi = 0.0, 1.0
    for _ in range(50):
        p = (lo + hi) / 2
        if tail(p) < alpha / 2:
            lo = p
        else:
            hi = p
    return lo


def _second_species_called(share: float, n: int) -> bool:
    """Is a second plasmid called at this share of n plasmid-length reads? Only when even the
    low end of the share's 95% interval is above the line, at every read count from 25 (1.2
    #24): read flat against 10% from 50 reads, a clean clone's 8.5% (barcode26) crossed the
    line on about one draw in seven. Above the line but not clearly is a WARN (the caller)."""
    if n < MIN_CALL_READS:
        return False
    return _lower_bound(round(share * n), n) > SECOND_SPECIES_FAIL


def _source_note(record: QCRecord) -> str:
    """The run's other plasmids the second plasmid matches, and what its reads assembled into,
    for its reason (or "")."""
    return "".join(f"; {x}" for x in (record.second_plasmid_above, record.second_assembly) if x)


def evaluate(record: QCRecord, thresholds: "QCThresholds | None" = None) -> QCRecord:
    """Fill in ``verdict`` + ``reasons`` from the record's metrics."""
    t = thresholds or QCThresholds()
    fail: list[str] = []
    warn: list[str] = []

    # Read-length support: the read peak IS the molecule sequenced. If it strongly
    # disagrees with the expected size, the expected size (or the sample) is wrong — flag
    # it even when a fallback forced the operator's size onto assembly. Skipped when the
    # read peak collapsed below molecule scale (large plasmids yield few full-length
    # reads → fragment noise, which the approx_size fallback legitimately handles).
    re_, exp = record.read_estimate, record.expected_size
    if re_ is not None and re_ >= MIN_CREDIBLE_PEAK and exp and exp > 0:
        off = abs(re_ - exp) / exp
        if off > PREDICT_FAIL:
            fail.append(f"reads indicate ~{re_} bp but expected {exp} bp ({off * 100:.0f}% off); "
                        f"the read lengths don't support the expected size")
        elif off > PREDICT_WARN:
            warn.append(f"read-length ~{re_} bp is {off * 100:.0f}% off expected {exp} bp")

    # Above the tested range: the assembled length, else the operator's size, else the reads'
    # prediction (so a sample that didn't assemble is still told).
    size = record.length or record.expected_size or record.predicted_size
    if size and size > UNTESTED_ABOVE_BP:
        warn.append(f"{size:,} bp is larger than any plasmid PlasValidate has been tested on "
                    f"(up to {TESTED_UP_TO_BP:,} bp); its checks rely on reads that span the "
                    f"whole plasmid, which are fewer at this size")

    # Damaged read files that were partly read: the reads they held after the damage are lost.
    if record.salvaged:
        kept = ", ".join(f"{name} ({n} complete reads kept)" for name, n in record.salvaged)
        warn.append(f"{len(record.salvaged)} damaged read file(s) were only partly read: {kept}")

    if record.assembled and record.pipeline_error:
        # It assembled but a later step crashed, so the checks after it never ran: the
        # outputs that exist can't clear it.
        where = f"the {record.pipeline_error_stage} step" if record.pipeline_error_stage \
            else "the pipeline"
        fail.append(f"not finished: {where} failed ({record.pipeline_error}), so the checks "
                    f"after it did not run")

    if not record.assembled:
        if record.pipeline_error:
            where = f"the {record.pipeline_error_stage} step" if record.pipeline_error_stage \
                else "the pipeline"
            fail.append(f"not processed: {where} failed ({record.pipeline_error})")
        elif record.draw_status == "low_coverage":
            cov = (f" (~{record.draw_coverage:.0f}x available)"
                   if record.draw_coverage is not None else "")
            size = f" for a ~{record.predicted_size} bp plasmid" if record.predicted_size else ""
            fail.append(f"not assembled: too few reads{size}{cov}")
        elif record.draw_status == "too_small":
            size = f"~{record.predicted_size} bp" if record.predicted_size else "a size"
            fail.append(f"not assembled: the read lengths peak at {size}, below the minimum "
                        "plasmid size, and no plasmid-length peak stands out (an "
                        "over-fragmented or very dilute library can do this; if you know the "
                        "plasmid's size, give the expected size and the reads may still "
                        "assemble)")
        elif record.draw_status == "no_size":
            fail.append("not assembled: no plasmid size could be read from the read lengths")
        elif record.flye_memory_gb:
            fail.append(f"not assembled: Flye ran out of its {record.flye_memory_gb:g} GB "
                        "memory limit")
        else:
            fail.append("no assembly produced")
        record.reasons = fail + warn
        record.verdict = "FAIL"
        return record

    # Tandem duplication: the recovered sequence is k identical copies of one unit (every
    # feature appears k times) — a concatemer / self-ligation, not a unique plasmid. The true
    # molecule is the unit, so flag it rather than passing the k× size off as real.
    if not t.disable_tandem and record.tandem_copies and record.tandem_copies >= 2:
        unit = record.tandem_unit or (record.length // record.tandem_copies if record.length else None)
        fail.append(
            f"recovered {record.length} bp is a {record.tandem_copies}× tandem repeat"
            f"{f' of a ~{unit} bp unit' if unit else ''}: the same plasmid duplicated "
            f"(concatemer / self-ligation), not a unique {record.length} bp plasmid"
            f"{f'; true size ~{unit} bp' if unit else ''}")
    # The same kind of duplication, but the reads show whole molecules of the doubled length,
    # so the unit is not simply the answer: either the prep holds a k-copy form, or an
    # assembler collapsed a long repeat and doubled it (barcode75 with the read-guided
    # consensus off). Its copies are identical where the real repeat copies differ.
    if not t.disable_tandem and record.duplicate_copies and record.duplicate_copies >= 2:
        unit = record.duplicate_unit
        of_unit = f" of a ~{unit} bp sequence" if unit else ""
        # Reads of the whole molecule running end to end across every copy, and agreeing
        # with it everywhere, show the k-copy molecule is really there (a dimer design, lox
        # variants): a WARN. A collapsed repeat doubled leaves the reads carrying the other
        # copy's junction where the sequence has this one's, splitting the reads there (a
        # simulated barcode75 collapse: 45-49% at each junction), so that stays a FAIL.
        if (record.full_span_reads >= MIN_SPANNING_READS and not record.disagree_sites
                and not record.split_sites):
            warn.append(
                f"recovered {record.length} bp is {record.duplicate_copies} near-identical "
                f"copies{of_unit}, resolved by {record.full_span_reads} reads running across "
                f"the whole molecule and agreeing with it: the prep carries a "
                f"{record.duplicate_copies}-copy form")
        else:
            fail.append(
                f"recovered {record.length} bp is {record.duplicate_copies} near-identical "
                f"copies{of_unit}, while the reads show whole molecules of "
                f"~{record.read_estimate} bp: either the prep carries a "
                f"{record.duplicate_copies}-copy form of the plasmid, or the assembly "
                f"collapsed a long repeat and doubled it. The read-guided consensus, or the "
                f"design supplied as a reference, tells them apart")

    # Assembly length vs the READ-length prediction (always available): a big divergence —
    # e.g. reads predict ~1.3 kb but the assembly is 10 kb — is a WARN (the assembly doesn't
    # match the size the reads indicate).
    if record.predicted_size and record.predicted_size > 0 and record.length:
        off = abs(record.length - record.predicted_size) / record.predicted_size
        if off > t.predict_size_warn:
            warn.append(f"assembly {record.length} bp differs from the read prediction "
                        f"{record.predicted_size} bp ({off * 100:.0f}% off)")

    # Assembly length vs the OPERATOR's expected size: outside the expected-size window is a
    # FAIL (they expected ~1.3 kb, the assembly is 10 kb -> outside the window -> fail).
    if record.expected_size and record.expected_size > 0 and record.length:
        lo = record.expected_size * t.size_window_lo
        hi = record.expected_size * t.size_window_hi
        if not (lo <= record.length <= hi):
            fail.append(f"assembly {record.length} bp is outside the expected "
                        f"{record.expected_size} bp window [{lo:.0f}–{hi:.0f} bp]")

    # The replicate assemblies settled on a length that matches no size anchor (the read-length
    # prediction or the operator's size), even after the retry and fallback assemblers. A WARN,
    # not a FAIL: most such clones in the benchmarks were wrong, but read-anchored refine can
    # still correct the length afterwards, so the sequence is not automatically wrong.
    # Most replicates came back at 1/2-1/4 of the size the reads show (a long repeat collapsed)
    # and the read-guided consensus did not replace them (switched off, failed, or off size).
    # The emitted sequence may be that copy doubled, with each repeat copy carrying the
    # other's junctions, which nothing reference-free downstream can see.
    if record.repeat_collapse_unrescued:
        warn.append("most replicate assemblies collapsed a long repeat, and the read-guided "
                    "consensus did not replace them; the repeat copies in this sequence were "
                    "not checked against full-length reads")

    if record.size_conflict:
        if record.expected_size and record.expected_size > 0:
            warn.append(f"size conflict: the replicate assemblies did not settle on the expected "
                        f"size ({record.expected_size:,} bp), so this sequence's length is "
                        f"uncertain")
        else:
            reads = f" (~{record.predicted_size:,} bp)" if record.predicted_size else ""
            warn.append(f"size conflict: the replicate assemblies did not settle on the size the "
                        f"reads indicate{reads}, so this sequence's length is uncertain; giving "
                        f"the expected size anchors the assembly to it")

    # No annotated features on an assembly that WAS produced: pLannotate recognised nothing it
    # knows, which a synthetic or unusual backbone can do while the assembly is right, so it is
    # worth a look but not a failure. ``features is None`` = annotation didn't run (don't
    # flag); ``0`` = ran, found nothing.
    if record.annotation_failed:
        warn.append("annotation failed - pLannotate did not complete, so no features are "
                    "listed; the sequence itself is unaffected")
    elif record.features == 0:
        warn.append("a plasmid was assembled but no features were annotated: pLannotate "
                    "recognised none of its sequence, so check it is the construct you expect")

    # Read support: FAIL only when the reads that DID align to the consensus don't reach our
    # coverage target. A low fraction-aligned is fine on its own (off-window, chimeric, or
    # contaminant reads legitimately drop out) — what matters is that the aligned reads give
    # us adequate depth. So we fail on consensus depth < target, not on the aligned fraction
    # (e.g. 4 of 30 window reads aligning is only ~4x, well under target -> FAIL for depth).
    floor = t.consensus_depth_floor()
    depth_fail = None
    if (record.consensus_depth is not None and floor
            and record.reads_in_window and record.reads_in_window > 0):
        if record.consensus_depth < floor[0]:
            depth_fail = (
                f"read-anchored consensus depth {record.consensus_depth:.0f}x is below the "
                f"{floor[0]:.0f}x {floor[1]}; too few reads aligned to support "
                f"the consensus")
            fail.append(depth_fail)

    # Read-anchored consensus agreement: FAIL when fewer than the required fraction of
    # covered columns clear the per-column agreement floor — i.e. the reads don't broadly
    # support the recovered consensus (mis-assembly, mixed population, or contamination).
    if record.agree_columns and record.agree_columns > 0 and record.low_agree_columns is not None:
        agree_frac = 1.0 - record.low_agree_columns / record.agree_columns
        if agree_frac < t.min_agree_columns:
            fail.append(
                f"only {agree_frac * 100:.0f}% of consensus columns have "
                f"≥{t.min_agreement * 100:.0f}% read agreement "
                f"(need ≥{t.min_agree_columns * 100:.0f}%); reads don't support the consensus")

    # Most reads disagree with the sequence at a site (more than half carry another base or
    # lack the base), outside the contexts nanopore gets wrong on its own. The consensus is
    # meant to follow the reads, so this is the sequence being wrong there, not a second
    # version: barcode34 at 100x shipped 27 bases that 89-91% of its reads lack.
    if record.disagree_sites:
        shown = "; ".join(record.disagree_sites[:3])
        more = (f" and {len(record.disagree_sites) - 3} more"
                if len(record.disagree_sites) > 3 else "")
        fail.append(f"most reads disagree with the sequence ({shown}{more}), where nanopore "
                    f"reads don't go wrong on their own, so the sequence is likely wrong there")

    # Polish failed and the un-polished draft was delivered: a FAIL, with the cause. It was a
    # WARN, and 71 of 384 hac polishes that ran out of GPU memory (another job held the GPU)
    # passed as warnings and looked like an engine regression.
    if record.polish_failed:
        note = record.polish_note or ""
        detail = f" ({note})" if note else ""
        fail.append(f"Medaka polish failed{detail}; the delivered sequence is the un-polished "
                    f"draft, not a final-polished one"
                    + (_GPU_HINT if _gpu(note) else "; run the sample again"))
    # A Medaka pass that failed while a polished sequence was still delivered: a WARN, with
    # the cause. The hac strand hybrid's bacterial-model pass was dropped with a log line, and
    # the sample could pass on the hac model alone; a failed re-polish after rotation was
    # read by nothing.
    for where, note in (("hac polish", record.polish_note),
                        ("re-polish", record.repolish_note)):
        if note and HYBRID_PASS_FAILED in note:
            what = note[note.find(HYBRID_PASS_FAILED):].split("; hac model only")[0]
            warn.append(f"the {where}'s {what}, so the sequence is polished with the hac model "
                        f"alone, which miscalls some methylated GATC sites"
                        + (_GPU_HINT if _gpu(note) else ""))
    if record.repolish_failed:
        why = record.repolish_note or "no cause given"
        warn.append(f"the re-polish after rotation failed ({why}); the delivered sequence is "
                    f"the first polish, rotated, so its old seam was not polished again"
                    + (_GPU_HINT if _gpu(why) else ""))

    # Reads whose headers don't name their basecaller model are polished with the R10.4.1
    # bacterial model by default (polish.py names it when --bacteria refuses the reads). Right
    # for most plasmid runs today, wrong for other chemistries, so say which model was used.
    if record.polish_model.startswith(f"bacterial methylation ({DEFAULT_MEDAKA_MODEL})"):
        if record.polish_model.endswith("on R9 reads"):
            warn.append(f"Medaka's R10.4.1 bacterial model ({DEFAULT_MEDAKA_MODEL}) was applied "
                        f"to R9-chemistry reads; polishing may introduce errors")
        else:
            warn.append(f"polished with Medaka's default model ({DEFAULT_MEDAKA_MODEL}): the "
                        f"reads' headers don't name their basecaller model, so check it suits "
                        f"the chemistry")

    # Mixed clone / heterogeneous prep: two plasmid populations co-segregate in the reads, so the
    # single consensus averages them (a confident-but-wrong result). Loud WARN with the fraction.
    # Not a single plasmid: a second molecule the delivered sequence does not explain holds more
    # than 10% of the plasmid-length reads (barcode11 and barcode17 in the benchmark, where one
    # flow cell shipped the OTHER plasmid with a PASS). The mixed-clone check below cannot see
    # it, because it only phases reads that already align to this sequence.
    if (record.second_species_share is not None
            and record.second_species_share > SECOND_SPECIES_FAIL
            and _second_species_called(record.second_species_share,
                                       record.reads_informative or 0)):
        share = record.second_species_share
        if record.second_species_small:
            fail.append(f"not a single plasmid: about {share * 100:.0f}% of the plasmid reads "
                        f"come from a different molecule, shorter than this plasmid, that this "
                        f"sequence does not explain, so the sample is a mixture"
                        + _source_note(record))
        else:
            fail.append(f"not a single plasmid: about {share * 100:.0f}% of the plasmid-length "
                        f"reads come from a different molecule that this sequence does not "
                        f"explain, so the sample is a mixture" + _source_note(record))
    elif (record.second_species_share is not None
          and record.second_species_share > SECOND_SPECIES_FAIL
          and (record.reads_informative or 0) >= MIN_CALL_READS):
        # above the line, but too few reads to be sure of it: say so rather than pass
        n = record.reads_informative or 0
        warn.append(f"possible second plasmid: about {record.second_species_share * 100:.0f}% "
                    f"of {n} plasmid-length reads come from a different molecule, "
                    + ("too few reads to be sure" if n < MIN_INFORMATIVE_READS
                       else "too close to the 10% line to be sure") + _source_note(record))

    # Mixed clone: two versions of the plasmid whose differences line up in the same reads at
    # 3 or more positions, so the consensus averages them. A mixed colony shouldn't be used,
    # so this FAILs, like a second, different plasmid does.
    if record.heterogeneous:
        fail.append(f"mixed clone: two versions of the plasmid are in the reads "
                    f"({record.het_label or 'mixed'}) and the consensus averages them")
    # Two versions that differ at only 1 or 2 bases, which the mixed-clone check (3 sites or
    # more) can't see: a position where a share of the reads carries another base, outside the
    # contexts where nanopore reads go wrong on their own. Not repeated for a sample already
    # called mixed.
    elif record.split_sites:
        shown = "; ".join(record.split_sites[:3])
        more = f" and {len(record.split_sites) - 3} more" if len(record.split_sites) > 3 else ""
        warn.append(f"possible second version of the plasmid ({shown}{more}), where nanopore "
                    f"reads don't go wrong on their own: the sample may hold two versions that "
                    f"differ there, such as a mutagenesis clone and its parent")

    # A minority clone under the mixed-clone check's floor (about 20%): the exact co-segregation
    # test (1.2 #8) found differences that travel together on the same reads more often than
    # read errors do (p <= 0.001, 2 or more sites, 3% or more of the molecules). It flagged 5%
    # mixtures 36/36 and no clean control or real benchmark sample. Not repeated for a sample
    # already called mixed.
    if record.coseg_flagged and not record.heterogeneous:
        warn.append(_minority_clone_text(record))

    # A mixture check that had too few reads to decide is not a clean result: say so rather
    # than pass. No positions varying at all is a negative result, and says nothing.
    if record.het_undetermined:
        warn.append("could not check for a mixed clone: no reads aligned to the sequence")
    elif (not record.heterogeneous and record.het_variable >= HET_MIN_SITES
          and record.het_phased < MIN_INFORMATIVE_READS):
        warn.append(f"only {record.het_phased} reads span the positions that vary, too few "
                    f"to tell whether this is a mixed clone")
    if record.reads_informative is not None and record.reads_informative < MIN_CALL_READS:
        warn.append(f"only {record.reads_informative} plasmid-length reads, too few to check "
                    f"for a second plasmid")

    # A homopolymer whose length the reads don't back: hac consensuses come out one base off
    # in long runs and the reads share the miscount, so it can only be said, not corrected.
    runs = record.uncertain_homopolymers
    if len(runs) == 1:
        warn.append(f"homopolymer length uncertain at {runs[0].label()}; nanopore reads often "
                    f"miscount runs this long")
    elif runs:
        more = f" and {len(runs) - 3} more" if len(runs) > 3 else ""
        warn.append(f"{len(runs)} homopolymer lengths uncertain: "
                    + "; ".join(r.short() for r in runs[:3]) + more
                    + "; nanopore reads often miscount runs this long")

    # A tandem repeat array whose copy number the whole reads don't back (1.2 #7): an
    # assembly gains or loses whole units there, and per-base support can't see it.
    for problem in record.repeat_problems:
        warn.append(problem)

    # A check switched off in the settings can't clear the sample: say it didn't run.
    if not t.het_enabled:
        warn.append("the mixed-clone and second-plasmid checks were switched off in this run's "
                    "settings")
    if not t.structural_enabled:
        warn.append("the structural-variant and read-based circularity checks were switched "
                    "off in this run's settings")
    if t.disable_tandem:
        warn.append("the tandem-repeat (concatemer and duplicate) check was switched off in "
                    "this run's settings")

    # Structural variant: a subpopulation of reads carries a large deletion/insertion the
    # consensus averaged away (a recombinant, or a shorter plasmid sharing the backbone). It
    # FAILs when the data are clear (structural.CONFIDENT_FRACTION), and WARNs otherwise.
    if record.structural and record.structural_confident:
        fail.append(f"structural variant - a read subpopulation carries "
                    f"{record.structural_label or 'a large indel'} not in the consensus, on "
                    f"both strands: the sample holds a second molecule")
    elif record.structural:
        warn.append(f"structural variant - a read subpopulation carries "
                    f"{record.structural_label or 'a large indel'} not in the consensus")
    # Too few reads aligned for the structural check to judge: not a clean result.
    elif record.structural_undetermined:
        depth = record.structural_depth
        warn.append("could not check for structural variants: "
                    + (f"only {depth:.0f}x of reads aligned to the sequence" if depth
                       else "no reads aligned to the sequence"))

    if record.circular_unsupported is not None:
        n, depth = record.circular_unsupported
        warn.append(f"circularity not supported by the reads: only {n} read"
                    f"{'' if n == 1 else 's'} run{'s' if n == 1 else ''} across the "
                    f"assembly's ends at {depth:.0f}x depth")
    elif not record.circular:
        warn.append("assembly not circularised")

    # Depth floor = the operator's configured target coverage (what subsamples are drawn to),
    # falling back to the module default only when no target was written (older runs). So a
    # run configured for 10x is judged against 10x, not a fixed 30x.
    depth_floor = t.target_coverage or MIN_COVERAGE_WARN
    if record.coverage is not None and record.coverage < depth_floor:
        warn.append(f"low depth {record.coverage:.0f}x (min {depth_floor:.0f}x)")

    # Read reuse: distinct coverage across all subsamples barely exceeds one subsample's
    # depth → the subsamples are the same reads reshuffled, so the per-subsample depth
    # overstates real support and the replicate assemblies are correlated, not independent.
    if (record.coverage and record.coverage > 0 and record.unique_coverage is not None
            and record.unique_coverage < SUBSAMPLE_DIVERSITY_MIN * record.coverage):
        warn.append(
            f"low read diversity: only {record.unique_coverage:.0f}x distinct coverage "
            f"across all subsamples vs {record.coverage:.0f}x per subsample; reads were "
            f"heavily reused (subsamples not independent)")

    # The design is not part of the QC verdict (1.3.5): how the plasmid compares with it is
    # the sample's Validation (reference_validation.validation), read on its own. A clone
    # made to differ from a baseline design is what some users want, so a difference is not
    # a failure of the sample.

    # LOW DEPTH, sequence likely right: below the default floor, but the sequence is the
    # supplied design base for base and nothing else is wrong. Without a design, or with any
    # difference from it, or with an explicit --min-consensus-depth, it stays a FAIL.
    if (depth_fail and fail == [depth_fail] and floor and floor[1] == "target coverage"
            and record.consensus_depth >= LOW_DEPTH_WARN_FRAC * floor[0]
            and record.ref_status in ("ok", "identical") and not record.ref_variants
            and not record.ref_described
            and all(w.startswith(("low depth ", "low read diversity:")) for w in warn)):
        fail.remove(depth_fail)
        warn.insert(0, f"LOW DEPTH, sequence likely right: read-anchored consensus depth "
                       f"{record.consensus_depth:.0f}x is below the {floor[0]:.0f}x target "
                       f"coverage, but the sequence matches the supplied design exactly and "
                       f"every other check passed; a second version or plasmid is harder to "
                       f"see at this depth")

    record.failures = fail
    record.warnings = warn
    record.reasons = fail + warn
    record.verdict = "FAIL" if fail else ("WARN" if warn else "PASS")
    return record


def _flye_memory_limit(run_dir: Path, barcode: str) -> float | None:
    """The memory cap (GB) a Flye run of *barcode* ran out of, from the assemble folder's
    record (assemble.MEMORY_LIMIT_FILE): the barcode's own folder in a batch run, the run's
    when QC runs on one barcode's folder. None when none did."""
    for path in (run_dir / "barcodes" / barcode / "06_assemble" / _MEMORY_LIMIT_FILE,
                 run_dir / "06_assemble" / _MEMORY_LIMIT_FILE):
        if path.is_file():
            caps = [_to_float(row[1]) for row in read_tsv(path)[1]
                    if len(row) > 1 and row[0].rsplit(".sub", 1)[0] == barcode]
            caps = [c for c in caps if c]
            if caps:
                return max(caps)
    return None


def run(run_dir: Path, sample_sheet: Path | None = None) -> list[QCRecord]:
    from .samplesheet import load_sample_sheet

    run_dir = Path(run_dir)
    predict = _read_tsv(run_dir / "04_predict" / "predicted_sizes.tsv")
    subsample = _read_tsv(run_dir / "05_subsample" / "subsample_summary.tsv")
    reconcile = _read_tsv(run_dir / "08_reconcile" / "reconcile_summary.tsv")
    refine = _read_tsv(run_dir / "08b_refine" / "refine_summary.tsv")
    polish = _read_tsv(run_dir / "09_polish" / "polish_summary.tsv")
    repolish = _read_tsv(run_dir / "10b_polish" / "polish_summary.tsv")
    annotate = _read_tsv(run_dir / "11_annotate" / "annotation_summary.tsv")
    variants = _read_tsv(run_dir / "12_variants" / "variant_summary.tsv")
    heterogeneity = _read_tsv(run_dir / "14_heterogeneity" / "heterogeneity_summary.tsv")
    support_sum = _read_tsv(run_dir / "13_support" / "support_summary.tsv")
    structural = _read_tsv(run_dir / "15_structural" / "structural_summary.tsv")
    cross = crosscheck.read_table(run_dir / crosscheck.TABLE)
    same = crosscheck.read_same_table(run_dir / crosscheck.SAME_TABLE)
    second = second_plasmid.read_summary(run_dir / "16_second" / second_plasmid.SUMMARY_FILENAME)
    second_match = crosscheck.read_second_table(run_dir / crosscheck.SECOND_TABLE)
    controls = control_step.read_summary(run_dir / "14_heterogeneity"
                                         / control_step.SUMMARY_FILENAME)
    thresholds = QCThresholds.from_file(run_dir / "qc_config.json")

    # Every barcode this run touched: reached subsampling or polish, or stopped on an error
    # (its subtree holds _error.json). A barcode that errored used to vanish from the table.
    errors: dict[str, dict] = {}
    subtrees = run_dir / "barcodes"
    if subtrees.is_dir():
        for marker in subtrees.glob("*/_error.json"):
            try:
                errors[marker.parent.name] = json.loads(marker.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                errors[marker.parent.name] = {"error": "unknown error", "stage": ""}
    processed = set(subsample) | set(polish) | set(errors) | set(controls)

    # Sheet barcodes are matched to the run's folder names ignoring case and zero padding,
    # so 'Barcode1' in a sheet finds the barcode01 folder.
    folders = processed | ({p.name for p in subtrees.iterdir() if p.is_dir()}
                           if subtrees.is_dir() else set())
    entries = load_sample_sheet(sample_sheet, sorted(folders)) if sample_sheet else []
    alias_of = {e.barcode: e.alias for e in entries}
    approx_of = {e.barcode: e.approx_size for e in entries}

    # Report the barcodes this run actually processed; if a sample sheet is given, restrict
    # to its listed samples (drops junk barcodes).
    if entries:
        barcodes = [e.barcode for e in entries if e.barcode in processed]
    else:
        barcodes = sorted(processed)

    records: list[QCRecord] = []
    blanks: list[QCRecord] = []
    for bc in barcodes:
        # A batch run keeps each barcode's QC settings in that barcode's folder (publish()
        # lifts only the summaries and final files), so judge each barcode by its own; QC run
        # on one barcode's folder finds them at the root.
        own = subtrees / bc / "qc_config.json"
        t = QCThresholds.from_file(own) if own.is_file() else thresholds
        if bc in controls and bc not in errors:
            c = controls[bc]
            blanks.append(QCRecord(barcode=bc, alias=alias_of.get(bc, ""), control=True,
                                   control_reads=c.reads, control_reads_long=c.reads_long,
                                   control_reads_ecoli=c.reads_ecoli, preset=t.preset))
            continue
        rec = QCRecord(barcode=bc, alias=alias_of.get(bc, ""), preset=t.preset,
                       not_run=list(t.not_run))
        pred = predict.get(bc, {})
        # Expected size = the OPERATOR's approx_size ONLY. None when they chose "predict" —
        # then the size / read-length-vs-expected checks skip (there's nothing the operator
        # expected to check against), rather than checking against the read prediction and
        # reporting that as an "expected size".
        rec.expected_size = approx_of.get(bc)
        # The raw read-length peak (before any approx fallback) + which source was used —
        # so QC can flag when the reads disagree with the operator's expected size.
        rec.read_estimate = _to_int(pred.get("read_estimate"))
        rec.predict_source = pred.get("source", "")
        rec.predicted_size = _to_int(pred.get("predicted_size"))
        draw = subsample.get(bc, {})
        rec.draw_status = draw.get("status", "")
        rec.draw_coverage = _to_float(draw.get("available_coverage"))
        if rec.predicted_size is None:
            rec.predicted_size = _to_int(draw.get("predicted_size"))
        rec.flye_memory_gb = _flye_memory_limit(run_dir, bc)
        if bc in errors:
            rec.pipeline_error = str(errors[bc].get("error") or "unknown error")
            rec.pipeline_error_stage = str(errors[bc].get("stage") or "")
        for salvage in (subtrees / bc / "01_concat" / "salvaged_chunks.tsv",
                        run_dir / "01_concat" / "salvaged_chunks.tsv"):
            if salvage.exists():
                rows = _read_rows(salvage)
                rec.salvaged = [(r.get("chunk", ""), _to_int(r.get("reads_kept")) or 0)
                                for r in rows]
                break

        pol = polish.get(bc, {})
        pol_status = pol.get("status")
        pol_len = _to_int(pol.get("polished_length"))
        # A delivered sequence counts as assembled whether Medaka polished it ("ok") or
        # failed and we fell back to the un-polished draft ("polish_failed"). A zero/absent
        # length is never assembled — so a broken polish can't slip through as a 0 bp final.
        rec.assembled = pol_status in ("ok", "polish_failed") and bool(pol_len)
        rec.length = pol_len
        rec.polish_failed = pol_status == "polish_failed"
        rec.polish_note = pol.get("note", "")
        rec.polish_model = pol.get("model", "")
        again = repolish.get(bc, {})
        rec.repolish_failed = again.get("status") in ("polish_failed", "failed")
        rec.repolish_note = again.get("note", "")

        # Tandem-duplication check on the final sequence (concatemer / self-ligation).
        if rec.assembled:
            final_seq = _load_final_seq(run_dir, bc)
            if final_seq:
                kind, copies, unit = classify_tandem(final_seq, rec.read_estimate)
                if kind == "concatemer":
                    rec.tandem_copies, rec.tandem_unit = copies, unit
                elif kind == "duplicate":
                    rec.duplicate_copies, rec.duplicate_unit = copies, unit

        # Circular = the delivered sequence's ends join: reads run across its origin (the
        # structural pass measures it on the final sequence). The reconcile flag describes the
        # draft BEFORE refine repaired its seam, so it is only the fallback.
        # Reads decide: a circle has as many reads across the assembly's ends as anywhere
        # else, a linear molecule none. The assembler's flag stands only when there are too
        # few reads to judge, and one the reads don't back is said to be unsupported.
        sv_row = structural.get(bc, {})
        rec.full_span_reads = _to_int(sv_row.get("full_span_reads")) or 0
        seam = sv_row.get("circular", "")
        flagged = reconcile.get(bc, {}).get("circular", "").lower() == "yes"
        rec.circular = seam == "yes" if seam in ("yes", "no") else flagged
        if seam == "no" and flagged:
            rec.circular_unsupported = (_to_int(sv_row.get("seam_reads")) or 0,
                                        _to_float(sv_row.get("mean_depth")) or 0.0)
        rec.size_conflict = reconcile.get(bc, {}).get("status", "") == "size_conflict"
        rec.repeat_collapse_unrescued = (
            reconcile.get(bc, {}).get("repeat_collapse", "") == "unrescued")
        rec.coverage = _to_float(subsample.get(bc, {}).get("achieved_coverage"))
        rec.unique_coverage = _to_float(subsample.get(bc, {}).get("unique_coverage"))
        rec.features = _to_int(annotate.get(bc, {}).get("n_features"))
        rec.annotation_failed = annotate.get(bc, {}).get("status", "") == "failed"

        ref = refine.get(bc, {})
        rec.agree_columns = _to_int(ref.get("covered"))
        rec.low_agree_columns = _to_int(ref.get("low_agreement"))
        rec.reads_in_window = _to_int(ref.get("reads_in_window"))
        rec.reads_aligned = _to_int(ref.get("reads_used"))
        rec.consensus_depth = _to_float(ref.get("mean_depth"))
        rec.target_coverage = t.target_coverage
        _floor = t.consensus_depth_floor()
        rec.depth_floor = _floor[0] if _floor else None

        var = variants.get(bc)
        if var:
            rec.ref_status = var.get("status")
            if rec.ref_status in ("ok", "identical", "low_coverage", "partial", "region"):
                rec.ref_identity = _to_float(var.get("identity_pct"))
                rec.ref_variants = _to_int(var.get("total"))
                rec.ref_len = _to_int(var.get("ref_len"))
                covered = _to_float(var.get("plasmid_covered_pct"))
                rec.ref_plasmid_covered = covered / 100 if covered is not None else None
                ref_cov = _to_float(var.get("ref_covered_pct"))
                rec.ref_covered = ref_cov / 100 if ref_cov is not None else None
                if rec.ref_variants:
                    rec.ref_described = describe_differences(run_dir, bc)
                    rec.ref_differences = [summarise(d) for d in rec.ref_described]

        het = heterogeneity.get(bc, {})
        rec.heterogeneous = het.get("verdict") == "mixed"
        for hp in (subtrees / bc / "13_support" / f"{bc}.homopolymers.tsv",
                   run_dir / "13_support" / f"{bc}.homopolymers.tsv"):
            if hp.exists():
                # a run at or across base 1 is measured for the report, not judged (yet):
                # only runs inside the sequence were judged before
                rec.uncertain_homopolymers = uncertain_homopolymers(
                    [r for r in _read_rows(hp) if not _at_origin(r, rec.length)], rec.length)
                break
        for rp in (subtrees / bc / "13_support" / f"{bc}.repeats.tsv",
                   run_dir / "13_support" / f"{bc}.repeats.tsv"):
            if rp.exists():
                rec.repeat_problems = repeat_problems(_read_rows(rp))
                break
        sites = decode_sites(support_sum.get(bc, {}).get("split_sites", ""))
        rec.split_sites = [s.label() for s in sites if not s.most_reads_disagree()]
        rec.disagree_sites = [s.label() for s in sites if s.most_reads_disagree()]
        rec.second_species_share = _to_float(het.get("second_species_share"))
        rec.reads_informative = _to_int(het.get("reads_informative"))
        rec.reads_explained = _to_int(het.get("reads_explained"))
        rec.reads_seen = _to_int(het.get("reads_seen"))
        rec.reads_nonplasmid = _to_int(het.get("reads_nonplasmid"))
        rec.reads_ecoli = _to_int(het.get("reads_ecoli"))
        rec.coseg_p = _to_float(het.get("coseg_p"))
        rec.coseg_fraction = _to_float(het.get("coseg_fraction"))
        rec.coseg_sites = _to_int(het.get("coseg_sites"))
        rec.coseg_flagged = het.get("coseg_flagged") == "yes"
        rec.coseg_positions = [int(x) for x in (het.get("coseg_positions") or "").split(",")
                               if x.strip().isdigit()]
        # most of the foreign share from shorter reads: a smaller molecule
        _small = _to_int(het.get("reads_small_foreign")) or 0
        _explained = _to_int(het.get("reads_explained")) or 0
        _share = rec.second_species_share or 0.0
        _foreign = _share / (1 - _share) * _explained if _share < 1 else 0.0
        rec.second_species_small = _small > 0 and _small >= 0.5 * _foreign
        if same.get(bc):
            rec.same_plasmid_as = crosscheck.describe_same(
                same[bc], {b: a for b, a in alias_of.items() if a}, rec.length)
        rec.second_assembly = second_plasmid.describe(
            second.get(bc), second_match.get(bc), {b: a for b, a in alias_of.items() if a})
        srcs = cross.get(bc) or []
        if srcs:
            names = {b: a for b, a in alias_of.items() if a}
            rec.second_plasmid_source = "; ".join(crosscheck.describe(x, names) for x in srcs)
            rec.second_plasmid_above = "; ".join(crosscheck.describe(x, names)
                                                 for x in srcs if x.level == "mix")
        rec.het_undetermined = het.get("verdict") == "undetermined"
        rec.het_variable = _to_int(het.get("n_variable")) or 0
        rec.het_phased = _to_int(het.get("reads_phased")) or 0
        if rec.heterogeneous:
            rec.mixed_fraction = _to_float(het.get("minority_fraction")) or 0.0
            maj = 1.0 - rec.mixed_fraction
            rec.het_label = f"mixed (~{maj * 100:.0f}% : {rec.mixed_fraction * 100:.0f}%)"

        sv = structural.get(bc, {})
        rec.structural = sv.get("verdict") == "structural_variant"
        # any event confident FAILs; a summary from before the column, by its top event
        rec.structural_confident = rec.structural and sv.get(
            "any_confident", sv.get("top_confident")) == "yes"
        rec.structural_undetermined = sv.get("status") in ("low_depth", "no_reads")
        if rec.structural_undetermined:
            rec.structural_depth = _to_float(sv.get("mean_depth"))
        if rec.structural:
            _k = (sv.get("top_kind") or "").lower()
            _len = sv.get("top_len") or "?"
            _pos = sv.get("top_pos") or "?"
            _frac = _to_float(sv.get("top_fraction"))
            rec.structural_label = (f"{_k or 'indel'} ~{_len} bp near {_pos} bp"
                                    + (f" (~{_frac * 100:.0f}% of the reads that span it)" if _frac else ""))

        records.append(evaluate(rec, t))
        if rec.ref_status and rec.ref_status != "no_reference":
            from .reference_validation import run_summary, validation, validation_text
            v = validation(run_summary(run_dir, bc)
                           or ({"status": rec.ref_status} if rec.ref_status else None))
            rec.validation, rec.validation_reason = v["state"], validation_text(v)

    # A blank is judged against the run: its stray reads against a typical sample's
    # plasmid-length reads (the median), and only once the run-level check has matched them.
    informative = [r.reads_informative for r in records if r.reads_informative]
    typical = statistics.median(informative) if informative else None
    names = {b: a for b, a in alias_of.items() if a}
    for rec in blanks:
        records.append(evaluate_control(rec, cross.get(rec.barcode), typical, names))
    records.sort(key=lambda r: barcodes.index(r.barcode))
    return records


def evaluate_control(rec: QCRecord, sources: "list | None", typical: float | None,
                     names: dict[str, str] | None = None) -> QCRecord:
    """A blank well's verdict (``crosscheck.control_verdict``); *sources* is None when the
    run-level check did not run (``--no-crosscheck``, or one barcode run alone), which leaves
    the blank unjudged: a WARN."""
    n = rec.control_reads_long or 0
    if sources is None:
        rec.verdict = "WARN"
        rec.control_note = (f"negative control: its {n:,} reads of 1 kb or more were not "
                            f"matched against the run's plasmids (the run-level check did not "
                            f"run), so the blank is not judged")
    else:
        rec.verdict, rec.control_note = crosscheck.control_verdict(
            n, sources, typical, names, rec.control_reads_ecoli)
    rec.reasons = [rec.control_note] if rec.verdict != "PASS" else []
    return rec


_COLUMNS = [
    "barcode", "alias", "expected_size", "verdict", "length", "circular",
    "coverage", "features", "ref_identity", "ref_variants", "reasons",
    "plasmid_purity", "non_plasmid_reads", "ecoli_reads", "second_plasmid_source",
    "same_plasmid_as", "coseg_p", "coseg_fraction", "coseg_sites", "second_plasmid",
    "control", "validation", "validation_reason",
]


# Written only when a sample ran with a preset other than the default (1.3.1), so a default
# run's table is as before: the preset, and the checks it did not run, as "minority-clone test
# not run (Fast); second-plasmid assembly not run (Fast)".
_PRESET_COLUMNS = ["preset", "not_run"]


# The QC checks in five steps, for the run page's ring (1.3.5): each step is as bad as the
# worst reason in it. A reason goes to the first step one of whose phrases it contains; a
# reason none of them knows goes to "other", shown only when it holds something.
QC_STEPS = (
    ("reads", "Reads", (
        "reads indicate ~", "read-length ~", "damaged read file", "low depth ", "LOW DEPTH",
        "low read diversity", "not assembled: too few reads")),
    ("assembly", "Assembly", (
        "not assembled", "no assembly produced", "not finished:", "not processed:",
        "tandem repeat", "near-identical copies", "differs from the read prediction",
        "outside the expected", "collapsed a long repeat", "size conflict",
        "larger than any plasmid", "circularity not supported", "assembly not circularised",
        "tandem-repeat (concatemer")),
    ("consensus", "Consensus", (
        "consensus depth", "read agreement", "most reads disagree", "Medaka", "polish",
        "homopolymer length", "repeat array")),
    ("sample", "Sample", (
        "not a single plasmid", "second plasmid", "mixed clone", "second version",
        "minority clone", "positions that vary", "plasmid-length reads, too few",
        "structural variant", "structural-variant", "mixed-clone and second-plasmid")),
    ("annotation", "Annotation", ("annotation failed", "no features were annotated")),
)


def qc_steps(failures: list[str], warnings: list[str]) -> list[dict]:
    """*failures* and *warnings* (a QCRecord's) by step: ``[{"key", "label", "state",
    "reasons"}]`` in QC_STEPS order, *state* "pass", "warn" or "fail", then an "other" step
    when a reason fits none of them."""
    steps = {key: {"key": key, "label": label, "state": "pass", "reasons": []}
             for key, label, _ in QC_STEPS}
    other = {"key": "other", "label": "Other", "state": "pass", "reasons": []}
    rank = {"pass": 0, "warn": 1, "fail": 2}
    for state, reasons in (("fail", failures or []), ("warn", warnings or [])):
        for reason in reasons:
            key = next((k for k, _, phrases in QC_STEPS
                        if any(p in reason for p in phrases)), None)
            step = steps[key] if key else other
            step["reasons"].append(reason)
            if rank[state] > rank[step["state"]]:
                step["state"] = state
    return list(steps.values()) + ([other] if other["reasons"] else [])


def not_run_text(record: QCRecord) -> str:
    """The checks *record*'s preset did not run, in words ("" for none)."""
    from .config import PRESET_LABELS
    label = PRESET_LABELS.get(record.preset, record.preset)
    return "; ".join(f"{check} not run ({label})" for check in record.not_run)


def write_tsv(path: Path, records: list[QCRecord]) -> None:
    from .config import PRESET_LABELS
    presets = any(r.preset != "default" for r in records)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_COLUMNS + (_PRESET_COLUMNS if presets else [])) + "\n")
        for r in records:
            extra = ([PRESET_LABELS.get(r.preset, r.preset), not_run_text(r)] if presets else [])
            fh.write("\t".join(str(v) for v in [
                r.barcode, r.alias, r.expected_size if r.expected_size is not None else "",
                r.verdict, r.length if r.length is not None else "",
                "yes" if r.circular else "no",
                f"{r.coverage:.0f}" if r.coverage is not None else "",
                r.features if r.features is not None else "",
                f"{r.ref_identity:.3f}" if r.ref_identity is not None else "",
                r.ref_variants if r.ref_variants is not None else "",
                "; ".join(r.reasons),
                f"{r.plasmid_purity:.3f}" if r.plasmid_purity is not None else "",
                f"{r.nonplasmid_share:.3f}" if r.nonplasmid_share is not None else "",
                f"{r.ecoli_share:.3f}" if r.ecoli_share is not None else "",
                r.second_plasmid_source or "",
                r.same_plasmid_as or "",
                f"{r.coseg_p:.4g}" if r.coseg_p is not None else "",
                f"{r.coseg_fraction:.3f}" if r.coseg_fraction is not None else "",
                r.coseg_sites if r.coseg_sites is not None else "",
                r.second_assembly,
                r.control_note,
                r.validation, r.validation_reason,
                *extra,
            ]) + "\n")

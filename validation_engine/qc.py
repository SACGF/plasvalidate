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

from dataclasses import dataclass, field
from pathlib import Path

# EPI2ME wf-clone-validation acceptance thresholds (params.json).
EXPECTED_IDENTITY = 99.0     # percent identity to the reference
EXPECTED_COVERAGE = 95.0     # percent of the query aligned to the reference
# Intrinsic size checks against the operator's approx_size.
SIZE_WARN = 0.20             # warn if assembled size is >20% off expected
SIZE_FAIL = 0.50             # fail if outside [0.5x, 2x] of expected
MIN_COVERAGE_WARN = 30.0     # warn below this achieved fold-coverage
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


@dataclass
class QCRecord:
    barcode: str
    alias: str = ""
    expected_size: int | None = None
    assembled: bool = False
    length: int | None = None
    circular: bool = False
    coverage: float | None = None          # per-subsample achieved depth (~target)
    unique_coverage: float | None = None   # distinct depth across ALL subsamples
    features: int | None = None
    read_estimate: int | None = None       # read-length peak (before any approx fallback)
    predict_source: str = ""               # "reads" | "approx_size"
    ref_identity: float | None = None      # from the variants stage, if run
    ref_variants: int | None = None
    verdict: str = "FAIL"                   # PASS | WARN | FAIL
    reasons: list = field(default_factory=list)

    @property
    def size_ratio(self) -> float | None:
        if self.expected_size and self.expected_size > 0 and self.length:
            return self.length / self.expected_size
        return None


def _read_tsv(path: Path) -> dict[str, dict[str, str]]:
    """Read a TSV keyed by the first column."""
    rows: dict[str, dict[str, str]] = {}
    if not path.exists():
        return rows
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if not parts or not parts[0]:
                continue
            rows[parts[0]] = dict(zip(header, parts))
    return rows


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


def evaluate(record: QCRecord) -> QCRecord:
    """Fill in ``verdict`` + ``reasons`` from the record's metrics."""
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
            fail.append(f"reads indicate ~{re_} bp but expected {exp} bp ({off * 100:.0f}% off) "
                        f"— the read lengths don't support the expected size")
        elif off > PREDICT_WARN:
            warn.append(f"read-length ~{re_} bp is {off * 100:.0f}% off expected {exp} bp")

    if not record.assembled:
        fail.append("no assembly produced")
        record.reasons = fail + warn
        record.verdict = "FAIL"
        return record

    ratio = record.size_ratio
    if ratio is not None:
        if ratio < SIZE_FAIL or ratio > 1 / SIZE_FAIL:
            fail.append(f"size {record.length} vs expected {record.expected_size} (x{ratio:.2f})")
        elif ratio < 1 - SIZE_WARN or ratio > 1 + SIZE_WARN:
            warn.append(f"size {record.length} off expected {record.expected_size} (x{ratio:.2f})")

    # Zero annotated genes on an assembly that WAS produced is a genuine failure — the
    # recovered sequence isn't a recognisable plasmid (bad assembly / not a plasmid).
    # ``features is None`` = annotation didn't run (don't flag); ``0`` = ran, found nothing.
    if record.features == 0:
        fail.append("no annotated genes — the assembly is not a recognisable plasmid")

    if not record.circular:
        warn.append("assembly not circularised")

    if record.coverage is not None and record.coverage < MIN_COVERAGE_WARN:
        warn.append(f"low depth {record.coverage:.0f}x")

    # Read reuse: distinct coverage across all subsamples barely exceeds one subsample's
    # depth → the subsamples are the same reads reshuffled, so the per-subsample depth
    # overstates real support and the replicate assemblies are correlated, not independent.
    if (record.coverage and record.coverage > 0 and record.unique_coverage is not None
            and record.unique_coverage < SUBSAMPLE_DIVERSITY_MIN * record.coverage):
        warn.append(
            f"low read diversity: only {record.unique_coverage:.0f}x distinct coverage "
            f"across all subsamples vs {record.coverage:.0f}x per subsample — reads were "
            f"heavily reused (subsamples not independent)")

    if record.ref_identity is not None:
        if record.ref_identity < 95.0:
            fail.append(f"identity {record.ref_identity:.1f}% < 95%")
        elif record.ref_identity < EXPECTED_IDENTITY:
            warn.append(f"identity {record.ref_identity:.2f}% < {EXPECTED_IDENTITY:.0f}%")
        if record.ref_variants:
            warn.append(f"{record.ref_variants} variant(s) vs reference")

    record.reasons = fail + warn
    record.verdict = "FAIL" if fail else ("WARN" if warn else "PASS")
    return record


def run(run_dir: Path, sample_sheet: Path | None = None) -> list[QCRecord]:
    from .samplesheet import load_sample_sheet

    run_dir = Path(run_dir)
    predict = _read_tsv(run_dir / "04_predict" / "predicted_sizes.tsv")
    subsample = _read_tsv(run_dir / "05_subsample" / "subsample_summary.tsv")
    reconcile = _read_tsv(run_dir / "08_reconcile" / "reconcile_summary.tsv")
    polish = _read_tsv(run_dir / "09_polish" / "polish_summary.tsv")
    annotate = _read_tsv(run_dir / "11_annotate" / "annotation_summary.tsv")
    variants = _read_tsv(run_dir / "12_variants" / "variant_summary.tsv")

    entries = load_sample_sheet(sample_sheet) if sample_sheet else []
    alias_of = {e.barcode: e.alias for e in entries}
    approx_of = {e.barcode: e.approx_size for e in entries}

    # Report the barcodes this run actually processed (reached subsampling); if a
    # sample sheet is given, restrict to its listed samples (drops junk barcodes).
    processed = set(subsample) | set(polish)
    if entries:
        barcodes = [e.barcode for e in entries if e.barcode in processed]
    else:
        barcodes = sorted(processed)

    records: list[QCRecord] = []
    for bc in barcodes:
        rec = QCRecord(barcode=bc, alias=alias_of.get(bc, ""))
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

        pol = polish.get(bc, {})
        rec.assembled = pol.get("status") == "ok" and _to_int(pol.get("polished_length")) is not None
        rec.length = _to_int(pol.get("polished_length"))

        rec.circular = reconcile.get(bc, {}).get("circular", "").lower() == "yes"
        rec.coverage = _to_float(subsample.get(bc, {}).get("achieved_coverage"))
        rec.unique_coverage = _to_float(subsample.get(bc, {}).get("unique_coverage"))
        rec.features = _to_int(annotate.get(bc, {}).get("n_features"))

        var = variants.get(bc)
        if var and var.get("status") in ("ok", "identical", "low_coverage"):
            rec.ref_identity = _to_float(var.get("identity_pct"))
            rec.ref_variants = _to_int(var.get("total"))

        records.append(evaluate(rec))
    return records


_COLUMNS = [
    "barcode", "alias", "expected_size", "verdict", "length", "circular",
    "coverage", "features", "ref_identity", "ref_variants", "reasons",
]


def write_tsv(path: Path, records: list[QCRecord]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_COLUMNS) + "\n")
        for r in records:
            fh.write("\t".join(str(v) for v in [
                r.barcode, r.alias, r.expected_size if r.expected_size is not None else "",
                r.verdict, r.length if r.length is not None else "",
                "yes" if r.circular else "no",
                f"{r.coverage:.0f}" if r.coverage is not None else "",
                r.features if r.features is not None else "",
                f"{r.ref_identity:.3f}" if r.ref_identity is not None else "",
                r.ref_variants if r.ref_variants is not None else "",
                "; ".join(r.reasons),
            ]) + "\n")

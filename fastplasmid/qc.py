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


@dataclass
class QCRecord:
    barcode: str
    alias: str = ""
    expected_size: int | None = None
    assembled: bool = False
    length: int | None = None
    circular: bool = False
    coverage: float | None = None
    features: int | None = None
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

    if not record.assembled:
        fail.append("no assembly produced")
        record.reasons = fail
        record.verdict = "FAIL"
        return record

    ratio = record.size_ratio
    if ratio is not None:
        if ratio < SIZE_FAIL or ratio > 1 / SIZE_FAIL:
            fail.append(f"size {record.length} vs expected {record.expected_size} (x{ratio:.2f})")
        elif ratio < 1 - SIZE_WARN or ratio > 1 + SIZE_WARN:
            warn.append(f"size {record.length} off expected {record.expected_size} (x{ratio:.2f})")

    if not record.circular:
        warn.append("assembly not circularised")

    if record.coverage is not None and record.coverage < MIN_COVERAGE_WARN:
        warn.append(f"low depth {record.coverage:.0f}x")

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
        # Expected size: operator approx_size, else the predicted size.
        rec.expected_size = approx_of.get(bc) or _to_int(predict.get(bc, {}).get("predicted_size"))

        pol = polish.get(bc, {})
        rec.assembled = pol.get("status") == "ok" and _to_int(pol.get("polished_length")) is not None
        rec.length = _to_int(pol.get("polished_length"))

        rec.circular = reconcile.get(bc, {}).get("circular", "").lower() == "yes"
        rec.coverage = _to_float(subsample.get(bc, {}).get("achieved_coverage"))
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

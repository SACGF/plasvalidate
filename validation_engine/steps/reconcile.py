"""Reconcile the per-subsample assemblies of each barcode into one consensus.

``subsample`` makes N subsamples per barcode and ``assemble`` produces one
assembly each (``barcode33.sub1`` / ``.sub2`` / ``.sub3``). This groups them back
per barcode and picks a consensus: cluster the primary-contig lengths, take the
largest (majority) cluster, and select a representative assembly from it
(circular preferred, then closest to the cluster median).

This is lightweight **consensus-by-selection**, NOT base-level reconciliation
(Trycycler): it does not merge sequences, it picks the best-supported one. Its
main value is outvoting chimeras/dimers — lengths (3009, 3009, 6018) → consensus
3009, the 6018 dimer discarded.
"""

from __future__ import annotations

import logging
import shutil
import statistics
from dataclasses import dataclass, field
from pathlib import Path

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "reconcile_summary.tsv"
ASSEMBLY_SUMMARY = "assembly_summary.tsv"


@dataclass
class SubAssembly:
    subname: str            # e.g. "barcode33.sub1"
    length: int | None
    circular: bool


@dataclass
class ReconcileResult:
    barcode: str
    subsample_lengths: list = field(default_factory=list)
    consensus_length: int | None = None
    circular: bool = False
    agreement: str = "0/0"          # majority cluster size / assembled subsamples
    status: str = "ok"              # "ok" | "failed"
    output: Path | None = None


def read_assembly_summary(path: Path) -> list[SubAssembly]:
    rows: list[SubAssembly] = []
    with open(path, encoding="utf-8") as fh:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            name, _n_contigs, length, circ = parts[0], parts[1], parts[2], parts[3]
            rows.append(
                SubAssembly(name, int(length) if length else None, circ.strip().lower() == "yes")
            )
    return rows


def base_barcode(subname: str) -> str:
    """'barcode33.sub2' -> 'barcode33'."""
    return subname.rsplit(".sub", 1)[0] if ".sub" in subname else subname


def cluster_lengths(valid: list[SubAssembly], tolerance: float) -> list[list[SubAssembly]]:
    """Greedy length clustering: group assemblies within *tolerance* of a cluster."""
    clusters: list[list[SubAssembly]] = []
    for item in sorted(valid, key=lambda s: s.length):
        for cluster in clusters:
            median = statistics.median([m.length for m in cluster])
            if abs(item.length - median) / median <= tolerance:
                cluster.append(item)
                break
        else:
            clusters.append([item])
    return clusters


def has_majority(subs: list[SubAssembly], tolerance: float, *, min_cluster: int = 2) -> bool:
    """True when one length cluster holds a strict majority of assembled subsamples.

    "Majority" = the largest cluster contains more than half of the subsamples that
    actually produced an assembly, and at least *min_cluster* of them (so a lone
    assembly is never treated as a consensus). This is the stop condition for
    adaptive subsampling: the normal 2-of-3 agreement already qualifies (2 > 1.5),
    while a three-way split (1/1/1) does not — keep drawing.
    """
    valid = [s for s in subs if s.length]
    if not valid:
        return False
    best = max(cluster_lengths(valid, tolerance), key=len)
    return len(best) >= min_cluster and len(best) > len(valid) / 2


def choose_consensus(subs: list[SubAssembly], tolerance: float):
    """Return (consensus_length, representative, agreement) or None if all failed."""
    valid = [s for s in subs if s.length]
    if not valid:
        return None

    clusters = cluster_lengths(valid, tolerance)
    # Majority cluster (ties broken toward the longer construct).
    best = max(clusters, key=lambda cl: (len(cl), statistics.median([m.length for m in cl])))
    consensus_len = round(statistics.median([m.length for m in best]))
    # Representative: prefer circular, then closest to the consensus length.
    rep = min(best, key=lambda m: (0 if m.circular else 1, abs(m.length - consensus_len)))
    agreement = f"{len(best)}/{len(valid)}"
    return consensus_len, rep, agreement


def write_summary(path: Path, results: list[ReconcileResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tsubsample_lengths\tconsensus_length\tcircular\tagreement\tstatus\n")
        for r in results:
            lengths = ",".join(str(x) if x else "-" for x in r.subsample_lengths)
            cons = "" if r.consensus_length is None else str(r.consensus_length)
            fh.write(
                f"{r.barcode}\t{lengths}\t{cons}\t{'yes' if r.circular else 'no'}\t"
                f"{r.agreement}\t{r.status}\n"
            )


def run(assemble_dir: Path, output_dir: Path, *, tolerance: float = 0.1) -> list[ReconcileResult]:
    """Reconcile per-subsample assemblies in *assemble_dir* into per-barcode consensuses."""
    assemble_dir = Path(assemble_dir)
    output_dir = Path(output_dir)

    summary_path = assemble_dir / ASSEMBLY_SUMMARY
    if not summary_path.exists():
        raise FileNotFoundError(
            f"{summary_path} not found (run the 'assemble' step first)."
        )

    rows = read_assembly_summary(summary_path)
    groups: dict[str, list[SubAssembly]] = {}
    for sub in rows:
        groups.setdefault(base_barcode(sub.subname), []).append(sub)

    output_dir.mkdir(parents=True, exist_ok=True)
    results: list[ReconcileResult] = []
    for barcode in sorted(groups):
        subs = groups[barcode]
        lengths = [s.length for s in subs]
        chosen = choose_consensus(subs, tolerance)
        if chosen is None:
            results.append(ReconcileResult(barcode, lengths, None, False, "0/0", "failed"))
            continue

        consensus_len, rep, agreement = chosen
        out_path = output_dir / f"{barcode}.fasta"
        src = assemble_dir / rep.subname / "assembly.fasta"
        if src.exists():
            shutil.copyfile(src, out_path)
        else:
            out_path = None
        results.append(
            ReconcileResult(
                barcode, lengths, consensus_len, rep.circular, agreement, "ok", out_path
            )
        )

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results

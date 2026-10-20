"""Export per-sample deliverables in EPI2ME-style, alias-named layout.

Repackages the pipeline's per-barcode outputs into client/reviewer-friendly files
named by the sample-sheet alias, matching EPI2ME wf-clone-validation so results can
be opened or compared side-by-side:

  <alias>.final.fasta        polished plasmid sequence (header '>alias')
  <alias>.annotations.gbk    GenBank annotation (load into SnapGene/Benchling)
  <alias>.plasmid_map.html   interactive circular plasmid map
  <alias>.annotations.csv    feature table

and, when the sample was checked against a reference:

  <alias>.design.fasta       the design it was checked against (the closest, or its own)
  <alias>.differences.tsv    each difference from that design, on the plasmid

The sequence is our final assembly (reorient output if it ran, else polish); the
annotation files are the pLannotate outputs, copied and renamed.
"""

from __future__ import annotations

import logging
import shutil
from dataclasses import dataclass, field
from pathlib import Path

from .samplesheet import load_sample_sheet, sanitize_alias
from .steps.reorient import _longest_seq

log = logging.getLogger(__name__)

_FASTA_SUFFIXES = (".fasta", ".fa", ".fna")


@dataclass
class ExportResult:
    barcode: str
    alias: str
    files: list = field(default_factory=list)
    status: str = "ok"          # ok | no_assembly


def _final_fasta(run_dir: Path, barcode: str) -> Path | None:
    """Our most-processed sequence: prefer reorient, else the Medaka polish (which now
    polishes the read-anchored consensus)."""
    for sub in ("10b_polish", "10_reorient", "09_polish"):
        for suffix in _FASTA_SUFFIXES:
            cand = run_dir / sub / f"{barcode}{suffix}"
            if cand.exists():
                return cand
    return None


def _write_fasta(path: Path, name: str, seq: str, width: int = 60) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), width):
            fh.write(seq[i : i + width] + "\n")


def export_barcode(run_dir: Path, barcode: str, alias: str, out_dir: Path,
                   *, stem: str | None = None) -> ExportResult:
    # The barcode is a directory name from the uploaded run, so sanitise it too: a deliverable
    # filename must never be able to escape its output directory (E8).
    stem = stem or sanitize_alias(alias or barcode)
    fasta = _final_fasta(run_dir, barcode)
    if fasta is None:
        return ExportResult(barcode, alias, status="no_assembly")

    seq = _longest_seq(fasta) or ""
    if not seq:
        return ExportResult(barcode, alias, status="no_assembly")

    files: list[str] = []
    final_fasta = out_dir / f"{stem}.final.fasta"
    _write_fasta(final_fasta, stem, seq)
    files.append(final_fasta.name)

    # pLannotate outputs, renamed to EPI2ME-style alias names.
    annotate = run_dir / "11_annotate"
    for src_suffix, dst_name in (
        ("_pLann.gbk", f"{stem}.annotations.gbk"),
        ("_pLann.html", f"{stem}.plasmid_map.html"),
        ("_pLann.csv", f"{stem}.annotations.csv"),
    ):
        src = annotate / f"{barcode}{src_suffix}"
        if src.exists():
            shutil.copyfile(src, out_dir / dst_name)
            files.append(dst_name)

    # the design it was checked against, and each difference from it
    for src, dst_name in (
        (run_dir / "10a_reference" / f"{barcode}.reference.fasta", f"{stem}.design.fasta"),
        (run_dir / "12_variants" / f"{barcode}.differences.tsv", f"{stem}.differences.tsv"),
    ):
        if src.exists():
            shutil.copyfile(src, out_dir / dst_name)
            files.append(dst_name)

    return ExportResult(barcode, alias, files=files)


def run(run_dir: Path, sample_sheet: Path | None, output_dir: Path) -> list[ExportResult]:
    run_dir = Path(run_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if sample_sheet:
        entries = [(e.barcode, e.alias) for e in load_sample_sheet(sample_sheet)]
    else:
        # No sheet: export whatever final FASTAs exist, named by barcode.
        polish = run_dir / "09_polish"
        entries = [
            (p.stem, p.stem)
            for p in sorted(polish.glob("*.fasta"))
        ] if polish.is_dir() else []

    results: list[ExportResult] = []
    used: set[str] = set()          # alias stems already written, to avoid silent overwrites
    for barcode, alias in entries:
        stem = sanitize_alias(alias or barcode)
        if stem in used:
            # Two aliases sanitized to the same stem: writing both would silently overwrite
            # the first. Disambiguate with the (unique) barcode so both deliverables survive.
            uniq = f"{stem}__{barcode}"
            log.warning("export: alias stem %r collides; writing %s as %s.* instead",
                        stem, barcode, uniq)
            stem = uniq
        res = export_barcode(run_dir, barcode, alias, output_dir, stem=stem)
        # Skip samples the run didn't produce (e.g. a full sheet vs a subset run).
        if res.status == "no_assembly" and not _final_fasta(run_dir, barcode):
            continue
        used.add(stem)
        results.append(res)
    return results

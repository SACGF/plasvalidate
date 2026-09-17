"""Annotate each barcode's plasmid with pLannotate.

Runs pLannotate on the final per-barcode assembly to identify common plasmid
features (origins of replication, resistance genes, promoters, tags, etc.) from
its built-in database, producing a GenBank file, an interactive plasmid-map HTML,
and a feature CSV.

pLannotate is a subprocess and must be on PATH: ``conda install -c bioconda
plannotate`` (it downloads its feature database on first use).

NOTE: annotation reflects whatever sequence it is given. If an assembly is still a
concatemer/dimer (de-concatenation not yet applied), every feature will appear
duplicated — that's a signal of the assembly, not an annotation error.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import os
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "annotation_summary.tsv"


@dataclass
class AnnotateResult:
    barcode: str
    gbk: Path | None
    html: Path | None
    n_features: int
    status: str = "ok"          # "ok" | "failed"
    seconds: float = 0.0


def _count_features(gbk_path: Path) -> int:
    """Count GenBank feature keys (a feature key line starts at column 6)."""
    n = 0
    in_features = False
    with open(gbk_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("FEATURES"):
                in_features = True
                continue
            if in_features:
                if line and not line.startswith(" "):
                    break  # left the FEATURES block (e.g. ORIGIN)
                # Feature key lines: 5 spaces then a non-space (qualifiers are indented further).
                if len(line) > 5 and line[:5] == "     " and line[5] != " ":
                    key = line[5:].split()[0] if line[5:].split() else ""
                    if key and key != "source":
                        n += 1
    return n


def _own_output(out_dir: Path, barcode: str, suffix: str) -> Path | None:
    """First ``out_dir/{barcode}...{suffix}`` that actually belongs to *barcode*.

    A bare ``glob(f"{barcode}*{suffix}")`` also matches a longer prefix-sharing barcode
    (``barcode10_pLann.gbk`` for ``barcode1``), mis-assigning its feature counts. Anchor
    the match at a name boundary: the stem must equal ``barcode`` or start with
    ``barcode + "_"`` (pLannotate emits ``{file_name}_pLann.*``). Suffix-agnostic so both
    the ``_pLann`` and ``_plannotate`` naming variants are handled.
    """
    hits = sorted(p for p in out_dir.glob(f"{barcode}*{suffix}")
                  if p.stem == barcode or p.stem.startswith(barcode + "_"))
    return hits[0] if hits else None


def _error_line(output: str) -> str:
    lines = [ln.strip() for ln in output.splitlines() if ln.strip()]
    errors = [ln for ln in lines if "error" in ln.lower() or "traceback" in ln.lower()]
    if errors:
        return " | ".join(errors[-2:])
    return lines[-1] if lines else "(no output)"


def annotate_barcode(
    barcode: str,
    fasta_path: Path,
    out_dir: Path,
    *,
    threads: int = 1,
    progress: "BarcodeProgress | None" = None,
) -> AnnotateResult:
    """Annotate one barcode's plasmid with pLannotate."""
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        "plannotate", "batch",
        "--input", str(fasta_path),
        "--output", str(out_dir),
        "--file_name", barcode,
        "--html", "--csv",
        # Run the annotation sources (swissprot/Rfam/snapgene/fpbase) in parallel — the full
        # search is Infernal-bound, so this is the main pLannotate speed lever.
        "--cores", str(max(1, threads)),
    ]
    # Per-barcode wall-clock cap. pLannotate's Infernal (cmscan) search can wedge on a
    # pathological input; with no cap one barcode stalls the whole batch (the pLannotate
    # analogue of the Flye barcode45 hang). On timeout we log and treat the barcode as
    # unannotated -- the same outcome as any other pLannotate failure, so the report still
    # completes. Generous default (well above a real annotation's runtime); override or
    # disable with PLASVALIDATE_ANNOTATE_TIMEOUT (0 = no cap).
    try:
        timeout = float(os.environ.get("PLASVALIDATE_ANNOTATE_TIMEOUT", "1800") or "0")
    except ValueError:
        timeout = 1800.0
    status = "ok"
    try:
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                              timeout=timeout if timeout > 0 else None)
    except FileNotFoundError as exc:
        raise RuntimeError(
            "'plannotate' not found on PATH (conda install -c bioconda plannotate)"
        ) from exc
    except subprocess.TimeoutExpired:
        log.warning("%s: pLannotate exceeded the %.0fs timeout; killed and treating as "
                    "unannotated (the pipeline continues).", barcode, timeout)
        status = "failed"
    else:
        if proc.returncode != 0:
            log.warning("%s: pLannotate failed (exit %d): %s", barcode, proc.returncode, _error_line(proc.stdout))
            status = "failed"

    gbk = _own_output(out_dir, barcode, ".gbk")
    html = _own_output(out_dir, barcode, ".html")
    n_features = _count_features(gbk) if gbk else 0
    if status == "ok" and gbk is None:
        status = "failed"

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return AnnotateResult(barcode, gbk, html, n_features, status, elapsed)


def _annotate_worker(task) -> AnnotateResult:
    barcode, fasta_path, out_dir, threads = task
    return annotate_barcode(barcode, fasta_path, out_dir, threads=threads, progress=None)


def write_summary(path: Path, results: list[AnnotateResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tn_features\tgbk\thtml\tstatus\n")
        for r in results:
            gbk = r.gbk.name if r.gbk else ""
            html = r.html.name if r.html else ""
            fh.write(f"{r.barcode}\t{r.n_features}\t{gbk}\t{html}\t{r.status}\n")


def run(
    input_dir: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    threads: int = 1,
    progress: "BarcodeProgress | None" = None,
) -> list[AnnotateResult]:
    """Annotate every FASTA in *input_dir* with pLannotate."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    output_dir.mkdir(parents=True, exist_ok=True)
    fastas = sorted(input_dir.glob("*.fasta"))
    if not fastas:
        # Nothing assembled/polished upstream — skip annotation gracefully so a failed
        # sample completes (FAIL verdict) rather than erroring the whole pipeline.
        log.warning("no FASTA to annotate in %s — assembly failed, skipping annotation", input_dir)
        write_summary(output_dir / SUMMARY_FILENAME, [])   # marker so the stage reads 'done'
        return []

    tasks = [(fasta.stem, fasta, output_dir, threads) for fasta in fastas]
    total = len(tasks)

    results: list[AnnotateResult] = []
    if processes == 1:
        for bc, fasta, od, th in tasks:
            results.append(annotate_barcode(bc, fasta, od, threads=th, progress=progress))
    else:
        if progress is not None:
            progress.begin_parallel(total)
        with mp.Pool(processes=processes) as pool:
            for done, result in enumerate(
                pool.imap_unordered(_annotate_worker, tasks), start=1
            ):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds, done, total)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results

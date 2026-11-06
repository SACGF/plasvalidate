"""Refined de novo assembly per subsample: miniasm + minipolish (the default since 1.2,
:func:`assemble_barcode_fallback`, the path every non-Flye assembler takes), Flye or Canu.

Each assembles one coverage-capped subsample and reports the plasmid length and
circularity; Flye (``--nano-hq``, read from its ``assembly_info.txt``) is the fallback after
a size conflict. This is the refined pass; ``predict`` did the rough length estimate that
drove subsampling. The tools are subprocesses and must be on PATH
(``conda install -c bioconda minimap2 miniasm minipolish flye``).
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import os
import shutil
import signal
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

try:
    import resource   # Unix-only; backs the optional Flye address-space (RLIMIT_AS) cap
except ImportError:   # pragma: no cover - non-Unix (e.g. Windows): the cap degrades to a no-op
    resource = None

from ..assembly import Contig, canu_assemble, miniasm_minipolish_assemble, write_fasta
from ..fastq import find_barcode_files, iter_records
from .readdeconcat import count_tandem_reads, deconcatenate_fastq
from .reconcile import base_barcode

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "assembly_summary.tsv"
# Subassemblies whose Flye run ran out of its memory cap, with the cap, so QC can say why a
# sample has no assembly. Written to the assemble folder only when it happens.
MEMORY_LIMIT_FILE = "flye_memory_limit.tsv"
# How a process that hit the cap says so: samtools sort inside Flye ("couldn't allocate memory
# for bam_mem"), C ("Cannot allocate memory"), C++ (std::bad_alloc) or Python (MemoryError).
_OUT_OF_MEMORY = ("couldn't allocate", "cannot allocate memory", "bad_alloc", "memoryerror",
                  "out of memory")


@dataclass
class AssembleResult:
    """Result of assembling one barcode."""

    barcode: str
    output: Path | None
    contigs: list = field(default_factory=list)
    seconds: float = 0.0
    reads_deconcatenated: int = 0     # tandem reads collapsed to a monomer pre-Flye

    @property
    def n_contigs(self) -> int:
        return len(self.contigs)

    @property
    def primary(self) -> "Contig | None":
        """The contig carried forward: the one most reads support when the assembler reports
        depth for every contig, else the longest. Longest alone shipped the minority of a
        two-plasmid mixture whenever it was the longer circle, and on barcode26 picked its
        ~8 kb low-level second plasmid (depth 6-9) over the 7,221 bp plasmid (depth ~47)."""
        if not self.contigs:
            return None
        if all(c.depth is not None for c in self.contigs):
            return max(self.contigs, key=lambda c: (c.depth, c.length))
        return max(self.contigs, key=lambda c: c.length)

    @property
    def length(self) -> int | None:
        p = self.primary
        return p.length if p else None

    @property
    def circular(self) -> bool:
        p = self.primary
        return p.circular if p else False


def _flye_error(output: str) -> str:
    """Extract a meaningful failure reason from Flye's combined output."""
    lines = [ln.strip() for ln in output.splitlines() if ln.strip()]
    errors = [ln for ln in lines if "ERROR" in ln.upper()]
    if errors:
        return " | ".join(errors[-2:])
    return lines[-1] if lines else "(no output)"


def _proc_children() -> dict[int, list[int]]:
    """Map ppid -> [child pids] by reading /proc (Linux). Best-effort: a process that
    exits mid-walk is simply skipped."""
    children: dict[int, list[int]] = {}
    for entry in os.listdir("/proc"):
        if not entry.isdigit():
            continue
        try:
            with open(f"/proc/{entry}/stat", encoding="utf-8", errors="replace") as fh:
                data = fh.read()
            # Format: "pid (comm) state ppid ...". comm may contain spaces/parens, so
            # parse the fields AFTER the final ')': [state, ppid, ...].
            ppid = int(data[data.rfind(")") + 2:].split()[1])
        except (OSError, ValueError, IndexError):
            continue
        children.setdefault(ppid, []).append(int(entry))
    return children


def _kill_proc_tree(pid: int) -> None:
    """SIGKILL *pid* and every descendant (Flye spawns flye-modules children).

    Flye now shares the caller's process group, so a group-kill would take the RQ
    work-horse down too; we instead walk /proc and kill only Flye's subtree. This keeps
    the per-assembly timeout horse-safe while leaving Flye reachable by the portal's
    external group-kill (force-kill / watchdog reap). Linux-only, matching the timeout
    feature's existing os.kill usage; best-effort on ProcessLookupError/PermissionError.
    """
    children = _proc_children()
    victims: list[int] = []
    stack = [pid]
    while stack:
        p = stack.pop()
        victims.append(p)
        stack.extend(children.get(p, []))
    # Kill children before parents so a parent cannot re-fork after we pass it.
    for p in reversed(victims):
        try:
            os.kill(p, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass


def _flye_cap_gb(max_gb: float = 0.0) -> float:
    """The address-space cap a Flye run gets, in GB: *max_gb*, else the legacy
    ``PLASVALIDATE_FLYE_MAX_GB``; 0 when there is none (or no ``resource`` to apply it)."""
    if max_gb <= 0:
        try:
            max_gb = float(os.environ.get("PLASVALIDATE_FLYE_MAX_GB", "0") or "0")
        except ValueError:
            max_gb = 0.0
    return max_gb if max_gb > 0 and resource is not None else 0.0


def _ran_out_of_memory(output: str, flye_dir: Path) -> bool:
    """True when a failed Flye run says an allocation failed, in its own output or in the
    logs its steps leave in *flye_dir* (Flye reports a samtools sort that could not get its
    buffers only as "Error running minimap2")."""
    texts = [output]
    for log_file in sorted(flye_dir.glob("**/*.stderr")):
        try:
            texts.append(log_file.read_text(encoding="utf-8", errors="replace"))
        except OSError:
            pass
    return any(marker in text.lower() for text in texts for marker in _OUT_OF_MEMORY)


def _flye_mem_preexec(max_gb: float = 0.0):
    """Return a preexec hook that caps a Flye subprocess's address space, or None.

    A pathological barcode can make Flye's minimap2 balloon to tens of GB (observed ~46 GB
    on one clone), which OOM-kills the whole batch. This is the memory analogue of the
    per-assembly timeout: with a cap set the runaway hits its own RLIMIT_AS, malloc fails,
    Flye exits non-zero, and the adaptive loop treats it as one bad subsample and moves on.
    Off by default (unchanged for CLI users); enable with the ``flye_max_gb`` config field
    (``--flye-max-gb``). The legacy ``PLASVALIDATE_FLYE_MAX_GB`` env var still applies as a
    fallback when the config field is left off. Unix only (a no-op where ``resource`` is
    unavailable). Returns ``None`` when uncapped, so ``preexec_fn=None`` is unchanged behaviour.
    """
    max_gb = _flye_cap_gb(max_gb)
    if max_gb <= 0:
        return None
    limit = int(max_gb * (1024 ** 3))

    def _apply() -> None:
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    return _apply


# Flye picks its own minimum read overlap: the reads' N90 rounded to the nearest 1,000 bp,
# within 1,000-10,000 (flye/config/configurator.py). Whole-plasmid reads push that to about
# the plasmid's own length, and past it when the length ends in 500 to 999 bp: then no two
# reads of the circle overlap enough, and Flye assembles nothing or a doubled circle. Where
# Flye's own overlap would be at least FLYE_OVERLAP_RISK of the predicted size,
# FLYE_OVERLAP_CAP of the predicted size is used instead, falling back to Flye's own if that
# gives no plasmid. On the 390 such runs in the Flye-first benchmark this got the plasmid in
# 214, where Flye's own overlap got it in 99.
FLYE_OVERLAP_RANGE = (1000, 10000)
FLYE_OVERLAP_RISK = 0.9
FLYE_OVERLAP_CAP = 0.8
_PLASMID_SIZE_TOL = 0.05     # a circle within 5% of the predicted size counts as the plasmid


def flye_auto_overlap(lengths) -> int:
    """The minimum overlap Flye picks for reads of these *lengths*: their N90 (the length at
    which the longest reads first pass 90% of the bases), rounded to the nearest 1,000."""
    ordered = sorted(lengths, reverse=True)
    total = sum(ordered)
    n90 = running = 0
    for n in ordered:
        running += n
        if running > 0.9 * total:
            n90 = n
            break
    lo, hi = FLYE_OVERLAP_RANGE
    return max(lo, min(hi, int(round(n90 / 1000)) * 1000))


def flye_min_overlap(reads_path: Path, predicted: int | None) -> int | None:
    """The minimum overlap to give Flye for these reads, or None to leave it to Flye: 80% of
    the predicted size (never under Flye's floor of 1,000), but only where Flye's own choice
    would be 90% of the plasmid or more."""
    if not predicted:
        return None
    lengths = [len(rec.seq) for rec in iter_records(reads_path)]
    if not lengths or flye_auto_overlap(lengths) < FLYE_OVERLAP_RISK * predicted:
        return None
    return max(FLYE_OVERLAP_RANGE[0], int(FLYE_OVERLAP_CAP * predicted))


def _flye_outputs(flye_dir: Path) -> tuple[list[Contig], Path | None]:
    info = flye_dir / "assembly_info.txt"
    fasta = flye_dir / "assembly.fasta"
    return (parse_flye_info(info) if info.exists() else [],
            fasta if fasta.exists() else None)


def _has_plasmid(contigs: list[Contig], predicted: int | None) -> bool:
    return bool(predicted) and any(
        c.circular and abs(c.length - predicted) <= _PLASMID_SIZE_TOL * predicted
        for c in contigs)


def parse_flye_info(info_path: Path) -> list[Contig]:
    """Parse Flye's assembly_info.txt (#seq_name length cov. circ. ...)."""
    contigs: list[Contig] = []
    with open(info_path, encoding="utf-8") as fh:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            name, length, cov, circ = parts[0], parts[1], parts[2], parts[3]
            try:
                depth = float(cov)
            except ValueError:
                depth = None
            contigs.append(Contig(name, int(length), circ.strip().upper().startswith("Y"), depth))
    return contigs


def assemble_barcode(
    barcode: str,
    reads_path: Path,
    out_dir: Path,
    *,
    threads: int = 1,
    predicted: int | None = None,
    deconcat_reads: bool = True,
    deconcat_copy_tol: float = 0.15,
    timeout: int = 0,
    flye_max_gb: float = 0.0,
    progress: "BarcodeProgress | None" = None,
    assembler: str = "flye",
    compress: bool = False,
) -> AssembleResult:
    """Assemble one barcode. Flye (``--nano-hq``) by default here; ``assembler="miniasm"``
    (the pipeline's default) or ``"canu"`` routes the assembly through that tool instead,
    returning the same :class:`AssembleResult` shape. ``timeout`` and ``flye_max_gb`` (an
    address-space cap) hold whichever assembler runs to the same caps, the timeout over the
    whole of a miniasm assembly (its three tools share it). *compress* gzips the
    de-concatenated read copy, which is deleted once the assembly is done."""
    if assembler != "flye":
        # Non-Flye primary: reuse the generic (canu/miniasm) path, which already produces the
        # same AssembleResult shape and handles a missing tool as a non-fatal empty result.
        if progress is not None:
            progress.start(barcode, 0)
        res = assemble_barcode_fallback(
            barcode, reads_path, out_dir, assembler,
            threads=threads, predicted=predicted, deconcat_reads=deconcat_reads,
            deconcat_copy_tol=deconcat_copy_tol, timeout=timeout, flye_max_gb=flye_max_gb,
            compress=compress,
        )
        if progress is not None:
            progress.finish()
        return res if res is not None else AssembleResult(barcode, None, [], 0.0, 0)
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    bc_dir = out_dir / barcode
    bc_dir.mkdir(parents=True, exist_ok=True)

    # Read-level de-concatenation: collapse tandem-concatemeric reads to a single
    # monomer before Flye, so a few long tandem reads can't seed a multimer/chimera.
    flye_reads, reads_deconcatenated = _deconcat_copy(
        barcode, reads_path, out_dir, "", predicted if deconcat_reads else None,
        deconcat_copy_tol, compress)
    try:
        contigs, output, out_of_memory = _flye_assemble(
            barcode, flye_reads, out_dir, bc_dir, threads, predicted, timeout, flye_max_gb)
    finally:
        _free_copy(flye_reads, reads_path)
    if out_of_memory and output is None:
        _record_memory_limit(out_dir, barcode, _flye_cap_gb(flye_max_gb))

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return AssembleResult(barcode, output, contigs, elapsed, reads_deconcatenated)


def _deconcat_copy(barcode: str, reads_path: Path, out_dir: Path, tag: str,
                   predicted: int | None, copy_tol: float, compress: bool) -> tuple[Path, int]:
    """``(the reads to assemble, how many were de-concatenated)``: a copy of *reads_path* in
    *out_dir* with its tandem-concatemer reads collapsed to a monomer, so a few long tandem
    reads can't seed a multimer, or *reads_path* itself when no read collapses (most
    subsamples) or there is no *predicted* size. The copy is gzipped when *compress* says so;
    the caller deletes it (:func:`_free_copy`) once the assembly is done."""
    if not predicted:
        return reads_path, 0
    # Classify in one streaming pass first, and only write the copy when something collapses.
    _reads_in, collapsed, bp_removed = count_tandem_reads(
        reads_path, predicted, copy_tol=copy_tol)
    if not collapsed:
        return reads_path, 0
    name = f"{barcode}.{tag}.deconcat" if tag else f"{barcode}.deconcat"
    dc_path = out_dir / (name + (".fastq.gz" if compress else ".fastq"))
    deconcatenate_fastq(reads_path, dc_path, predicted, copy_tol=copy_tol)
    log.info("%s: read-deconcat collapsed %d tandem read(s) (-%d bp)%s",
             barcode, collapsed, bp_removed, f" [{tag}]" if tag else "")
    return dc_path, collapsed


def _free_copy(path: Path, original: Path) -> None:
    """Delete a de-concatenated read copy (not the subsample's own reads)."""
    if path != original:
        try:
            path.unlink()
        except OSError:
            pass


def _flye_assemble(barcode: str, flye_reads: Path, out_dir: Path, bc_dir: Path, threads: int,
                   predicted: int | None, timeout: int, flye_max_gb: float):
    """Flye on *flye_reads* into *bc_dir*, retried with Flye's own minimum overlap when the
    capped one gave no plasmid: ``(contigs, assembly.fasta or None, out of memory?)``."""
    min_overlap = flye_min_overlap(flye_reads, predicted)
    cmd = ["flye", "--nano-hq", str(flye_reads), "--out-dir", str(bc_dir),
           "--threads", str(threads)]
    out_of_memory = _run_flye(
        barcode, cmd + (["--min-overlap", str(min_overlap)] if min_overlap else []),
        timeout, flye_max_gb)
    contigs, output = _flye_outputs(bc_dir)
    if min_overlap and not _has_plasmid(contigs, predicted):
        # the predicted size may be off: try Flye's own overlap, and keep the run that has
        # the plasmid (or, failing that, the only one with anything at all)
        log.info("%s: Flye at --min-overlap %d gave no ~%d bp circle; retrying with Flye's "
                 "own overlap", barcode, min_overlap, predicted)
        own_dir = out_dir / f"{barcode}.flye_own"
        shutil.rmtree(own_dir, ignore_errors=True)
        own_cmd = cmd.copy()
        own_cmd[own_cmd.index("--out-dir") + 1] = str(own_dir)
        out_of_memory = _run_flye(barcode, own_cmd, timeout, flye_max_gb) or out_of_memory
        own_contigs, _own_output = _flye_outputs(own_dir)
        if _has_plasmid(own_contigs, predicted) or (own_contigs and not contigs):
            shutil.rmtree(bc_dir, ignore_errors=True)
            own_dir.rename(bc_dir)
            contigs, output = _flye_outputs(bc_dir)
        else:
            shutil.rmtree(own_dir, ignore_errors=True)
    return contigs, output, out_of_memory


def _record_memory_limit(stage_dir: Path, subassembly: str, cap: float) -> None:
    """Add *subassembly* to the assemble folder's MEMORY_LIMIT_FILE (made on first use)."""
    path = Path(stage_dir) / MEMORY_LIMIT_FILE
    new = not path.exists()
    with open(path, "a", encoding="utf-8") as fh:
        if new:
            fh.write("subassembly\tflye_max_gb\n")
        fh.write(f"{subassembly}\t{cap:g}\n")


def _run_flye(barcode: str, cmd: list[str], timeout: int, flye_max_gb: float) -> bool:
    """Run one Flye assembly, logging a failure; its outputs stay in its --out-dir. Returns
    True when it failed by running out of its memory cap."""
    # Flye stays in the caller's process group (no start_new_session) so the portal's
    # external kill -- force-kill / watchdog reap, which SIGKILLs the RQ work-horse's
    # whole process group -- also reaps Flye; a detached session would let Flye survive
    # and keep burning cores. The per-assembly timeout instead kills only Flye's subtree
    # (flye-modules children) via _kill_proc_tree, which is horse-safe. A pathological
    # input can wedge flye-modules for hours; with no cap it blocks the whole batch (the
    # barcode45 hang). timeout<=0 means no cap (the default, unchanged for CLI users).
    try:
        proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            preexec_fn=_flye_mem_preexec(flye_max_gb),
        )
    except FileNotFoundError as exc:
        raise RuntimeError(
            "'flye' not found on PATH (conda install -c bioconda flye)"
        ) from exc

    try:
        stdout, _ = proc.communicate(timeout=timeout if timeout and timeout > 0 else None)
        returncode = proc.returncode
    except subprocess.TimeoutExpired:
        _kill_proc_tree(proc.pid)                    # kill flye + flye-modules, not the horse
        try:
            stdout, _ = proc.communicate(timeout=30)   # bounded: a wedged pipe must not hang us
        except subprocess.TimeoutExpired:
            stdout = ""
        returncode = -1
        log.warning("%s: Flye exceeded the %ds timeout; killed and treating as no-assembly "
                    "(the adaptive loop moves on to the next subsample / fallback).",
                    barcode, timeout)

    if returncode != 0:
        cap = _flye_cap_gb(flye_max_gb)
        if cap and _ran_out_of_memory(stdout, Path(cmd[cmd.index("--out-dir") + 1])):
            log.warning("%s: Flye ran out of its %g GB memory limit (flye_max_gb) and stopped; "
                        "treating as no-assembly", barcode, cap)
            return True
        log.warning(
            "%s: Flye failed (exit %d): %s", barcode, returncode,
            _flye_error(stdout),
        )
    return False


def assemble_barcode_fallback(
    barcode: str,
    reads_path: Path,
    out_dir: Path,
    assembler: str = "miniasm",
    *,
    threads: int = 1,
    predicted: int | None = None,
    deconcat_reads: bool = True,
    deconcat_copy_tol: float = 0.15,
    timeout: int = 0,
    flye_max_gb: float = 0.0,
    compress: bool = False,
) -> "AssembleResult | None":
    """Assemble one subsample with a non-Flye assembler, or with Flye as the fallback.

    Runs both as the primary assembler (miniasm, the default, or Canu) and as the fallback
    after the primary conflicted. ``miniasm`` (miniasm + minipolish), ``canu`` and ``flye``
    are implemented. Returns an :class:`AssembleResult` in the *same shape* as
    :func:`assemble_barcode` (so the downstream de-concat -> reconcile path consumes it
    unchanged), or ``None`` if the assembler is unknown/unavailable or produced no usable
    contig. Missing tools are non-fatal: the caller keeps the original result.

    ``flye`` here is the inverted arrangement: a cheap overlap assembler runs first and
    Flye's repeat graph is paid for only on the barcodes where the cheap one disagreed
    with the read-length size prior, which is exactly where an overlap assembler collapses
    a repeat. ``timeout`` and ``flye_max_gb`` hold miniasm and Flye to the same per-assembly
    caps (0 = miniasm's own fallback timeout and no memory cap); a miniasm assembly's three
    tools share the one timeout. *compress* gzips the de-concatenated read copy, which is
    deleted once the assembly is done.
    """
    if assembler == "flye":
        res = assemble_barcode(
            barcode, reads_path, out_dir, threads=threads, predicted=predicted,
            deconcat_reads=deconcat_reads, deconcat_copy_tol=deconcat_copy_tol,
            timeout=timeout, flye_max_gb=flye_max_gb, assembler="flye", compress=compress,
        )
        return res if res.output is not None else None
    if assembler not in ("miniasm", "canu"):
        log.warning("%s: unknown assembler %r; skipping", barcode, assembler)
        return None

    start = time.perf_counter()
    bc_dir = out_dir / barcode
    bc_dir.mkdir(parents=True, exist_ok=True)

    # Same read-level de-concatenation Flye gets (miniasm is overlap-layout, so a few long
    # tandem reads seed a multimer just as easily).
    asm_reads, reads_deconcatenated = _deconcat_copy(
        barcode, reads_path, out_dir, assembler, predicted if deconcat_reads else None,
        deconcat_copy_tol, compress)
    try:
        if assembler == "canu":
            contigs, seqs = canu_assemble(
                asm_reads, bc_dir, barcode,
                genome_size=predicted or 0, threads=threads,
                timeout=timeout or None, max_gb=flye_max_gb,
            )
        else:
            contigs, seqs = miniasm_minipolish_assemble(
                asm_reads, bc_dir, barcode, threads=threads, predicted=predicted,
                timeout=timeout or None, max_gb=flye_max_gb,
            )
    finally:
        _free_copy(asm_reads, reads_path)

    fasta = bc_dir / "assembly.fasta"
    output = None
    if contigs and any(seqs.values()):
        write_fasta(fasta, seqs)
        output = fasta if fasta.exists() else None

    elapsed = time.perf_counter() - start
    return AssembleResult(barcode, output, contigs, elapsed, reads_deconcatenated)


def _assemble_worker(task) -> AssembleResult:
    (barcode, reads_path, out_dir, threads, predicted,
     deconcat_reads, copy_tol, timeout, flye_max_gb) = task
    return assemble_barcode(
        barcode, reads_path, out_dir, threads=threads, predicted=predicted,
        deconcat_reads=deconcat_reads, deconcat_copy_tol=copy_tol,
        timeout=timeout, flye_max_gb=flye_max_gb, progress=None,
    )


def write_summary(path: Path, results: list[AssembleResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tn_contigs\tlength\tcircular\n")
        for r in results:
            length = "" if r.length is None else str(r.length)
            fh.write(f"{r.barcode}\t{r.n_contigs}\t{length}\t{'yes' if r.circular else 'no'}\n")


def run(
    reads_dir: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    threads: int = 1,
    sizes: dict[str, int | None] | None = None,
    deconcat_reads: bool = True,
    deconcat_copy_tol: float = 0.15,
    timeout: int = 0,
    flye_max_gb: float = 0.0,
    progress: "BarcodeProgress | None" = None,
) -> list[AssembleResult]:
    """Assemble every per-barcode FASTQ in *reads_dir* with Flye.

    If *sizes* (barcode -> predicted monomer size) is given and *deconcat_reads*
    is set, each subsample's reads are monomerised (tandem-concatemer reads
    collapsed) before Flye. *timeout* (seconds, 0 = none) and *flye_max_gb* (address-space
    cap, 0 = none) hold each assembly as they do in the pipeline.
    """
    reads_dir = Path(reads_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    files = find_barcode_files(reads_dir)
    if not files:
        raise FileNotFoundError(f"No FASTQ files found in {reads_dir}.")

    output_dir.mkdir(parents=True, exist_ok=True)
    tasks = [
        (bc, path, output_dir, threads,
         (sizes.get(base_barcode(bc)) if sizes else None),
         deconcat_reads, deconcat_copy_tol, timeout, flye_max_gb)
        for bc, path in files
    ]

    results: list[AssembleResult] = []
    if processes == 1:
        for bc, path, od, th, predicted, dc, ct, to, gb in tasks:
            results.append(assemble_barcode(
                bc, path, od, threads=th, predicted=predicted, deconcat_reads=dc,
                deconcat_copy_tol=ct, timeout=to, flye_max_gb=gb, progress=progress,
            ))
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_assemble_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results

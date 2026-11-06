"""Shared assembly helpers.

Overlap-layout assembly via minimap2 all-vs-all overlaps + miniasm, base-polished
by minipolish: the primary assembler of the `assemble` stage since 1.2 (miniasm
circularises tandem-repeat plasmids that Flye collapses), run through
``steps.assemble.assemble_barcode_fallback``, the path every non-Flye assembler takes.
Flye is the fallback after a size conflict; Canu is selectable.

``minimap2``, ``miniasm`` and ``minipolish`` are subprocesses and must be on PATH:
``conda install -c bioconda minimap2 miniasm minipolish``.
"""

from __future__ import annotations

import logging
import os
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)


@dataclass
class Contig:
    name: str
    length: int
    circular: bool
    depth: float | None = None      # read depth the assembler reports (None = unknown)


def _fallback_timeout() -> float | None:
    """Seconds after which a miniasm or Canu assembly is killed when no per-assembly timeout
    was passed (the configured one, 600 s by default, otherwise holds it), or None for no cap.

    A pathological subsample can wedge minimap2, miniasm, minipolish or Canu for hours and
    block the whole batch. Defaults to 1800 s, which only fires on an assembly that has
    already wedged well past any real runtime; on a timeout the running tool's whole process
    tree is killed and the assembly counts as failed (empty), so the adaptive loop moves on to
    the next subsample or the fallback assembler. PLASVALIDATE_FALLBACK_TIMEOUT overrides it;
    0 disables the cap.
    """
    try:
        secs = float(os.environ.get("PLASVALIDATE_FALLBACK_TIMEOUT", "1800") or "0")
    except ValueError:
        return 1800.0
    return secs if secs > 0 else None


class ToolTimeout(RuntimeError):
    """A tool ran out of the time it was given and was killed with everything it started."""


def run_tool(cmd: list[str], stdout, *, timeout: float | None = None,
             max_gb: float = 0.0) -> None:
    """Run a subprocess, raising a clear error if the binary is missing.

    stderr is captured and surfaced in the raised error (never discarded) so a non-zero exit is
    diagnosable; the timeout kills a runaway tool AND its children (subprocess's own timeout
    kills only the direct child, leaving e.g. minimap2 running). *timeout* (seconds) is what
    the caller has left of its assembly's cap (one budget for all of an assembly's tools, see
    :func:`miniasm_minipolish_assemble`); without one the fallback timeout applies. *max_gb*
    caps the tool's address space, as Flye's is. A missing binary, a timeout
    (:class:`ToolTimeout`) and a non-zero exit are all raised as RuntimeError, which every
    caller already treats as a failed (empty) assembly.
    """
    from .steps.assemble import _flye_mem_preexec, _kill_proc_tree

    try:
        proc = subprocess.Popen(cmd, stdout=stdout, stderr=subprocess.PIPE,
                                preexec_fn=_flye_mem_preexec(max_gb))
    except FileNotFoundError as exc:
        raise RuntimeError(
            f"'{cmd[0]}' not found on PATH (conda install -c bioconda {cmd[0]})"
        ) from exc

    timeout = timeout if timeout else _fallback_timeout()
    try:
        _out, err = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        _kill_proc_tree(proc.pid)
        try:
            proc.communicate(timeout=30)
        except subprocess.TimeoutExpired:
            pass
        raise ToolTimeout(
            f"'{cmd[0]}' ran out of the assembly's timeout ({timeout:.0f}s left); killed"
        ) from None

    if proc.returncode != 0:
        text = err.decode("utf-8", "replace") if isinstance(err, bytes) else (err or "")
        tail = " | ".join(text.splitlines()[-3:]) or "(no stderr)"
        raise RuntimeError(f"'{cmd[0]}' failed (exit {proc.returncode}): {tail}")


def parse_gfa(gfa_path: Path) -> tuple[list[Contig], dict[str, str]]:
    """Parse a miniasm GFA into (contigs, {name: sequence}).

    Circularity heuristic: miniasm emits a self-referential ``L`` (link) line for
    a circular unitig, so a contig linked to itself is reported circular.
    """
    lengths: dict[str, int] = {}
    seqs: dict[str, str] = {}
    depths: dict[str, float] = {}
    self_links: set[str] = set()

    with open(gfa_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("S\t"):
                parts = line.rstrip("\n").split("\t")
                name, seq = parts[1], parts[2]
                for tag in parts[3:]:
                    if tag.startswith("dp:f:"):          # minipolish's read depth
                        try:
                            depths[name] = float(tag[5:])
                        except ValueError:
                            pass
                if seq and seq != "*":
                    lengths[name] = len(seq)
                    seqs[name] = seq
                else:
                    ln = 0
                    for tag in parts[3:]:
                        if tag.startswith("LN:i:"):
                            ln = int(tag[5:])
                    lengths[name] = ln
                    seqs[name] = ""
            elif line.startswith("L\t"):
                parts = line.split("\t")
                if len(parts) >= 4 and parts[1] == parts[3]:
                    self_links.add(parts[1])

    contigs = [Contig(n, length, n in self_links, depths.get(n)) for n, length in lengths.items()]
    return contigs, seqs


def write_fasta(path: Path, seqs: dict[str, str]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in seqs.items():
            if not seq:
                continue
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


# miniasm's defaults for the minimum overlap (-o) and minimum span (-s). A plasmid shorter
# than about twice this cannot give many overlaps that long: on the benchmark's 2.2 kb clones
# 12 of 36 subsamples produced no contig and none came out circular at the design length,
# against 36 of 36 exact with both scaled to half the predicted size.
_MINIASM_DEFAULT_OVERLAP = 2000

# A read holding a long simple repeat (a unit of 1-6 bp, e.g. a 4.8 kb (AG)n tail, a basecalling
# artefact) overlaps ITSELF at every shift of the unit: minimap2 -X drops only the main
# diagonal, so all-vs-all chains and aligns each shifted copy, quadratic in the run's length
# (FBC27737 barcode56: one 8 kb read with a 4.8 kb (AG)n took 79 CPU-s of minimap2 against
# 0.6 s for each other subsample). Such runs are written as N in a copy of the reads used for
# the overlap step only; miniasm and minipolish still read the original reads, and an
# N-masked run keeps every coordinate of the overlaps. PLASVALIDATE_AVA_MASK=0 turns it off.
_AVA_MASK_ENV = "PLASVALIDATE_AVA_MASK"
_AVA_MASK_MIN_RUN = 500          # bp of an exact run of the unit
_AVA_MASK_MAX_UNIT = 6
# The guard: a plasmid that really carries a long simple repeat must keep its overlaps through
# it, so a unit length is never masked when GUARD_SHARE of the subsample's reads carry
# GUARD_STRETCH bp or more of sequence with that period (GUARD_MATCH of the bases in every
# GUARD_WINDOW equal to the base one unit on, so that sequencing errors in a real repeat, which
# keep most of its reads from holding an exact 500 bp run, don't hide it from the guard).
# A plasmid's own repeat is in every read that covers it, so in most of a subsample; an
# artefact tail is in one read or two.
_AVA_GUARD_SHARE = 0.2
_AVA_GUARD_STRETCH = 300
_AVA_GUARD_MATCH = 0.8
_AVA_GUARD_WINDOW = 50


def _codes(seq: str):
    import numpy as np

    return np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)


def _simple_repeat_spans(seq: str, min_run: int = _AVA_MASK_MIN_RUN
                         ) -> list[tuple[int, int, int]]:
    """``(start, end, unit)`` of each run in *seq* where a unit of 1-6 bp repeats exactly for
    at least *min_run* bp, overlapping runs merged (*unit* is the shortest that gave one)."""
    import numpy as np

    if len(seq) < min_run:
        return []
    a = _codes(seq)
    spans = []
    for p in range(1, _AVA_MASK_MAX_UNIT + 1):
        eq = np.zeros(len(a) - p + 2, dtype=np.int8)
        eq[1:-1] = a[p:] == a[:-p]
        d = np.diff(eq)
        starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        for s, e in zip(starts, ends):          # a[s:e+p] repeats with period p
            if e + p - s >= min_run:
                spans.append((int(s), int(e + p), p))
    spans.sort()
    merged: list[tuple[int, int, int]] = []
    for s, e, p in spans:
        if merged and s <= merged[-1][1]:
            ms, me, mp = merged[-1]
            merged[-1] = (ms, max(me, e), min(mp, p))
        else:
            merged.append((s, e, p))
    return merged


def _periodic_stretch(seq: str, unit: int) -> int:
    """Length (bp) of the longest stretch of *seq* with period *unit*, sequencing errors
    allowed: in every _AVA_GUARD_WINDOW bp of it, _AVA_GUARD_MATCH of the bases equal the base
    *unit* on. 0 when there is none."""
    import numpy as np

    w = _AVA_GUARD_WINDOW
    if len(seq) < w + unit:
        return 0
    a = _codes(seq)
    m = np.concatenate(([0], np.cumsum(a[unit:] == a[:-unit], dtype=np.int32)))
    ok = np.zeros(len(m) - w + 2, dtype=np.int8)
    ok[1:-1] = (m[w:] - m[:-w]) >= _AVA_GUARD_MATCH * w
    d = np.diff(ok)
    starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    if not len(starts):
        return 0
    return int((ends - starts).max()) + w + unit - 1


def _plasmid_units(seqs: list[str], units: set[int]) -> set[int]:
    """Those of *units* that the plasmid itself carries, by the guard (_AVA_GUARD_SHARE)."""
    carried = set()
    for p in sorted(units):
        n = sum(1 for s in seqs if _periodic_stretch(s, p) >= _AVA_GUARD_STRETCH)
        if seqs and n >= _AVA_GUARD_SHARE * len(seqs):
            carried.add(p)
    return carried


def _ava_reads(reads_path: Path, workdir: Path, name: str) -> Path | None:
    """A copy of *reads_path* with its long simple-repeat runs as N, for the all-vs-all
    overlaps only, or None to use the original: when no read has such a run, when the guard
    says the plasmid carries the repeat, or when the reads can't be read whole."""
    from .fastq import FastqRecord, iter_records, write_record

    too_long: list[int] = []
    try:
        records = list(iter_records(reads_path, too_long=too_long))
    except (OSError, ValueError):
        return None              # unreadable: minimap2 meets the same file and says why
    if too_long:
        return None              # a read iter_records passes over would go missing
    found = {}
    for i, rec in enumerate(records):
        spans = _simple_repeat_spans(rec.seq)
        if spans:
            found[i] = spans
    if not found:
        return None
    units = {p for spans in found.values() for _s, _e, p in spans}
    kept = _plasmid_units([rec.seq for rec in records], units)
    if kept:
        log.info("%s: %d%% or more of the reads carry a simple repeat of unit %s bp, taken to "
                 "be the plasmid's own: not masked for the overlaps", name,
                 round(100 * _AVA_GUARD_SHARE), ",".join(map(str, sorted(kept))))
    masked = {}
    for i, spans in found.items():
        spans = [(s, e) for s, e, p in spans if p not in kept]
        if spans:
            seq = records[i].seq
            parts, at = [], 0
            for s, e in spans:
                parts += [seq[at:s], "N" * (e - s)]
                at = e
            parts.append(seq[at:])
            masked[i] = "".join(parts)
    if not masked:
        return None
    out = workdir / f"{name}.ava_masked.fastq"
    with open(out, "w", encoding="utf-8") as fh:
        for i, rec in enumerate(records):
            if i in masked:
                rec = FastqRecord(rec.header, masked[i], rec.plus, rec.qual)
            write_record(fh, rec)
    log.info("%s: %d read(s) with a simple repeat of %d bp or more masked for the overlaps",
             name, len(masked), _AVA_MASK_MIN_RUN)
    return out


def miniasm_minipolish_assemble(
    reads_path: Path, workdir: Path, name: str, *, threads: int = 1,
    predicted: int | None = None, timeout: float | None = None, max_gb: float = 0.0,
) -> tuple[list[Contig], dict[str, str]]:
    """Overlap-layout assembly (minimap2 -> miniasm) base-polished by minipolish/racon.

    The primary assembler of the adaptive pipeline (since 1.2): miniasm circularises
    tandem-repeat plasmids where Flye collapses them, and minipolish corrects the raw unitig
    sequence. Returns ``(contigs, seqs)``; **empty** if a required tool is missing or the
    assembly fails or runs out of time, which the adaptive loop counts as a subsample with no
    assembly. If minipolish alone fails (racon gives no output for a segment, or it runs out
    of time) the raw miniasm graph is used (Medaka polishes downstream regardless).

    *timeout* (seconds; None = the fallback timeout) is ONE budget for the whole assembly,
    shared by minimap2, miniasm and minipolish: each gets what is left of it, so an assembly
    is killed at *timeout*, not at three times it. *max_gb* caps each tool's address space.
    Long simple repeats are masked in the overlap step's copy of the reads (_ava_reads).
    """
    workdir.mkdir(parents=True, exist_ok=True)
    paf = workdir / f"{name}.ovlp.paf"
    gfa = workdir / f"{name}.gfa"
    polished = workdir / f"{name}.polished.gfa"

    contigs: list[Contig] = []
    seqs: dict[str, str] = {}
    budget = timeout if timeout else _fallback_timeout()
    deadline = None if budget is None else time.monotonic() + budget

    def caps() -> dict:
        """What the next tool gets: the rest of the assembly's budget, and the memory cap."""
        if deadline is None:
            return {"timeout": None, "max_gb": max_gb}
        left = deadline - time.monotonic()
        if left <= 0:
            raise ToolTimeout(f"no time left of the assembly's {budget:g}s timeout")
        return {"timeout": left, "max_gb": max_gb}

    span = []
    if predicted and predicted // 2 < _MINIASM_DEFAULT_OVERLAP:
        span = ["-s", str(predicted // 2), "-o", str(predicted // 2)]
    try:
        ava = (_ava_reads(reads_path, workdir, name)
               if os.environ.get(_AVA_MASK_ENV, "1") != "0" else None)
        try:
            ava_in = str(ava or reads_path)
            with open(paf, "wb") as pafout:
                run_tool(["minimap2", "-x", "ava-ont", "-t", str(threads), ava_in, ava_in],
                         pafout, **caps())
        finally:
            if ava is not None:
                ava.unlink(missing_ok=True)
        with open(gfa, "w") as gfaout:
            run_tool(["miniasm", *span, "-f", str(reads_path), str(paf)], gfaout, **caps())
        if gfa.stat().st_size == 0:
            return [], {}          # no overlaps -> empty graph; nothing to polish
        src = gfa
        try:
            with open(polished, "w") as polout:
                run_tool(["minipolish", "-t", str(threads),
                          str(reads_path), str(gfa)], polout, **caps())
            if polished.stat().st_size > 0:
                src = polished
        except (RuntimeError, subprocess.CalledProcessError) as exc:
            log.warning("%s: minipolish failed (%s); using the raw miniasm graph", name, exc)
        contigs, seqs = parse_gfa(src)
    except (RuntimeError, subprocess.CalledProcessError) as exc:
        if isinstance(exc, ToolTimeout):
            log.warning("%s: miniasm assembly ran out of its %gs timeout: %s", name, budget, exc)
        else:
            log.warning("%s: miniasm assembly failed: %s", name, exc)
    finally:
        try:
            paf.unlink()
        except OSError:
            pass

    return contigs, seqs


def _parse_canu_contigs(fasta_path: Path) -> tuple[list[Contig], dict[str, str]]:
    """Parse a canu ``*.contigs.fasta`` into ``(contigs, {name: sequence})``.

    Canu records length and circularity in each FASTA header, e.g.
    ``>tig00000001 len=6361 reads=1200 class=contig ... suggestCircular=yes``, so
    circularity comes from ``suggestCircular=yes`` and length from ``len=`` (falling
    back to the sequence length).
    """
    seqs: dict[str, str] = {}
    header_len: dict[str, int] = {}
    circular: dict[str, bool] = {}
    name: str | None = None
    with open(fasta_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                fields = line[1:].split()
                name = fields[0]
                seqs[name] = ""
                header_len[name] = 0
                circular[name] = False
                for tok in fields[1:]:
                    if tok.startswith("len="):
                        try:
                            header_len[name] = int(tok[4:])
                        except ValueError:
                            pass
                    elif tok == "suggestCircular=yes":
                        circular[name] = True
            elif name is not None:
                seqs[name] += line.strip()

    contigs = [Contig(n, header_len[n] or len(seqs[n]), circular[n]) for n in seqs]
    return contigs, seqs


def canu_assemble(
    reads_path: Path, workdir: Path, name: str, *,
    genome_size: int, threads: int = 1, fast: bool = True,
    timeout: float | None = None, max_gb: float = 0.0,
) -> tuple[list[Contig], dict[str, str]]:
    """Assemble one read set with Canu, an alternative to miniasm.

    Canu is the other assembler EPI2ME ``wf-clone-validation`` offers; like miniasm it
    circularises small plasmids that Flye can collapse. Returns ``(contigs, seqs)`` in
    the same shape as :func:`miniasm_minipolish_assemble`, and is **empty** if canu is
    missing or fails, which the caller counts as a subsample with no assembly (a missing
    tool is non-fatal). ``genome_size`` (bp, the pipeline's predicted plasmid length) sets
    canu's ``genomeSize``; the low-coverage guards let canu run on a single
    high-coverage plasmid subsample without aborting.

    ``canu`` must be on PATH (``conda install -c bioconda canu``). *timeout* holds it to
    the same per-assembly limit as the other assemblers; *max_gb* goes to canu's own
    ``maxMemory`` (an address-space limit breaks its Java stages, which reserve far more
    than they use).
    """
    if not genome_size or genome_size <= 0:
        log.warning("%s: canu needs a genome size; none available, skipping", name)
        return [], {}

    workdir.mkdir(parents=True, exist_ok=True)
    out = workdir / f"canu_{name}"
    cmd = [
        "canu",
        "-p", name,
        "-d", str(out),
        f"-maxThreads={threads}",
        f"genomeSize={genome_size}",
        # A single plasmid subsample is deliberately high-coverage, so switch off canu's
        # default low-coverage guards that would otherwise abort a small assembly.
        "minInputCoverage=0",
        "stopOnLowCoverage=0",
        "useGrid=false",
    ]
    if fast:
        cmd.append("-fast")
    if max_gb and max_gb > 0:
        cmd.append(f"maxMemory={max_gb:g}g")
    cmd += ["-nanopore", str(reads_path)]

    contigs: list[Contig] = []
    seqs: dict[str, str] = {}
    try:
        run_tool(cmd, subprocess.DEVNULL, timeout=timeout)
        contigs_fa = out / f"{name}.contigs.fasta"
        if contigs_fa.exists() and contigs_fa.stat().st_size > 0:
            contigs, seqs = _parse_canu_contigs(contigs_fa)
    except (RuntimeError, subprocess.CalledProcessError) as exc:
        log.warning("%s: canu assembly failed: %s", name, exc)
    return contigs, seqs

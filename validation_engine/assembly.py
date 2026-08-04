"""Shared assembly helpers.

Overlap-layout assembly via minimap2 all-vs-all overlaps + miniasm, base-polished
by minipolish. Used by the fallback path in the `assemble` stage
(``steps.assemble.assemble_barcode_fallback``), which retries a barcode with this
non-Flye assembler when the primary Flye assembly is unsatisfactory — miniasm
circularises tandem-repeat plasmids that Flye collapses. The primary `assemble`
pass uses Flye.

``minimap2``, ``miniasm`` and ``minipolish`` are subprocesses and must be on PATH:
``conda install -c bioconda minimap2 miniasm minipolish``.
"""

from __future__ import annotations

import logging
import subprocess
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)


@dataclass
class Contig:
    name: str
    length: int
    circular: bool


def run_tool(cmd: list[str], stdout) -> None:
    """Run a subprocess, raising a clear error if the binary is missing."""
    try:
        subprocess.run(cmd, stdout=stdout, stderr=subprocess.DEVNULL, check=True)
    except FileNotFoundError as exc:
        raise RuntimeError(
            f"'{cmd[0]}' not found on PATH (conda install -c bioconda {cmd[0]})"
        ) from exc


def parse_gfa(gfa_path: Path) -> tuple[list[Contig], dict[str, str]]:
    """Parse a miniasm GFA into (contigs, {name: sequence}).

    Circularity heuristic: miniasm emits a self-referential ``L`` (link) line for
    a circular unitig, so a contig linked to itself is reported circular.
    """
    lengths: dict[str, int] = {}
    seqs: dict[str, str] = {}
    self_links: set[str] = set()

    with open(gfa_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("S\t"):
                parts = line.rstrip("\n").split("\t")
                name, seq = parts[1], parts[2]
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

    contigs = [Contig(n, length, n in self_links) for n, length in lengths.items()]
    return contigs, seqs


def write_fasta(path: Path, seqs: dict[str, str]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in seqs.items():
            if not seq:
                continue
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


def miniasm_minipolish_assemble(
    reads_path: Path, workdir: Path, name: str, *, threads: int = 1
) -> tuple[list[Contig], dict[str, str]]:
    """Overlap-layout assembly (minimap2 -> miniasm) base-polished by minipolish/racon.

    The lean **fallback** assembler for the adaptive pipeline (Feature 01): miniasm
    circularises tandem-repeat plasmids where Flye collapses them, and minipolish
    corrects the raw unitig sequence. Returns ``(contigs, seqs)``; **empty** if any
    required tool is missing or assembly fails — the fallback is optional, so a missing
    tool is non-fatal and the caller keeps the original Flye result. If minipolish alone
    is unavailable the raw miniasm graph is used (Medaka polishes downstream regardless).
    """
    workdir.mkdir(parents=True, exist_ok=True)
    paf = workdir / f"{name}.ovlp.paf"
    gfa = workdir / f"{name}.gfa"
    polished = workdir / f"{name}.polished.gfa"

    contigs: list[Contig] = []
    seqs: dict[str, str] = {}
    try:
        with open(paf, "wb") as pafout:
            run_tool(["minimap2", "-x", "ava-ont", "-t", str(threads),
                      str(reads_path), str(reads_path)], pafout)
        with open(gfa, "w") as gfaout:
            run_tool(["miniasm", "-f", str(reads_path), str(paf)], gfaout)
        if gfa.stat().st_size == 0:
            return [], {}          # no overlaps -> empty graph; nothing to polish
        src = gfa
        try:
            with open(polished, "w") as polout:
                run_tool(["minipolish", "-t", str(threads),
                          str(reads_path), str(gfa)], polout)
            if polished.stat().st_size > 0:
                src = polished
        except (RuntimeError, subprocess.CalledProcessError) as exc:
            log.warning("%s: minipolish unavailable/failed (%s); using raw miniasm graph",
                        name, exc)
        contigs, seqs = parse_gfa(src)
    except (RuntimeError, subprocess.CalledProcessError) as exc:
        log.warning("%s: miniasm fallback assembly failed: %s", name, exc)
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
) -> tuple[list[Contig], dict[str, str]]:
    """Assemble one read set with Canu, an alternative to the miniasm fallback.

    Canu is the other assembler EPI2ME ``wf-clone-validation`` offers; like miniasm it
    circularises small plasmids that Flye can collapse. Returns ``(contigs, seqs)`` in
    the same shape as :func:`miniasm_minipolish_assemble`, and is **empty** if canu is
    missing or fails, so the optional fallback stays non-fatal and the caller keeps
    Flye's result. ``genome_size`` (bp, the pipeline's predicted plasmid length) sets
    canu's ``genomeSize``; the low-coverage guards let canu run on a single
    high-coverage plasmid subsample without aborting.

    ``canu`` must be on PATH (``conda install -c bioconda canu``).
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
    cmd += ["-nanopore", str(reads_path)]

    contigs: list[Contig] = []
    seqs: dict[str, str] = {}
    try:
        run_tool(cmd, subprocess.DEVNULL)
        contigs_fa = out / f"{name}.contigs.fasta"
        if contigs_fa.exists() and contigs_fa.stat().st_size > 0:
            contigs, seqs = _parse_canu_contigs(contigs_fa)
    except (RuntimeError, subprocess.CalledProcessError) as exc:
        log.warning("%s: canu fallback assembly failed: %s", name, exc)
    return contigs, seqs

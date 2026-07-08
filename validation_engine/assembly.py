"""Shared assembly helpers.

Overlap-layout assembly via minimap2 all-vs-all overlaps + miniasm. Used by the
rough `predict` pass (quick length estimate). The refined `assemble` stage uses
Flye instead.

``minimap2`` and ``miniasm`` are subprocesses and must be on PATH:
``conda install -c bioconda minimap2 miniasm``.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path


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
            f"'{cmd[0]}' not found on PATH (conda install -c bioconda minimap2 miniasm flye)"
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


def miniasm_assemble(
    reads_path: Path, workdir: Path, name: str, *, threads: int = 1
) -> tuple[list[Contig], dict[str, str]]:
    """Rough overlap-layout assembly of *reads_path*; returns (contigs, seqs)."""
    workdir.mkdir(parents=True, exist_ok=True)
    paf = workdir / f"{name}.ovlp.paf"
    gfa = workdir / f"{name}.gfa"

    contigs: list[Contig] = []
    seqs: dict[str, str] = {}
    try:
        with open(paf, "wb") as pafout:
            run_tool(["minimap2", "-x", "ava-ont", "-t", str(threads),
                      str(reads_path), str(reads_path)], pafout)
        with open(gfa, "w") as gfaout:
            run_tool(["miniasm", "-f", str(reads_path), str(paf)], gfaout)
        contigs, seqs = parse_gfa(gfa)
    except subprocess.CalledProcessError:
        pass  # assembly failed for this barcode; caller sees empty contigs
    finally:
        try:
            paf.unlink()
        except OSError:
            pass

    return contigs, seqs

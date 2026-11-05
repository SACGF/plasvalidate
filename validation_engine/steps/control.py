"""A blank well: the sample sheet's ``type`` says negative_control or no_template_control.

A blank should come back empty, and every barcode used to be judged as a sample: a clean blank
failed as "no sequence", like a failed sample, and a contaminated one could assemble someone
else's plasmid and pass. A blank is not assembled. Its reads are counted, and its reads of
1 kb or more (at most ``MAX_KEPT``, the lowest in hash order, so the same reads in any file
order give the same set) are kept in ``14_heterogeneity`` for the run-level pass
(``crosscheck``), which matches them against every plasmid the run delivered and gives the
blank its verdict (``crosscheck.control_verdict``). The reads that map to E. coli are counted,
so a blank whose reads match none of the run's plasmids can say how many are host DNA.
"""

from __future__ import annotations

import heapq
from dataclasses import dataclass
from pathlib import Path

from .. import crosscheck
from ..fastq import iter_records, read_hash

SUMMARY_FILENAME = "control_summary.tsv"
MIN_READ_LEN = 1000          # shorter reads say little about which plasmid they are
MAX_KEPT = 2000              # far past the contamination line: more reads change nothing


@dataclass
class ControlResult:
    barcode: str
    reads: int = 0               # every read that passed trim
    reads_long: int = 0          # of them, 1 kb or more
    reads_kept: int = 0          # handed to the run-level pass
    reads_ecoli: int = 0         # of the reads of 1 kb or more, those that map to E. coli


def _ecoli_aligner(ecoli_fasta: str | None):
    if not ecoli_fasta or not Path(ecoli_fasta).is_file():
        return None
    from .heterogeneity import _genome_aligner
    return _genome_aligner(str(ecoli_fasta))


def run(barcode: str, reads_path: Path | None, out_dir: Path, *,
        ecoli_fasta: str | None = None) -> ControlResult:
    """Count *barcode*'s reads, keep its reads of 1 kb or more for the run-level pass in
    *out_dir*, and write its summary there. With *ecoli_fasta*, the reads of 1 kb or more
    that map to it (half the read aligned at 80% identity or more) are counted."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    res = ControlResult(barcode)
    eco = _ecoli_aligner(ecoli_fasta) if reads_path is not None else None
    heap: list[tuple[float, str]] = []      # the MAX_KEPT lowest hashes, as (-hash, read)
    buf = None
    if eco is not None:
        import mappy  # lazy - worker env only
        buf = mappy.ThreadBuffer()          # one for every read (map() makes one per call without)
    if reads_path is not None and Path(reads_path).is_file():
        for rec in iter_records(reads_path):
            res.reads += 1
            if len(rec.seq) >= MIN_READ_LEN:
                res.reads_long += 1
                if eco is not None and any(
                        (h.q_en - h.q_st) >= 0.5 * len(rec.seq) and h.mlen >= 0.8 * h.blen
                        for h in eco.map(rec.seq, buf=buf)):
                    res.reads_ecoli += 1
                item = (-read_hash(rec), rec.seq.upper())
                if len(heap) < MAX_KEPT:
                    heapq.heappush(heap, item)
                elif item[0] > heap[0][0]:
                    heapq.heapreplace(heap, item)
    kept = [seq for _, seq in sorted(heap, reverse=True)]
    res.reads_kept = len(kept)
    crosscheck.write_sample(out_dir, barcode, kept, unexplained=res.reads_long,
                            informative=res.reads_long, control=True, ecoli=res.reads_ecoli)
    write_summary(out_dir / SUMMARY_FILENAME, [res])
    return res


_COLUMNS = ["barcode", "reads", "reads_long", "reads_kept", "reads_ecoli"]


def write_summary(path: Path, results: list[ControlResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_COLUMNS) + "\n")
        for r in results:
            fh.write(f"{r.barcode}\t{r.reads}\t{r.reads_long}\t{r.reads_kept}\t"
                     f"{r.reads_ecoli}\n")


def read_summary(path: Path) -> dict[str, ControlResult]:
    """``{barcode: ControlResult}`` from a (merged) summary; {} when there is none."""
    path = Path(path)
    if not path.is_file():
        return {}
    lines = path.read_text(encoding="utf-8").splitlines()
    out = {}
    for ln in lines[1:]:
        row = ln.split("\t")
        if len(row) >= 4 and row[0]:
            out[row[0]] = ControlResult(row[0], int(row[1]), int(row[2]), int(row[3]),
                                        int(row[4]) if len(row) > 4 and row[4] else 0)
    return out

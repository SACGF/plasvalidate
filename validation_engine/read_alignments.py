"""Each sample's reads as aligned to its delivered sequence, kept as long as its results (#7).

The support step measures, read by read, the length of the stretch each difference from the
design sits in (``indel_runs.tsv``) and of every run of 6 or more of one base
(``homopolymers.tsv``). A design given after the run, or a second clone in Compare, brings
other insertions and deletions, and the reads are gone by then. So the support step also
writes where each read it piled up aligned (``13_support/<barcode>.read_alignments.tsv.gz``,
kept in the deliverables' ``support/``): its start on the doubled sequence, its strand and its
CIGAR, no bases. That is all the run-length measure reads (the read bases between the bases
either side of a stretch), so any stretch can be measured afterwards from the same reads, the
same way: the share comes out as it would have had the design been given with the run.

A sample run before it was kept has no file: its insertions and deletions outside a measured
run keep no read share ("-").
"""

from __future__ import annotations

import re
import zlib
from array import array
from bisect import bisect_right
from collections import Counter
from pathlib import Path

from .fastq import ZLIB_ERRORS, gzip_open

SUFFIX = "read_alignments.tsv.gz"
# With an uncapped pileup (--support-max-depth 0) only this many x are kept (the read checks'
# depth), so a 20,000x sample's file stays the size of a 2,000x one's.
KEEP_DEPTH = 2000.0
_MAGIC = "#plasvalidate read alignments"
_CIGAR = re.compile(r"(\d+)([MIDN])")
_OPS = "MIDN"                       # mappy's cigar op codes 0-3


def checksum(seq: str) -> str:
    """The delivered sequence's CRC-32 (hex), so a file is never read against another one."""
    return f"{zlib.crc32(seq.upper().encode('ascii', 'replace')):08x}"


def cigar_text(cigar) -> str:
    """mappy's ``[[length, op], ...]`` as SAM text ("120M2I30M")."""
    return "".join(f"{n}{_OPS[op]}" for n, op in cigar if 0 <= op < 4)


def path_for(folder: Path, barcode: str) -> Path:
    return Path(folder) / f"{barcode}.{SUFFIX}"


class Writer:
    """Writes one barcode's alignments as the pileup takes reads: ``add`` takes
    ``(start, strand, cigar)`` for each read used, *start* on the doubled sequence and
    *cigar* mappy's. Holds them until ``close``, which writes them sorted, so the file does not
    depend on the order the reads came in (a walk shared with the read checks and the
    pileup's own see them in different orders). Over *cap_bp* aligned bases (0: no cap) it
    keeps the reads a hash of each alignment ranks first, again whatever their order."""

    def __init__(self, path: Path, seq: str, cap_bp: float = 0.0):
        self.path = Path(path)
        self.cap_bp = cap_bp
        self.kept = 0
        self.bases = 0
        self._head = f"{_MAGIC}\tlength={len(seq)}\tcrc32={checksum(seq)}\nstart\tstrand\tcigar\n"
        self._rows: list[tuple[int, str, str, int]] = []

    def add(self, rows) -> None:
        for start, strand, cigar in rows:
            self._rows.append((start, "+" if strand == 1 else "-", cigar_text(cigar),
                               sum(n for n, op in cigar if op in (0, 2, 3))))

    def close(self) -> None:
        rows = self._rows
        if self.cap_bp and sum(r[3] for r in rows) > self.cap_bp:
            ranked = sorted(rows, key=lambda r: (zlib.crc32(f"{r[0]}{r[1]}{r[2]}".encode()), r))
            rows, held = [], 0
            for r in ranked:
                if held >= self.cap_bp:
                    break
                rows.append(r)
                held += r[3]
        rows = sorted(rows)
        self.kept, self.bases = len(rows), sum(r[3] for r in rows)
        with gzip_open(self.path, "wt", encoding="ascii", compresslevel=6) as fh:
            fh.write(self._head)
            fh.writelines(f"{start}\t{strand}\t{cigar}\n" for start, strand, cigar, _ in rows)
        self._rows = []


def _header(line: str) -> dict:
    out = {}
    for part in line.rstrip("\n").split("\t")[1:]:
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def _read(path: Path, seq: str, each):
    """``[each(start, [(length, op), ...])]`` for the alignments kept in *path*, or None when
    there is no such file or it was made on another sequence than *seq*."""
    path = Path(path)
    if not path.is_file():
        return None
    try:
        with gzip_open(path, "rt", encoding="ascii") as fh:
            head = fh.readline()
            if not head.startswith(_MAGIC):
                return None
            meta = _header(head)
            if meta.get("length") != str(len(seq)) or meta.get("crc32") != checksum(seq):
                return None
            fh.readline()                                   # column names
            out = []
            for line in fh:
                start, _strand, cigar = line.rstrip("\n").split("\t")
                out.append(each(int(start), [(int(n), op) for n, op in _CIGAR.findall(cigar)]))
            return out
    except (OSError, ValueError, EOFError, *ZLIB_ERRORS):
        return None


def load(path: Path, seq: str) -> list[tuple[int, list[tuple[int, str]]]] | None:
    """The alignments kept in *path*, ``[(start, [(length, op), ...])]``, or None when there is
    no such file or it was made on another sequence than *seq*."""
    return _read(path, seq, lambda start, ops: (start, ops))


def _blocks(start: int, ops, L: int):
    """One read's matched stretches within one pass over the circle, as the pileup walks
    them (support._pileup_chunk): ``(reference starts, query starts, lengths)``."""
    cap = min(sum(n for n, op in ops if op != "I"), L)
    r, qi = start, 0
    rs, qs, ns = array("l"), array("l"), array("l")
    for n, op in ops:
        if r - start >= cap:
            break
        if op == "M":
            rs.append(r)
            qs.append(qi)
            ns.append(min(n, cap - (r - start)))
            r += n
            qi += n
        elif op == "I":
            qi += n
        else:                                               # D, N
            r += n
    return rs, qs, ns


def _query_at(blocks, t: int):
    rs, qs, ns = blocks
    j = bisect_right(rs, t) - 1
    if j >= 0 and t < rs[j] + ns[j]:
        return qs[j] + (t - rs[j])
    return None


def measure(alignments, L: int, spans) -> list[Counter]:
    """For each stretch in *spans* (0-based, inclusive; empty when lo == hi + 1) a Counter of
    its length in each read, between the bases either side of it, by support._pileup_chunk's
    rule: both flanks matched, the one before met first, within one pass over the circle."""
    return _measure([_blocks(start, ops, L) for start, ops in alignments], L, spans)


def _measure(reads, L: int, spans) -> list[Counter]:
    """:func:`measure` on each read's matched stretches (:func:`_blocks`)."""
    out = [Counter() for _ in spans]
    if not L:
        return out
    flanks = [((lo - 1) % L, (hi + 1) % L) for lo, hi in spans]
    for blocks in reads:
        if not blocks[0]:
            continue
        for k, (a, b) in enumerate(flanks):
            hits = sorted((t, side, q) for side, pos in ((0, a), (1, b))
                          for t in (pos, pos + L)
                          for q in (_query_at(blocks, t),) if q is not None)
            qa = qz = None
            for _t, side, q in hits:
                if side == 0 and qa is None:
                    qa = q
                elif side == 1 and qz is None and qa is not None:
                    qz = q
            if qa is not None and qz is not None and qz > qa:
                out[k][qz - qa - 1] += 1
    return out


class ReadRuns(dict):
    """The per-read run lengths the support step wrote ((start, end) 1-based -> (reads,
    {length: reads}), reference_support.read_runs), and any other stretch of the delivered
    sequence measured on request from the kept alignments (:func:`measure`), so
    reference_support.describe gives an insertion or deletion a read share wherever it sits.
    Without kept alignments it is the plain table."""

    def __init__(self, measured=(), *, path: Path | None = None, seq: str = ""):
        super().__init__(measured)
        self._path, self._seq = (Path(path) if path else None), seq.upper()
        self._reads = None
        self._loaded = False

    @property
    def _matched(self):
        """Each kept read's matched stretches (read once, held as arrays: a 7 kb plasmid's
        2,000x is a few MB), or None without kept alignments."""
        if not self._loaded:
            self._loaded = True
            if self._path is not None and self._seq:
                L = len(self._seq)
                self._reads = _read(self._path, self._seq,
                                    lambda start, ops: _blocks(start, ops, L))
        return self._reads

    @property
    def has_alignments(self) -> bool:
        return self._matched is not None

    def __bool__(self) -> bool:
        return bool(len(self)) or self.has_alignments

    def get(self, key, default=None):
        if key in self:
            return self[key]
        if self._matched is None or not isinstance(key, tuple) or len(key) != 2:
            return default
        (counts,) = _measure(self._matched, len(self._seq), [(key[0] - 1, key[1] - 1)])
        self[key] = (sum(counts.values()), dict(counts))
        return self[key]

"""Polish each barcode's consensus assembly with Medaka.

Takes the reconcile consensus (draft) per barcode and the barcode's reads, and
runs Medaka to correct residual assembly/basecalling errors (especially
homopolymer indels) using the read pileup — the step that delivers final
per-base accuracy.

Runs the three steps of Medaka's ``medaka_consensus`` wrapper directly (align the reads with
``mini_align``, ``medaka inference``, ``medaka sequence``), with the model check and both
Medaka steps in one Python process, instead of the wrapper's six Python start-ups per polish;
see ``_polish_direct``. That process is a helper kept for every polish of the pipeline process
(of the RQ worker, in the portal), so medaka and torch are imported once; see _MedakaHelper.
A custom
``--medaka-cmd`` still goes through that command. Medaka must be on PATH:
``conda install -c bioconda medaka``. Matching ``--medaka-model`` to the
basecaller/chemistry gives the best result. By default the bacterial methylation model polishes
(hac reads: their own hac model, then the bacterial model, combined strand by strand); a
``--medaka-model`` given polishes every barcode in their place, in one pass, and
``--basecaller-model`` names the basecaller for reads whose headers don't
(medaka_models.basecaller_plan). With ``offline`` a model that isn't installed errors the
barcode (medaka_models.ModelMissing) instead of Medaka trying to download it.
"""

from __future__ import annotations

import atexit
import itertools
import json
import logging
import multiprocessing as mp
import multiprocessing.util
import os
import queue
import select
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from .. import timing
from ..config import HYBRID_PASS_FAILED
from ..medaka_models import ModelMissing
from ..fastq import (FASTQ_SUFFIXES, ZLIB_ERRORS, FastqRecord, even_sample, gzip_open,
                     iter_records, open_text, write_record)
from .assemble import _kill_proc_tree

# Medaka's --bacteria auto-selects its bacterial methylation model, but only if it can read
# the basecaller metadata from the reads' FASTQ headers. Reads whose headers were stripped
# (many converters do) make it refuse; this is the same model, named explicitly.
_BACTERIAL_MODEL = "r1041_e82_400bps_bacterial_methylation"
# What an offline run is, in a missing model's error: "run" on the command line; the portal's
# worker sets "server" (jobs), which its error help keys on.
OFFLINE_WHERE = "run"
# A Medaka SUBSTITUTION is reverted when the reads overwhelmingly say otherwise. Across the
# 384-barcode benchmark Medaka made 6 substitutions: 3 agreed with the read majority, 1 had
# too little depth to judge, and 2 contradicted >=90% of >=20 reads - and those 2 were exactly
# the clones where the published design (and EPI2ME) had the other base. Indel corrections,
# which is where Medaka earns its keep (homopolymers), are never touched.
_GUARD_MIN_AGREEMENT = 0.90
_GUARD_MIN_DEPTH = 20
_BACTERIA_INCOMPATIBLE = "--bacteria was specified but input data was not compatible"
# Medaka's consensus is a per-position pileup call, and a plasmid run carries thousands of
# reads over a few kb (8,856x on a typical benchmark barcode). Everything past a few hundred x
# only makes minimap2 and the feature pass longer; the call itself stops moving well before
# that. Reads are handed to Medaka as an even sample of ~this depth. 0 = every read.
_SAMPLE_SUFFIX = ".medaka_reads.fastq.gz"
# Medaka aligns reads to the draft as a linear sequence, so a read that runs across the
# circle's origin can only align in two pieces. On a plasmid built from a long direct repeat
# (barcode75) the aligner prefers one longer alignment shifted by a whole repeat copy, which
# lands each junction's reads on the other junction and wrecks Medaka's call there. Such reads
# are cut at the origin first, placed on the doubled draft the way refine places them.
_SPLIT_SUFFIX = ".medaka_split.fastq.gz"
_MIN_PIECE = 100            # bp; a shorter piece cannot be placed, so it is dropped
# What reading a reads file can raise: a malformed record (ValueError), a truncated gzip
# (EOFError, which is not an OSError), corrupt compressed data (ZLIB_ERRORS), or I/O (OSError).
_READ_ERRORS = (OSError, ValueError, EOFError, *ZLIB_ERRORS)

if TYPE_CHECKING:
    from ..progress import BarcodeProgress

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "polish_summary.tsv"


@dataclass
class PolishResult:
    """Result of polishing one barcode."""

    barcode: str
    output: Path | None
    polished_length: int | None
    # "ok"            = Medaka polished successfully
    # "polish_failed" = Medaka failed but the un-polished draft was delivered (loud WARN in QC)
    # "failed"        = Medaka failed AND there was no draft to fall back to
    # "no_reads"      = no reads to polish with
    status: str = "ok"
    seconds: float = 0.0
    trimmed_overlap: int = 0    # terminal self-overlap bp removed from the output
    note: str = ""              # failure reason (surfaced in QC when status == polish_failed)
    model: str = ""             # the Medaka model/mode used (for the report's provenance)
    reads_sampled: int = 0      # reads handed to Medaka when the depth cap sampled them (0 = all)


def _read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    seq: list[str] = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                name = line[1:]
                seq = []
            else:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


# Medaka's work dir keeps the full read alignment (calls_to_draft.bam, ~60 MB for a deep
# barcode) and its probability store. Nothing reads them once the consensus is out, and in
# the portal this sits in tmpfs (RAM) until the whole barcode finishes, twice over when the
# repolish pass runs. Drop the heavy files, keep the small consensus for provenance.
_WORK_HEAVY = ("calls_to_draft.bam", "calls_to_draft.bam.bai", "consensus_probs.hdf")
# On hac reads the bacterial model's pass (the strand hybrid) would align the same reads to the
# same draft with the same mini_align settings (both models give "-M 2 -S 4 -O 4,24 -E 2,1"), so
# it takes the hac pass's alignment instead (~1.9 CPU-s a barcode). Each pass that aligns notes
# beside it the command and reads that made it (_ALIGN_KEY); the hac pass keeps both for the
# bacterial pass, which takes them only when its own alignment would be the same, and deletes
# them with its own working files.
_ALIGNMENT = ("calls_to_draft.bam", "calls_to_draft.bam.bai")
_ALIGN_KEY = "calls_to_draft.key"


def _read_base_calls(draft_path: Path) -> dict[int, tuple[float, float]]:
    """{draft position: (depth, agreement)} from refine's full-resolution calls file, which
    sits next to the draft. Empty when the draft didn't come from refine."""
    from .refine import CALLS_SUFFIX

    path = Path(draft_path).with_suffix("")
    path = path.parent / f"{path.name}.{CALLS_SUFFIX}"
    out: dict[int, tuple[float, float]] = {}
    if not path.exists():
        return out
    try:
        with open(path, encoding="utf-8") as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3 or parts[2] == "":
                    continue
                out[int(parts[0])] = (float(parts[1]), float(parts[2]))
    except (OSError, ValueError):
        return {}
    return out


def transfer_base_calls(src_fasta: Path, dst_fasta: Path) -> int:
    """Carry refine's per-base read calls from *src_fasta* (the draft they were made on) to
    *dst_fasta*, the same molecule rotated and maybe on the other strand, and write them
    beside it, so a Medaka pass over *dst_fasta* is guarded as the first pass was. Returns
    how many positions were carried; 0 (nothing written) when they can't be placed."""
    from .refine import CALLS_SUFFIX

    calls = _read_base_calls(src_fasta)
    src = _read_fasta(src_fasta)
    dst = _read_fasta(dst_fasta)
    if not calls or not src or not dst:
        return 0
    src_seq, dst_seq = src[0][1].upper(), dst[0][1].upper()
    import mappy

    aligner = mappy.Aligner(seq=dst_seq + dst_seq, preset="asm5")
    if not aligner:
        return 0
    hit = max(aligner.map(src_seq), key=lambda h: h.mlen, default=None)
    if hit is None or hit.mlen < 0.9 * len(src_seq):
        return 0
    L, n = len(dst_seq), len(src_seq)
    out: dict[int, tuple[float, float]] = {}
    r = hit.r_st
    q = hit.q_st if hit.strand == 1 else n - hit.q_en     # along the aligned strand
    for length, op in hit.cigar:
        if op == 0:
            for i in range(length):
                s = q + i if hit.strand == 1 else n - 1 - (q + i)
                if s in calls:
                    out[(r + i) % L] = calls[s]
            r += length
            q += length
        elif op == 1:
            q += length
        elif op in (2, 3):
            r += length
    stem = Path(dst_fasta).with_suffix("")
    with open(stem.parent / f"{stem.name}.{CALLS_SUFFIX}", "w", encoding="utf-8") as fh:
        fh.write("pos\tdepth\tagreement\n")
        for pos in sorted(out):
            depth, agree = out[pos]
            fh.write(f"{pos}\t{depth}\t{agree}\n")
    return len(out)


def _guard_medaka_substitutions(draft: str, polished: str, calls: dict) -> tuple[str, int]:
    """Undo Medaka substitutions the reads contradict.

    Aligns the pre-polish draft to the polished sequence (circular-aware, so a rotation or a
    seam trim doesn't matter) and, at every single-base substitution, restores the draft base
    when the reads behind it were >= _GUARD_MIN_AGREEMENT at >= _GUARD_MIN_DEPTH. Returns
    ``(sequence, n_reverted)``; the sequence is unchanged when nothing qualifies.
    """
    if not calls or not draft or not polished:
        return polished, 0
    import mappy

    aligner = mappy.Aligner(seq=polished + polished, preset="asm5")
    if not aligner:
        return polished, 0
    hit = next((h for h in aligner.map(draft) if h.strand == 1), None)
    if hit is None or hit.mlen < 0.9 * len(draft):
        return polished, 0
    out = list(polished)
    L = len(polished)
    r, q = hit.r_st, hit.q_st          # r: polished (doubled), q: draft
    reverted = 0
    for length, op in hit.cigar:
        if op == 0:                    # M: compare base by base
            for i in range(length):
                dq, dr = draft[q + i], polished[(r + i) % L]
                if dq == dr:
                    continue
                depth, agree = calls.get(q + i, (0.0, 0.0))
                if depth >= _GUARD_MIN_DEPTH and agree >= _GUARD_MIN_AGREEMENT:
                    out[(r + i) % L] = dq
                    reverted += 1
            r += length
            q += length
        elif op == 1:                  # I: the DRAFT has extra bases here (indel, left alone)
            q += length
        elif op in (2, 3):             # D/N: the polished sequence has extra bases
            r += length
    return "".join(out), reverted


class _PassTimeout(Exception):
    """The polish pass ran out of its time budget (``--medaka-timeout``)."""


def _check_deadline(deadline: float | None) -> None:
    if deadline is not None and time.monotonic() >= deadline:
        raise _PassTimeout()


def _time_left(deadline: float | None) -> float | None:
    """Seconds left before *deadline* (None: no budget); raises once it has passed."""
    if deadline is None:
        return None
    left = deadline - time.monotonic()
    if left <= 0:
        raise _PassTimeout()
    return left


def _depth_keep(barcode: str, reads_path: Path, draft_path: Path, max_depth: float):
    """The even-sample test for the depth cap (``keep(i)`` for the i-th read), or None when
    every read goes to Medaka: the cap is off, the reads are already within it, or they could
    not be sized (a failure here costs speed, never a result)."""
    if not max_depth or max_depth <= 0:
        return None
    try:
        draft_len = sum(len(seq) for _, seq in _read_fasta(draft_path))
        keep, _ = even_sample(reads_path, draft_len, max_depth)
    except _READ_ERRORS as exc:
        log.warning("%s: could not sample reads for polishing (%s); using all of them",
                    barcode, exc)
        return None
    return None if keep(1) else keep      # k == 1: every read is already within the cap


def _depth_capped_reads(barcode: str, reads_path: Path, draft_path: Path, out_dir: Path,
                        max_depth: float, *, deadline: float | None = None) -> "tuple[Path, int]":
    """Return the reads to hand Medaka, capped to ``max_depth`` x of the draft.

    Writes an every-k-th-read sample beside the output and returns ``(path, kept)``; when the
    reads are already at or under the cap (or the cap is off, or anything goes wrong reading
    them) it returns the original file and ``0``, so a failure here costs speed, never a
    result. The sample is deleted once Medaka has run. Raises :class:`_PassTimeout` if the
    pass's *deadline* goes by while sampling.
    """
    keep = _depth_keep(barcode, reads_path, draft_path, max_depth)
    if keep is None:
        return reads_path, 0
    sampled = out_dir / f"{barcode}{_SAMPLE_SUFFIX}"
    try:
        kept = 0
        with open_text(sampled, "wt") as fh:
            for i, rec in enumerate(iter_records(reads_path)):
                if not i & 63:
                    _check_deadline(deadline)
                if keep(i):
                    write_record(fh, rec)
                    kept += 1
    except _PassTimeout:
        sampled.unlink(missing_ok=True)
        raise
    except _READ_ERRORS as exc:
        sampled.unlink(missing_ok=True)   # never leave a partial sample behind
        log.warning("%s: could not sample reads for polishing (%s); using all of them",
                    barcode, exc)
        return reads_path, 0
    if not kept:
        return reads_path, 0
    log.info("%s: polishing on %d reads (~%.0fx cap)", barcode, kept, max_depth)
    return sampled, kept


def _piece_header(header: str, tag: str) -> str:
    """*header* with *tag* appended to the read name, the rest (separator included) kept.

    The name ends at the first whitespace of either kind: Dorado separates its tags with TABs,
    and its ``DS:Z:`` tag contains a space, so splitting at the first space would put the tag
    inside ``DS:Z:`` and leave both pieces of a read with the same name."""
    for i, ch in enumerate(header):
        if ch.isspace():
            return f"{header[:i]}{tag}{header[i:]}"
    return f"{header}{tag}"


def _longest_hit(hits):
    """The placement covering the most of the read (the first of equals), or None: the one a
    read is cut by, as refine places reads."""
    best = None
    for h in hits:
        if best is None or (h.q_en - h.q_st) > (best.q_en - best.q_st):
            best = h
    return best


def _origin_cut(hit, qlen: int, L: int) -> int | None:
    """Index in the read, as sequenced, that *hit* (on the doubled draft) aligns to the
    draft's origin, or None when the alignment does not run across it."""
    if not (hit.r_st < L < hit.r_en):
        return None
    r = hit.r_st
    q = hit.q_st if hit.strand == 1 else qlen - hit.q_en    # walk in reference direction
    for length, op in hit.cigar:
        if op in (0, 7, 8):                                   # M / = / X
            if r + length >= L:
                q += L - r
                break
            r += length
            q += length
        elif op == 1:                                         # I
            q += length
        elif op in (2, 3):                                    # D / N
            if r + length >= L:
                break
            r += length
    return q if hit.strand == 1 else qlen - q


def _origin_splitter(draft_path: Path):
    """A function giving, for one read, None (use it as it is) or its pieces cut at the
    draft's origin; None when reads cannot be placed (the draft is empty). Raises ImportError
    without mappy and a read error for an unreadable draft."""
    import mappy

    draft = "".join(seq for _, seq in _read_fasta(draft_path)).upper()
    L = len(draft)
    aligner = mappy.Aligner(seq=draft + draft, preset="map-ont") if L else None
    if not aligner:
        return None
    buf = mappy.ThreadBuffer()

    def split(rec: FastqRecord):
        best = _longest_hit(aligner.map(rec.seq, buf=buf))
        cut = _origin_cut(best, len(rec.seq), L) if best is not None else None
        if cut is None:
            return None
        return [FastqRecord(_piece_header(rec.header, tag), rec.seq[lo:hi], rec.plus,
                            rec.qual[lo:hi])
                for tag, lo, hi in (("_o1", 0, cut), ("_o2", cut, len(rec.seq)))
                if hi - lo >= _MIN_PIECE]

    return split


def _split_at_origin(barcode: str, reads_path: Path, draft_path: Path,
                     out_dir: Path, *, deadline: float | None = None) -> "tuple[Path, int]":
    """Cut every read whose placement runs across the draft's origin into its two pieces.

    Returns ``(path, reads_cut)``. Only when at least one read is cut is a new file written
    (removed once Medaka has run); otherwise, or if anything goes wrong, the input path comes
    back with 0, so this can cost a better call at the origin but never a polish. Pieces keep
    the read's strand, qualities and header metadata; names get ``_o1`` / ``_o2``. Raises
    :class:`_PassTimeout` if the pass's *deadline* goes by while cutting.
    """
    out = out_dir / f"{barcode}{_SPLIT_SUFFIX}"
    try:
        split = _origin_splitter(draft_path)
        if split is None:
            return reads_path, 0
        cut_reads = 0
        with open_text(out, "wt") as fh:
            for i, rec in enumerate(iter_records(reads_path)):
                if not i & 63:
                    _check_deadline(deadline)
                pieces = split(rec)
                if pieces is None:
                    write_record(fh, rec)
                    continue
                cut_reads += 1
                for piece in pieces:
                    write_record(fh, piece)
    except _PassTimeout:
        out.unlink(missing_ok=True)
        raise
    except (ImportError, *_READ_ERRORS) as exc:
        out.unlink(missing_ok=True)       # never leave a partial file behind
        log.warning("%s: could not cut reads at the origin (%s); polishing without it",
                    barcode, exc)
        return reads_path, 0
    if not cut_reads:
        out.unlink(missing_ok=True)
        return reads_path, 0
    log.info("%s: cut %d reads at the draft's origin for Medaka", barcode, cut_reads)
    return out, cut_reads


class _ReadsUnreadable(Exception):
    """The reads could not be read while streaming them to Medaka."""


def _medaka_records(barcode: str, reads_path: Path, draft_path: Path, max_depth: float,
                    counts: dict, deadline: float | None):
    """The reads Medaka polishes with, as a stream: the same reads, in the same order, that
    :func:`_depth_capped_reads` then :func:`_split_at_origin` would write to disk. Nothing is
    written, so a deep barcode with the depth cap off no longer puts a copy of every read in
    (tmpfs) scratch. ``counts`` receives ``sampled`` (reads kept when the cap sampled them,
    else 0) and ``cut``. Raises :class:`_ReadsUnreadable` or :class:`_PassTimeout`.
    """
    keep = _depth_keep(barcode, reads_path, draft_path, max_depth)
    try:
        split = _origin_splitter(draft_path)
    except (ImportError, *_READ_ERRORS) as exc:
        log.warning("%s: could not cut reads at the origin (%s); polishing without it",
                    barcode, exc)
        split = None
    counts["sampled"] = counts["cut"] = 0
    try:
        for i, rec in enumerate(iter_records(reads_path)):
            if not i & 63:
                _check_deadline(deadline)
            if keep is not None:
                if not keep(i):
                    continue
                counts["sampled"] += 1
            pieces = split(rec) if split is not None else None
            if pieces is None:
                yield rec
            else:
                counts["cut"] += 1
                yield from pieces
    except _READ_ERRORS as exc:
        raise _ReadsUnreadable(f"{type(exc).__name__}: {exc}") from exc


# --- Medaka without its wrapper ---------------------------------------------------------------
# medaka_consensus spends most of a plasmid's polish starting Python: before it aligns a read it
# runs `medaka --version`, `tools list_models`, `tools resolve_model`, `medaka_version_report`,
# `tools is_compatible`, `tools is_rle_model` and `tools get_alignment_params`, each importing
# torch (about 2.4 s apiece, 14.5 s of a 22 s pass on the benchmark). The work itself is three
# steps: mini_align, `medaka inference` and `medaka sequence`. Polish runs those three with the
# wrapper's own arguments, and resolves the model, its read encoding and the alignment
# parameters once per process with medaka's own functions (in the process that then runs the
# two Medaka steps), from the same first 100 reads the wrapper inspects, so it reaches the
# wrapper's answer. The reads are streamed into mini_align,
# so no read file is written. A custom --medaka-cmd, a model this path does not handle
# (run-length encoded, or needing dwell tags), or any failure to resolve falls back to the
# wrapper, as does PLASVALIDATE_MEDAKA_WRAPPER=1.
_MEDAKA_WRAPPER = "medaka_consensus"
_WRAPPER_BATCH_SIZE = "100"           # medaka_consensus's -b default
_MODEL_PEEK = 100                     # medaka reads the basecaller model from the first 100 reads
_FORCE_WRAPPER_ENV = "PLASVALIDATE_MEDAKA_WRAPPER"
_RESOLVED: dict = {}                  # (bacteria, model, reads' model tags) -> resolution
# One Python process per polish does all of Medaka's own work: the model check, then
# `medaka inference` and `medaka sequence`. Each start-up imports medaka and torch before doing
# anything (~2.9 CPU-s and 660 MB a time), and these were three. It reads one JSON request per
# line: a model check, answered on one line after _CHILD_TAG (it waits while the reads are
# aligned), or the steps, which end it. Each step runs as `medaka <step>` would, in the work
# dir, from the environment polish gave it (inference changes the thread variables), and the
# first to fail ends the process with its own exit code and output, so nothing after it runs,
# as when each step was its own process.
_CHILD_TAG = "@@plasvalidate-medaka "
_MEDAKA_RESOLVE = """
def resolve(bacteria, model_arg, data):
    try:
        if model_arg:                                   # medaka_consensus -m <model>
            model = mdl.resolve_model(model_arg)
        else:                                           # medaka_consensus [--bacteria], auto model
            try:
                model = mdl.resolve_model(mdl.model_from_basecaller(
                    data, variant=False, bacteria=bacteria))
            except Exception as exc:
                if bacteria:                            # the wrapper refuses; the caller retries -m
                    return {"incompatible": str(exc)}
                model = mdl.resolve_model(opt.default_models["consensus"])
        model = os.path.abspath(model)
        dwells, haplotype = mm.encoder_needs_dwells_and_haplotype(model)
        return {"model": model, "rle": bool(mm.is_rle_encoder(model)),
                "align_params": mm.get_alignment_params(model),
                "needs_dwells": bool(dwells or haplotype)}
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}"}
"""
_MEDAKA_CHILD = """
import json, os, sys
tag, env = sys.argv[1], dict(os.environ)
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
import medaka.medaka as mm, medaka.models as mdl, medaka.options as opt

""" + _MEDAKA_RESOLVE + """

for line in sys.stdin:
    req = json.loads(line)
    if "resolve" in req:
        print(tag + json.dumps(resolve(*req["resolve"])), flush=True)
        continue
    os.chdir(req["cwd"])
    for step in req["steps"]:
        os.environ.clear()
        os.environ.update(env)
        sys.argv = [req["prog"], *step]
        try:
            mm.main()
        except SystemExit as exc:
            if exc.code not in (None, 0):
                raise
    break
"""


class _MedakaChild:
    """The Python process that runs Medaka's model check and steps (see _MEDAKA_CHILD), started
    on first use. Output before the steps only explains a failed model check; the steps'
    output is returned as their own process's was."""

    def __init__(self, python: str, env: dict):
        self.python, self.env = python, env
        self.proc: subprocess.Popen | None = None
        self.lines: queue.Queue = queue.Queue()

    def _started(self) -> subprocess.Popen:
        if self.proc is None:
            self.proc = subprocess.Popen(
                [self.python, "-c", _MEDAKA_CHILD, _CHILD_TAG], stdin=subprocess.PIPE,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                errors="replace", env=self.env)
            threading.Thread(target=self._read, args=(self.proc,), daemon=True).start()
        return self.proc

    def _read(self, proc: subprocess.Popen) -> None:
        for line in proc.stdout:
            self.lines.put(line)
        self.lines.put(None)                          # end of output

    def _send(self, request: dict) -> None:
        proc = self._started()
        try:
            proc.stdin.write(json.dumps(request) + "\n")
            proc.stdin.flush()
        except OSError:
            pass               # it has already exited; its output says why

    def resolve(self, bacteria: bool, model_arg: str, data: str,
                deadline: float | None) -> dict:
        """The model check's answer, or ``{"error": why}`` when the process ended first."""
        self._send({"resolve": [bacteria, model_arg, data]})
        seen = []
        while True:
            try:
                line = self.lines.get(timeout=_time_left(deadline))
            except queue.Empty as exc:
                raise _PassTimeout() from exc
            if line is None:
                return {"error": _error_line("".join(seen))}
            if line.startswith(_CHILD_TAG):
                return json.loads(line[len(_CHILD_TAG):])
            seen.append(line)

    def steps(self, prog: str, steps: list, work_dir: Path,
              deadline: float | None) -> tuple[int, str]:
        """Run the steps in *work_dir*; ``(returncode, output)``. Raises :class:`_PassTimeout`
        when the budget runs out (the caller stops the process)."""
        try:
            proc = self._started()
        except FileNotFoundError as exc:
            raise _missing_python(self.python) from exc
        self._send({"prog": prog, "steps": steps, "cwd": os.path.abspath(work_dir)})
        try:
            proc.wait(timeout=_time_left(deadline))
        except subprocess.TimeoutExpired as exc:
            raise _PassTimeout() from exc
        out = []
        while True:
            try:
                line = self.lines.get(timeout=30)     # bounded: a held pipe must not hang us
            except queue.Empty:
                break
            if line is None:
                break
            out.append(line)
        return proc.returncode, "".join(out)

    def stop(self) -> None:
        """Kill the process and its children if it is still running."""
        if self.proc is not None and self.proc.poll() is None:
            _kill_proc_tree(self.proc.pid)
            try:
                self.proc.wait(timeout=30)
            except subprocess.TimeoutExpired:
                pass


def _missing_python(python: str) -> RuntimeError:
    return RuntimeError(f"'{python}' not found (medaka's Python; conda install -c bioconda "
                        "medaka, or pass --medaka-cmd)")


# --- One Medaka helper per pipeline process ------------------------------------------------
# Even one start-up per polish costs ~2-3 CPU-s and 660 MB importing medaka and torch, for every
# barcode (twice for hac reads, which run two models). A pipeline process keeps one helper
# instead: the same Python with medaka imported, sent each polish as one request per line (a
# model check, or the steps with the polish's environment and working directory) and answering
# each on a line after _CHILD_TAG. Each request starts from the environment polish gave it, as
# a process of its own would (the temp dir too: the portal's is per job). The helper is stopped,
# and started again for the next polish, when a step fails, it crashes or it runs out of time
# (when the process per polish would have ended too), when the environment it started with
# changes, and after _HELPER_REQUESTS polishes, so nothing can build up in it for long. A barcode
# pool's worker starts its own on first use and stops it on exit; in the portal, where RQ forks
# a process per job, it belongs to a process the RQ worker starts (start_medaka_host) and jobs
# ask that over a Unix socket. PLASVALIDATE_MEDAKA_HELPER=0 goes back to a process per polish.
_HELPER_ENV = "PLASVALIDATE_MEDAKA_HELPER"
_HELPER_REQUESTS_ENV = "PLASVALIDATE_MEDAKA_HELPER_REQUESTS"
_HELPER_SOCKET_ENV = "PLASVALIDATE_MEDAKA_HELPER_SOCKET"
_HELPER_REQUESTS = 50
# Set for each request and never a reason to restart: the portal points the temp dir at each
# job's scratch, and RQ names each job.
_PER_REQUEST_ENV = ("TMPDIR", "TEMP", "TMP", "RQ_JOB_ID")
_MEDAKA_HELPER = """
import json, os, sys, tempfile, threading, time, traceback
tag, parent = sys.argv[1], os.getppid()
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
import medaka.medaka as mm, medaka.models as mdl, medaka.options as opt


def orphaned():                         # the process that started it has gone: so does it
    while os.getppid() == parent:
        time.sleep(1)
    os._exit(1)


threading.Thread(target=orphaned, daemon=True).start()

""" + _MEDAKA_RESOLVE + """

def use(req):
    os.environ.clear()
    os.environ.update(req["env"])
    tempfile.tempdir = None             # found again from the environment, as at start-up


def steps(req):
    os.chdir(req["cwd"])
    for step in req["steps"]:
        use(req)
        sys.argv = [req["prog"], *step]
        try:
            mm.main()
        except SystemExit as exc:       # the exit status its own process would have had
            if exc.code in (None, 0):
                continue
            if isinstance(exc.code, int):
                return int(exc.code)
            print(exc.code, file=sys.stderr)
            return 1
    return 0


for line in sys.stdin:
    req = json.loads(line)
    if "resolve" in req:
        use(req)
        os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
        os.chdir(req["cwd"])
        print(tag + json.dumps(resolve(*req["resolve"])), flush=True)
        continue
    try:
        rc = steps(req)
    except BaseException:
        traceback.print_exc()
        rc = 1
    sys.stdout.flush()
    sys.stderr.flush()
    print(tag + json.dumps({"returncode": rc}), flush=True)
    if rc:
        break                           # a failed step ended its own process too
"""


class _Abandoned(Exception):
    """Whoever asked the helper has gone (the portal's job was killed)."""


class _HelperGone(Exception):
    """The portal worker's helper stopped answering."""


def _read_lines(proc: subprocess.Popen, lines: queue.Queue) -> None:
    with proc.stdout:
        for line in proc.stdout:
            lines.put(line)
    lines.put(None)                     # end of output


def _startup_env(env: dict) -> list:
    """What of *env* the helper keeps from its start: all of it but _PER_REQUEST_ENV."""
    return sorted((k, v) for k, v in env.items() if k not in _PER_REQUEST_ENV)


class _MedakaHelper:
    """The long-lived helper (see _MEDAKA_HELPER), started on first use. Its requests come one
    at a time, from its own process or, in the portal, from its worker's jobs."""

    def __init__(self, python: str, max_requests: int):
        self.python, self.max_requests = python, max_requests
        self.owner = os.getpid()
        self.proc: subprocess.Popen | None = None
        self.lines: queue.Queue = queue.Queue()
        self.started_env: list | None = None
        self.served = 0
        self.lock = threading.Lock()

    def _ready(self, env: dict) -> subprocess.Popen:
        key = _startup_env(env)
        if self.proc is not None and (self.proc.poll() is not None or key != self.started_env):
            self.stop()
        if self.proc is None:
            proc = subprocess.Popen(
                [self.python, "-c", _MEDAKA_HELPER, _CHILD_TAG], stdin=subprocess.PIPE,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                errors="replace", env=env)
            self.lines = queue.Queue()
            threading.Thread(target=_read_lines, args=(proc, self.lines), daemon=True).start()
            self.proc, self.started_env, self.served = proc, key, 0
            timing.helper_started(proc.pid)        # its CPU goes in the spans' cpu_helpers
        return self.proc

    def _ask(self, request: dict, env: dict, deadline: float | None, cancelled) -> tuple:
        """Send *request*: ``(output lines, answer)``, the answer None when the helper ended
        first. Out of time (:class:`_PassTimeout`), with whoever asked gone (*cancelled*
        returns True: :class:`_Abandoned`) or interrupted, it stops the helper and raises."""
        proc = self._ready(env)
        lines, out = self.lines, []
        try:
            try:
                proc.stdin.write(json.dumps(request) + "\n")
                proc.stdin.flush()
            except OSError:
                pass               # it has already exited; its output says why
            while True:
                left = _time_left(deadline)
                if cancelled is not None:
                    left = 0.5 if left is None else min(left, 0.5)
                try:
                    line = lines.get(timeout=left)
                except queue.Empty:
                    if cancelled is not None and cancelled():
                        raise _Abandoned() from None
                    continue       # _time_left raises once the deadline has passed
                if line is None:
                    lines.put(None)            # the end stays the end for whoever reads next
                    return out, None
                i = line.find(_CHILD_TAG)
                if i < 0:
                    out.append(line)
                    continue
                if i:
                    out.append(line[:i])
                return out, json.loads(line[i + len(_CHILD_TAG):])
        except BaseException:
            self.stop()            # never left part-way through a request
            raise

    def _ended(self, out: list) -> int:
        """The exit status of a helper that is ending (it crashed, or a step failed), with the
        rest of its output added to *out*."""
        while True:
            try:
                line = self.lines.get(timeout=30)     # bounded: a held pipe must not hang us
            except queue.Empty:
                break
            if line is None:
                break
            out.append(line)
        proc = self.proc
        timing.helper_ended(proc.pid)              # its last CPU reading, before it is reaped
        try:
            returncode = proc.wait(timeout=30)
        except subprocess.TimeoutExpired:
            returncode = -9
        self.stop()
        return returncode

    def resolve(self, bacteria: bool, model_arg: str, data: str, env: dict, cwd: str,
                deadline: float | None, cancelled=None) -> dict:
        """As :meth:`_MedakaChild.resolve`, run in *cwd* with *env*."""
        with self.lock:
            out, answer = self._ask({"resolve": [bacteria, model_arg, data], "env": env,
                                     "cwd": cwd}, env, deadline, cancelled)
            if answer is None:
                self._ended(out)
                return {"error": _error_line("".join(out))}
            return answer

    def steps(self, prog: str, steps: list, work_dir, env: dict, deadline: float | None,
              cancelled=None) -> tuple[int, str]:
        """As :meth:`_MedakaChild.steps`, with *env*: ``(returncode, output)`` of the steps,
        what their own process would have returned."""
        with self.lock:
            try:
                self._ready(env)
            except FileNotFoundError as exc:
                raise _missing_python(self.python) from exc
            out, answer = self._ask({"prog": prog, "steps": steps, "env": env,
                                     "cwd": os.path.abspath(work_dir)}, env, deadline, cancelled)
            if answer is None:                        # it crashed
                returncode = self._ended(out)
            else:
                returncode = answer["returncode"]
                if returncode:
                    self._ended(out)
                else:
                    self.served += 1
                    if 0 < self.max_requests <= self.served:
                        self.stop()
            return returncode, "".join(out)

    def stop(self) -> None:
        """Kill the helper and anything it started, if it is running."""
        proc, self.proc = self.proc, None
        if proc is None:
            return
        timing.helper_ended(proc.pid)              # its last CPU reading, before it is reaped
        if proc.poll() is None:
            _kill_proc_tree(proc.pid)
        try:
            proc.wait(timeout=30)
        except subprocess.TimeoutExpired:
            pass
        try:
            proc.stdin.close()
        except OSError:
            pass


_HELPER: _MedakaHelper | None = None


def _helper_on() -> bool:
    return os.environ.get(_HELPER_ENV, "1") != "0"


def _helper_requests() -> int:
    try:
        return int(os.environ.get(_HELPER_REQUESTS_ENV) or _HELPER_REQUESTS)
    except ValueError:
        return _HELPER_REQUESTS


def _local_helper(python: str) -> _MedakaHelper:
    """This process's helper, made on first use. A forked child (a barcode pool's worker)
    never uses its parent's: it makes its own."""
    global _HELPER
    if _HELPER is not None and _HELPER.owner == os.getpid() and _HELPER.python != python:
        _HELPER.stop()
        _HELPER = None
    if _HELPER is None or _HELPER.owner != os.getpid():
        _HELPER = _MedakaHelper(python, _helper_requests())
        # A pool's worker ends through multiprocessing, which runs these but not atexit's.
        mp.util.Finalize(None, _stop_helper, exitpriority=0)
    _HELPER.max_requests = _helper_requests()
    return _HELPER


def _stop_helper() -> None:
    """Stop this process's helper (at exit). One inherited from a parent is left alone."""
    global _HELPER
    helper, _HELPER = _HELPER, None
    if helper is not None and helper.owner == os.getpid():
        helper.stop()


atexit.register(_stop_helper)


class _HelperSession:
    """One polish's use of this process's helper, with the polish's environment: the calls
    :class:`_MedakaChild` takes."""

    def __init__(self, helper: _MedakaHelper, env: dict):
        self.helper, self.env = helper, env

    def resolve(self, bacteria: bool, model_arg: str, data: str,
                deadline: float | None) -> dict:
        return self.helper.resolve(bacteria, model_arg, data, self.env, os.getcwd(), deadline)

    def steps(self, prog: str, steps: list, work_dir: Path,
              deadline: float | None) -> tuple[int, str]:
        return self.helper.steps(prog, steps, work_dir, self.env, deadline)

    def stop(self) -> None:
        """Nothing to stop: the helper stays for the next polish, and a request that did not
        finish has already stopped it."""


class _RemoteHelper:
    """One polish's use of the portal worker's helper (see serve_medaka_helper), asked over
    its Unix socket: the calls :class:`_MedakaChild` takes. A failure comes back as it would
    from a process of the job's own."""

    def __init__(self, address: str, python: str, env: dict):
        self.address, self.python, self.env = address, python, env

    def _call(self, request: dict, deadline: float | None):
        left = _time_left(deadline)
        request.update(python=self.python, env=self.env, timeout=left)
        try:
            with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as conn:
                # the helper keeps the time; this only stops a host that has hung
                conn.settimeout(None if left is None else left + 60)
                conn.connect(self.address)
                conn.sendall((json.dumps(request) + "\n").encode("utf-8"))
                with conn.makefile("rb") as fh:
                    reply = fh.readline()
        except socket.timeout as exc:
            raise _PassTimeout() from exc
        except OSError as exc:
            raise _HelperGone(str(exc)) from exc
        if not reply:
            raise _HelperGone("it closed the connection")
        reply = json.loads(reply)
        if reply.get("timeout"):
            raise _PassTimeout()
        if "runtime_error" in reply:
            raise RuntimeError(reply["runtime_error"])
        if "os_error" in reply:
            raise OSError(reply["os_error"])
        return reply["answer"]

    def resolve(self, bacteria: bool, model_arg: str, data: str,
                deadline: float | None) -> dict:
        try:
            return self._call({"op": "resolve", "args": [bacteria, model_arg, data],
                               "cwd": os.getcwd()}, deadline)
        except _HelperGone as exc:
            return {"error": f"the Medaka helper stopped answering ({exc})"}

    def steps(self, prog: str, steps: list, work_dir: Path,
              deadline: float | None) -> tuple[int, str]:
        try:
            returncode, output = self._call({"op": "steps", "prog": prog, "steps": steps,
                                             "work_dir": os.path.abspath(work_dir)}, deadline)
        except _HelperGone as exc:
            return 1, f"ERROR: the Medaka helper stopped answering ({exc})"
        return returncode, output

    def stop(self) -> None:
        """Nothing to stop here: the worker's helper stops itself when it has to."""


def _host_answers(address: str) -> bool:
    try:
        with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as conn:
            conn.settimeout(30)
            conn.connect(address)
            conn.sendall(b'{"op": "ping"}\n')
            with conn.makefile("rb") as fh:
                return json.loads(fh.readline() or b"{}").get("answer") == "ok"
    except (OSError, ValueError):
        return False


def _medaka_session(python: str, env: dict):
    """What runs one polish's model check and Medaka steps: the portal worker's helper, this
    process's own, or (PLASVALIDATE_MEDAKA_HELPER=0, or the worker's not answering) a process
    for this polish alone."""
    if not _helper_on():
        return _MedakaChild(python, env)
    address = os.environ.get(_HELPER_SOCKET_ENV)
    if not address:
        return _HelperSession(_local_helper(python), env)
    if _host_answers(address):
        return _RemoteHelper(address, python, env)
    log.warning("the Medaka helper at %s is not answering; this polish starts its own Medaka "
                "process", address)
    return _MedakaChild(python, env)


def _peer_closed(conn: socket.socket) -> bool:
    try:
        ready, _, _ = select.select([conn], [], [], 0)
        return bool(ready) and conn.recv(1, socket.MSG_PEEK) == b""
    except OSError:
        return True


def _answer(conn: socket.socket, helpers: dict) -> None:
    """Answer one request from a job (see _RemoteHelper)."""
    conn.settimeout(30)
    try:
        with conn.makefile("rb") as fh:
            req = json.loads(fh.readline() or b"{}")
    except (OSError, ValueError):
        return
    conn.settimeout(None)
    if req.get("op") == "ping":
        reply = {"answer": "ok"}
    else:
        helper = helpers.get(req["python"])
        if helper is None:
            helper = helpers[req["python"]] = _MedakaHelper(req["python"], _helper_requests())
        deadline = None if req["timeout"] is None else time.monotonic() + req["timeout"]
        gone = lambda: _peer_closed(conn)       # noqa: E731 - the job was killed mid-polish
        try:
            if req["op"] == "resolve":
                answer = helper.resolve(*req["args"], req["env"], req["cwd"], deadline, gone)
            else:
                answer = helper.steps(req["prog"], req["steps"], req["work_dir"], req["env"],
                                      deadline, gone)
            reply = {"answer": answer}
        except _PassTimeout:
            reply = {"timeout": True}
        except _Abandoned:
            return
        except RuntimeError as exc:
            reply = {"runtime_error": str(exc)}
        except OSError as exc:
            reply = {"os_error": str(exc)}
    try:
        conn.sendall((json.dumps(reply) + "\n").encode("utf-8"))
    except OSError:
        pass


def serve_medaka_helper(listener: socket.socket, address: str, parent: int) -> None:
    """Answer the polish requests of RQ worker *parent*'s jobs on *listener*, one at a time,
    with this process's helpers, until the worker has gone."""
    helpers: dict = {}
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))   # stop the helpers on the way out
    listener.settimeout(1.0)
    try:
        while os.getppid() == parent:
            try:
                conn, _ = listener.accept()
            except socket.timeout:
                continue
            with conn:
                try:
                    _answer(conn, helpers)
                except Exception:                    # the next job must still find it
                    log.exception("the Medaka helper could not answer a request")
    finally:
        for helper in helpers.values():
            helper.stop()
        listener.close()
        shutil.rmtree(os.path.dirname(address), ignore_errors=True)


def start_medaka_host():
    """For the portal's RQ worker, which forks a process per job: start the process that keeps
    the worker's Medaka helper, and point the jobs at it (they inherit the environment). It
    stops with the worker. Returns the process, or None when the helper is off."""
    if not _helper_on():
        return None
    address = os.path.join(tempfile.mkdtemp(prefix="plasvalidate-medaka-"), "helper.sock")
    listener = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    listener.bind(address)
    listener.listen(8)
    host = mp.get_context("fork").Process(
        target=serve_medaka_helper, args=(listener, address, os.getpid()),
        name="medaka-helper", daemon=True)
    host.start()
    listener.close()
    os.environ[_HELPER_SOCKET_ENV] = address
    return host


def _script_python(script: str) -> str | None:
    """The interpreter an installed Python entry point (e.g. ``medaka``) runs with."""
    try:
        with open(script, "rb") as fh:
            first = fh.readline().decode("utf-8", "replace").strip()
    except OSError:
        return None
    if not first.startswith("#!"):
        return None
    parts = first[2:].split()
    if not parts:
        return None
    if os.path.basename(parts[0]) == "env" and len(parts) > 1:
        return shutil.which(parts[1])
    return parts[0] if os.access(parts[0], os.X_OK) else None


def _direct_tools(medaka_cmd: str):
    """``(medaka, its python, mini_align)`` when Medaka can be run without its wrapper, else
    None (a custom --medaka-cmd, a tool missing, or PLASVALIDATE_MEDAKA_WRAPPER=1)."""
    if os.environ.get(_FORCE_WRAPPER_ENV) == "1":
        return None
    if shlex.split(medaka_cmd) != [_MEDAKA_WRAPPER]:
        return None
    medaka, mini_align = shutil.which("medaka"), shutil.which("mini_align")
    python = _script_python(medaka) if medaka else None
    if not (medaka and mini_align and python):
        return None
    return medaka, python, mini_align


def _basecaller_signature(records) -> tuple:
    """What medaka reads from the first reads to choose a model: for each read, the values of
    its ``RG:Z:``, ``basecall_model_version_id=`` and ``model_version_id=`` comment fields.
    Reads with the same signature resolve to the same model."""
    sig = set()
    for rec in records:
        parts = rec.header.split(None, 1)
        comment = parts[1] if len(parts) > 1 else ""
        vals = []
        for key in ("RG:Z:", "basecall_model_version_id=", "model_version_id="):
            j = comment.find(key)
            rest = comment[j + len(key):].split() if j >= 0 else []
            vals.append(rest[0] if rest else None)
        sig.add(tuple(vals))
    return tuple(sorted(sig, key=repr))


def _resolve_model(child: _MedakaChild, bacteria: bool, model_arg: str | None, peek: list,
                   work_dir: Path, deadline: float | None) -> dict:
    """Medaka's model for these reads, as medaka_consensus would choose it: a dict with
    ``model``, ``rle``, ``align_params`` and ``needs_dwells``, ``{"incompatible": why}`` when
    --bacteria cannot be used with these reads, or ``{"error": why}`` when it cannot be worked
    out here (the caller then falls back to the wrapper, and says so). Cached for the process,
    so *child* is asked only for reads from a basecaller not seen yet."""
    key = (bacteria, model_arg or "", None if model_arg else _basecaller_signature(peek))
    hit = _RESOLVED.get(key)
    if hit is not None and ("incompatible" in hit or os.path.exists(hit["model"])):
        return hit
    sample = work_dir / "_model_reads.fastq"
    try:
        with open(sample, "w", encoding="utf-8") as fh:
            for rec in peek:
                write_record(fh, rec)
        res = child.resolve(bacteria, model_arg or "", str(sample), deadline)
    except OSError as exc:
        res = {"error": f"{type(exc).__name__}: {exc}"}
    finally:
        sample.unlink(missing_ok=True)
    if "error" in res:
        log.warning("could not resolve the Medaka model directly (%s); using %s",
                    res["error"], _MEDAKA_WRAPPER)
        return res
    _RESOLVED[key] = res
    return res


def _start(command, env: dict, **kw) -> subprocess.Popen:
    try:
        return subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, encoding="utf-8", errors="replace", env=env, **kw)
    except FileNotFoundError as exc:
        raise RuntimeError(
            f"'{command[0]}' not found on PATH "
            "(conda install -c bioconda medaka, or pass --medaka-cmd)"
        ) from exc


def _kill_quietly(proc: subprocess.Popen) -> None:
    _kill_proc_tree(proc.pid)          # the tool and its children, never the work-horse
    try:
        proc.communicate(timeout=30)   # bounded drain; a wedged pipe must not hang us
    except (subprocess.TimeoutExpired, OSError, ValueError):
        pass


def _wait(proc: subprocess.Popen, deadline: float | None) -> str:
    """Wait for *proc* within the pass's budget and return its output. On running out of time
    it kills the process and its children (see assemble._kill_proc_tree: never the portal's
    work-horse) and raises :class:`_PassTimeout`."""
    try:
        out, _ = proc.communicate(timeout=_time_left(deadline))
        return out or ""
    except (subprocess.TimeoutExpired, _PassTimeout) as exc:
        _kill_quietly(proc)
        raise _PassTimeout() from exc


def _stream_into(proc: subprocess.Popen, records, deadline: float | None) -> str:
    """Feed *records* to *proc*'s stdin as FASTQ, then wait for it and return its output. A
    timer kills the process at the deadline even if it has stopped reading. An error from the
    stream (unreadable reads, or the deadline passing between reads) kills the process and
    propagates."""
    chunks: list[str] = []
    reader = threading.Thread(target=lambda: chunks.append(proc.stdout.read()), daemon=True)
    reader.start()
    timed_out = threading.Event()
    timer = None
    try:
        left = _time_left(deadline)
        if left is not None:
            def expire():
                timed_out.set()
                _kill_proc_tree(proc.pid)
            timer = threading.Timer(left, expire)
            timer.daemon = True
            timer.start()
        it = iter(records)
        while True:
            batch = list(itertools.islice(it, 64))     # stream errors propagate from here
            if not batch:
                break
            try:
                proc.stdin.write("".join(f"{r.header}\n{r.seq}\n{r.plus}\n{r.qual}\n"
                                         for r in batch))
            except OSError:
                break          # the aligner stopped reading (it failed or was killed); see rc
        try:
            proc.stdin.close()
        except OSError:
            pass
        proc.wait(timeout=_time_left(deadline))
    except subprocess.TimeoutExpired as exc:
        _kill_quietly(proc)
        raise _PassTimeout() from exc
    except BaseException:
        _kill_quietly(proc)
        raise
    finally:
        if timer is not None:
            timer.cancel()
        reader.join(timeout=30)
    if timed_out.is_set():
        raise _PassTimeout()
    return "".join(chunks)


def _align_command(tools, draft_path: Path, res: dict, threads: int) -> list[str]:
    """mini_align, reading the reads from stdin. -f rebuilds the draft's indexes, so an index
    left beside a same-named draft by an earlier run can never be reused."""
    return [tools[2], "-i", "-", "-r", os.path.realpath(draft_path), "-p", "calls_to_draft",
            "-t", str(threads), "-f", "-m", *res["align_params"].split()]


def _take_alignment(src: Path, work_dir: Path, key: str) -> bool:
    """Move the read alignment in *src* (an earlier pass's working dir) into *work_dir* when the
    alignment this pass would make (*key*) made it; False, and nothing used, otherwise."""
    try:
        if (src / _ALIGN_KEY).read_text(encoding="utf-8") != key:
            return False
        for name in _ALIGNMENT:
            os.replace(src / name, work_dir / name)
    except OSError:
        return False
    return True


def _medaka_direct(records, draft_path: Path, work_dir: Path, tools, res: dict, threads: int,
                   env: dict, deadline: float | None, child: _MedakaChild, *,
                   aligned: bool = False) -> tuple[int, str]:
    """medaka_consensus's alignment, inference and stitching, run directly; *aligned*: the
    alignment is already in *work_dir*. Returns ``(returncode, output)`` of the first step that
    failed, or of the last one."""
    medaka = tools[0]
    draft = os.path.realpath(draft_path)
    output = []
    # 1. mini_align
    if not aligned:
        proc = _start(_align_command(tools, draft_path, res, threads), env, cwd=work_dir,
                      stdin=subprocess.PIPE)
        output.append(_stream_into(proc, records, deadline))
        if proc.returncode != 0:
            return proc.returncode, "".join(output)
    # 2. medaka inference and 3. medaka sequence, with the wrapper's arguments, in one process.
    steps = [
        ["inference", "calls_to_draft.bam", "consensus_probs.hdf", "--model",
         res["model"], "--batch_size", _WRAPPER_BATCH_SIZE, "--threads", str(threads)],
        ["sequence", "consensus_probs.hdf", draft, "consensus.fasta",
         "--threads", str(threads)] + (["--no-fillgaps"] if res["rle"] else []),
    ]
    returncode, out = child.steps(medaka, steps, work_dir, deadline)
    output.append(out)
    return returncode, "".join(output)


def _r9_note(reads_path: Path, n: int = 50) -> str:
    """" on R9 reads" when the first reads' headers name an R9 basecaller model (the default
    bacterial model is for R10.4.1), else ""."""
    opener = gzip_open if str(reads_path).endswith(".gz") else open
    try:
        with opener(reads_path, "rt", encoding="utf-8", errors="replace") as fh:
            for k, line in enumerate(fh):
                if k >= 4 * n:
                    break
                if k % 4 == 0 and any(m in line.lower() for m in ("dna_r9", "r941", "r9.4")):
                    return " on R9 reads"
    except (OSError, EOFError):
        pass
    return ""


def _polish_direct(barcode: str, draft_path: Path, reads_path: Path, work_dir: Path, tools, *,
                   bacteria: bool, model_arg: str | None, polisher: str, threads: int,
                   max_depth: float, env: dict, deadline: float | None, counts: dict,
                   reuse: Path | None = None):
    """Polish without medaka_consensus, with the read alignment in *reuse* (an earlier pass's
    working dir) if it was made as this pass would make it. Returns ``(returncode, output,
    polisher)``, or None to fall back to the wrapper (decided before anything is aligned; when
    the model check failed, ``counts["model_check"]`` says why)."""
    shutil.rmtree(work_dir, ignore_errors=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    records = _medaka_records(barcode, reads_path, draft_path, max_depth, counts, deadline)
    peek = list(itertools.islice(records, _MODEL_PEEK))
    child = _medaka_session(tools[1], env)
    try:
        res = _resolve_model(child, bacteria, model_arg, peek, work_dir, deadline)
        named_bacterial = False
        if res is not None and "incompatible" in res:
            # What medaka_consensus --bacteria refuses: reads whose headers carry no basecaller
            # metadata. Name the same bacterial methylation model explicitly, as its error asks.
            log.info("%s: --bacteria rejected these reads (no basecaller metadata in the FASTQ "
                     "headers); retrying with -m %s", barcode, _BACTERIAL_MODEL)
            res = _resolve_model(child, False, _BACTERIAL_MODEL, peek, work_dir, deadline)
            named_bacterial = True
        if "error" in res:
            counts["model_check"] = res["error"]
            return None
        if res["rle"] or res["needs_dwells"]:
            return None
        key = json.dumps([_align_command(tools, draft_path, res, threads), str(reads_path),
                          max_depth])
        aligned = reuse is not None and _take_alignment(reuse, work_dir, key)
        if aligned:
            log.info("%s: this pass uses the previous pass's read alignment", barcode)
        returncode, output = _medaka_direct(itertools.chain(peek, records), draft_path,
                                            work_dir, tools, res, threads, env, deadline, child,
                                            aligned=aligned)
    finally:
        child.stop()       # whatever happened, never leave it (or a step's children) running
    if returncode == 0:
        try:
            (work_dir / _ALIGN_KEY).write_text(key, encoding="utf-8")
        except OSError:
            pass           # costs a later pass its reuse, nothing else
    if counts["sampled"] and not aligned:
        log.info("%s: polishing on %d reads (~%.0fx cap)", barcode, counts["sampled"], max_depth)
    if counts["cut"] and not aligned:
        log.info("%s: cut %d reads at the draft's origin for Medaka", barcode, counts["cut"])
    if named_bacterial and returncode == 0:
        polisher = f"bacterial methylation ({_BACTERIAL_MODEL})" + _r9_note(reads_path)
    return returncode, output, polisher


def _polish_wrapper(barcode: str, draft_path: Path, reads_path: Path, out_dir: Path,
                    work_dir: Path, *, medaka_cmd: str, bacteria: bool, model_arg: str | None,
                    polisher: str, threads: int, max_depth: float, env: dict,
                    deadline: float | None, counts: dict):
    """Polish through medaka_consensus (or a custom --medaka-cmd) with read files on disk.
    Returns ``(returncode, output, polisher)``."""
    medaka_reads, counts["sampled"] = _depth_capped_reads(
        barcode, reads_path, draft_path, out_dir, max_depth, deadline=deadline)
    medaka_reads, counts["cut"] = _split_at_origin(barcode, medaka_reads, draft_path, out_dir,
                                                   deadline=deadline)
    cmd = shlex.split(medaka_cmd) + [
        "-i", str(medaka_reads), "-d", str(draft_path),
        "-o", str(work_dir), "-t", str(threads),
    ]
    # --bacteria selects Medaka's bacterial methylation model and overrides -m.
    if bacteria:
        cmd += ["--bacteria"]
    elif model_arg:
        cmd += ["-m", model_arg]
    shutil.rmtree(work_dir, ignore_errors=True)    # never reuse an earlier run's alignment
    proc = _start(cmd, env)
    stdout = _wait(proc, deadline)
    returncode = proc.returncode
    # Reads with stripped headers carry no basecaller metadata, so --bacteria refuses. Retry
    # naming the same bacterial methylation model explicitly (what Medaka's error asks for)
    # instead of shipping an un-polished draft.
    if returncode != 0 and bacteria and _BACTERIA_INCOMPATIBLE in (stdout or ""):
        log.info("%s: --bacteria rejected these reads (no basecaller metadata in the FASTQ "
                 "headers); retrying with -m %s", barcode, _BACTERIAL_MODEL)
        shutil.rmtree(work_dir, ignore_errors=True)
        retry = [c for c in cmd if c != "--bacteria"] + ["-m", _BACTERIAL_MODEL]
        proc = _start(retry, env)
        stdout = _wait(proc, deadline)
        returncode = proc.returncode
        if returncode == 0:
            polisher = f"bacterial methylation ({_BACTERIAL_MODEL})" + _r9_note(reads_path)
    return returncode, stdout, polisher


def _prune_work_dir(work_dir: Path, keep: tuple = ()) -> int:
    freed = 0
    for name in (*_WORK_HEAVY, _ALIGN_KEY):
        if name in keep:
            continue
        f = work_dir / name
        try:
            if f.is_file():
                freed += f.stat().st_size
                f.unlink()
        except OSError:
            pass
    for mmi in work_dir.glob("*.mmi"):               # minimap2 index, also regenerable
        try:
            freed += mmi.stat().st_size
            mmi.unlink()
        except OSError:
            pass
    return freed


def _fasta_length(path: Path) -> int:
    total = 0
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def _deliver_unpolished(
    draft_path: Path, out_path: Path, max_overlap: int
) -> tuple[Path, int, int] | None:
    """Write the un-polished draft as the deliverable when Medaka fails.

    Fail-loud fallback (Feature 02): a broken polish must not discard a good assembly
    NOR pass off a zero-length final as success. The draft is delivered as it is (refine
    already settled its seam from the reads) and ``(out_path, length, 0)`` returned. Returns
    ``None`` when the draft is unreadable/empty (then there is genuinely nothing to ship
    and the caller marks a hard ``failed``).
    """
    try:
        records = _read_fasta(draft_path)
    except OSError:
        return None
    if not records:
        return None
    length = sum(len(seq) for _, seq in records)
    if length <= 0:
        return None
    _write_fasta(out_path, records)
    return out_path, length, 0


def _find_reads(reads_dir: Path, barcode: str) -> Path | None:
    for suffix in FASTQ_SUFFIXES:
        candidate = reads_dir / f"{barcode}{suffix}"
        if candidate.exists():
            return candidate
    return None


def _error_line(output: str) -> str:
    lines = [ln.strip() for ln in output.splitlines() if ln.strip()]
    errors = [ln for ln in lines if "error" in ln.lower()]
    if errors:
        return " | ".join(errors[-2:])
    return lines[-1] if lines else "(no output)"


def _reads_are_hac(reads_path: Path, n: int = 50) -> bool:
    """True when the first reads' headers name a hac basecaller model (Dorado's
    ``..._hac@v...``, in RG:Z: or basecall_model_version_id=)."""
    try:
        opener = gzip_open if str(reads_path).endswith(".gz") else open
        with opener(reads_path, "rt", encoding="utf-8", errors="replace") as fh:
            for k, line in enumerate(fh):
                if k >= 4 * n:
                    break
                if k % 4 == 0 and "_hac@" in line:
                    return True
    except (OSError, EOFError):
        pass
    return False


def polish_barcode(
    barcode: str,
    draft_path: Path,
    reads_path: Path | None,
    out_dir: Path,
    *,
    model: str | None = None,
    threads: int = 1,
    medaka_cmd: str = "medaka_consensus",
    max_overlap: int = 200,
    bacteria: bool = False,
    timeout: int = 0,
    max_depth: float = 0.0,
    progress: "BarcodeProgress | None" = None,
    hac_hybrid: bool = False,
    basecaller: str = "",
    offline: bool = False,
) -> PolishResult:
    """Polish one barcode's draft with Medaka.

    *basecaller* (``--basecaller-model``) picks the model from the basecaller named instead of
    the reads' headers (medaka_models.basecaller_plan); "" keeps the path from before 1.3.1,
    line for line. *offline*: a model that isn't installed errors the barcode (ModelMissing).

    On any Medaka failure (non-zero exit, no ``consensus.fasta``, or an *empty*
    consensus) this does NOT return an empty success: it delivers the un-polished draft
    as the final FASTA and marks ``status="polish_failed"`` with the reason (a loud WARN
    in QC), so a broken polish neither discards a good assembly nor ships a zero-length
    result. Only when there is no draft to fall back to is the status a hard ``failed``.
    """
    if progress is not None:
        progress.start(barcode, 0)
    start = time.perf_counter()

    if reads_path is None:
        elapsed = time.perf_counter() - start
        if progress is not None:
            progress.finish()
        log.warning("%s: no reads found for polishing, skipped", barcode)
        return PolishResult(barcode, None, None, "no_reads", elapsed)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)     # don't depend on the caller having made it
    work_dir = out_dir / barcode
    # hac reads get the hac model, which Medaka picks from their headers, as EPI2ME does. On
    # the 384 hac benchmark drafts the bacterial methylation model reproduced 339 designs
    # exactly and the hac model 343: the bacterial model adds a base to long C/G runs in hac
    # reads, the hac model miscalls some methylated GATC sites (barcode50). Taking the
    # bacterial call at Dam/Dcm sites as well rested on that one design, and without it was
    # worse than the hac model alone. sup reads keep the bacterial model.
    plan = None
    if basecaller:
        from .. import medaka_models
        plan = medaka_models.basecaller_plan(basecaller, bacteria,
                                             medaka_models.catalogue(medaka_cmd))
        log.info("%s: polishing for the basecaller model given (%s): %s", barcode, basecaller,
                 plan.label)
        hac = plan.hybrid
    else:
        hac = bacteria and _reads_are_hac(Path(reads_path))
    # the bacterial model's pass reuses this pass's read alignment (see _ALIGNMENT)
    keep = (*_ALIGNMENT, _ALIGN_KEY) if hac and hac_hybrid else ()
    try:
        (output, polished_length, status, trimmed_overlap, note, polisher,
         reads_sampled) = _polish(barcode, Path(draft_path), Path(reads_path), out_dir, work_dir,
                                  model=(plan.model if plan else "auto" if hac else model),
                                  threads=threads,
                                  medaka_cmd=medaka_cmd, max_overlap=max_overlap,
                                  bacteria=(False if plan or hac else bacteria),
                                  timeout=timeout, max_depth=max_depth,
                                  **({"offline": True} if offline else {}))
    finally:
        # The reads handed to Medaka are transient (the full reads are still where they were).
        # Their names are fixed, so this clears them on every exit path, including an error
        # part-way through writing one and Medaka not being installed.
        for suffix in (_SAMPLE_SUFFIX, _SPLIT_SUFFIX):
            transient = out_dir / f"{barcode}{suffix}"
            if transient != Path(reads_path):
                transient.unlink(missing_ok=True)
        freed = _prune_work_dir(work_dir, keep=keep)
        if freed:
            log.debug("%s: freed %.0f MB of Medaka working files", barcode, freed / 1024**2)
    try:
        if plan is not None and status == "ok":
            polisher = plan.label
        elif hac and plan is None:
            polisher = f"hac model, matched to the reads ({polisher})"
        if hac and hac_hybrid and status == "ok" and output is not None:
            polisher, polished_length, note = _hac_strand_hybrid(
                barcode, Path(draft_path), Path(reads_path), out_dir, Path(output), polisher,
                polished_length, note, threads=threads, medaka_cmd=medaka_cmd,
                max_overlap=max_overlap, timeout=timeout, max_depth=max_depth,
                alignment=work_dir, **({"offline": True} if offline else {}))
    finally:
        if keep:
            _prune_work_dir(work_dir)        # the alignment, if the second pass did not take it

    elapsed = time.perf_counter() - start
    if progress is not None:
        progress.finish()
    return PolishResult(barcode, output, polished_length, status, elapsed,
                        trimmed_overlap, note, model=polisher, reads_sampled=reads_sampled)


def _reraise_job_timeout(exc: BaseException) -> None:
    """Re-raise the portal job queue's time limit. RQ stops an overrunning job by raising its
    timeout inside it, and that is an Exception: a catch-all here took it for a failed polish,
    so the job ran on past its limit. On the command line rq is absent and nothing raises it."""
    try:
        from rq.timeouts import BaseTimeoutException
    except ImportError:
        return
    if isinstance(exc, BaseTimeoutException):
        raise exc


def _hac_strand_hybrid(barcode, draft_path, reads_path, out_dir, output, polisher,
                       polished_length, note, *, threads, medaka_cmd, max_overlap, timeout,
                       max_depth, alignment=None, offline=False):
    """Polish hac reads with the bacterial model too, and combine the two by
    the full strand rule (steps/strand_hybrid). The combined sequence replaces *output*; the
    bacterial polish is kept in _bacterial/ for provenance. If the second pass fails, the hac
    polish stands, and the note and the label say so (HYBRID_PASS_FAILED): QC warns and the
    command line lists it, where it was dropped with a log line and the sample could pass on
    the hac model alone. *alignment*: the hac pass's working dir, whose read alignment this
    pass takes if it would align the same. Returns (polisher, polished_length, note)."""
    from . import strand_hybrid
    out_b = out_dir / "_bacterial"
    out_b.mkdir(parents=True, exist_ok=True)
    work_b = out_b / barcode

    def failed(why: str):
        log.warning("%s: bacterial pass for the strand hybrid failed (%s); keeping the hac "
                    "polish", barcode, why)
        what = f"{HYBRID_PASS_FAILED} ({why}); hac model only"
        return f"{polisher}; hac model only", polished_length, f"{note}; {what}" if note else what

    try:
        out_path_b, _, status_b, _, note_b, _, _ = _polish(
            barcode, draft_path, reads_path, out_b, work_b, model=_BACTERIAL_MODEL,
            threads=threads, medaka_cmd=medaka_cmd, max_overlap=max_overlap, bacteria=False,
            timeout=timeout, max_depth=max_depth, reuse_alignment=alignment,
            **({"offline": True} if offline else {}))
    except ModelMissing:
        raise                         # offline with the model missing: the barcode errors
    except Exception as exc:          # noqa: BLE001 - the hac polish is still delivered
        _reraise_job_timeout(exc)
        return failed(f"{type(exc).__name__}: {exc}")
    finally:
        for suffix in (_SAMPLE_SUFFIX, _SPLIT_SUFFIX):
            transient = out_b / f"{barcode}{suffix}"
            if transient != Path(reads_path):
                transient.unlink(missing_ok=True)
        _prune_work_dir(work_b)
    if status_b != "ok" or out_path_b is None:
        return failed(note_b or status_b)
    try:
        (name, a), = _read_fasta(output)
        (_, b), = _read_fasta(Path(out_path_b))
        seq, stats = strand_hybrid.combine(a, b, reads_path)
    except Exception as exc:          # noqa: BLE001 - the hac polish is still delivered
        _reraise_job_timeout(exc)
        return failed(f"combining the two polishes: {type(exc).__name__}: {exc}")
    _write_fasta(output, [(name, seq)])
    msg = (f"hac + bacterial models, strand rule: {stats['switched']} of {stats['blocks']} "
           f"differences from the bacterial model")
    log.info("%s: %s", barcode, msg)
    return (f"{polisher}; {msg}", len(seq), f"{note}; {msg}" if note else msg)


def _offline_check(bacteria: bool, model_arg: str | None, reads_path: Path,
                   medaka_cmd: str) -> None:
    """Raise ModelMissing when this pass's model isn't installed: the bacterial model under
    --bacteria (named, if Medaka refuses the reads); the model asked for; else the one Medaka
    picks from the reads' headers (its default when they name none)."""
    from .. import medaka_models
    cat = medaka_models.catalogue(medaka_cmd)
    if cat is None:
        return
    if bacteria:
        name = cat.bacterial
    elif model_arg:
        name = model_arg
    else:
        found = medaka_models.reads_models({"reads": Path(reads_path)}).get("reads")
        name = found or cat.default_consensus
    medaka_models.check_offline(name, cat, OFFLINE_WHERE)


def _polish(barcode: str, draft_path: Path, reads_path: Path, out_dir: Path, work_dir: Path, *,
            model, threads, medaka_cmd, max_overlap, bacteria, timeout, max_depth,
            reuse_alignment=None, offline=False):
    """Run Medaka on the prepared reads and deliver the polished (or, on failure, the draft)
    sequence. Returns ``(output, polished_length, status, trimmed_overlap, note, polisher,
    reads_sampled)``; the caller removes any transient read files whatever happens here.

    ``timeout`` is the whole pass's budget: preparing the reads, the model check, alignment,
    inference and stitching. On running out, the running tool and its children are killed
    (see assemble._kill_proc_tree, never the portal's work-horse) and the un-polished draft is
    delivered. A pathological input can wedge Medaka indefinitely; with no cap it blocks the
    whole batch, like the Flye barcode45 hang. timeout<=0 means no cap (the CLI default).
    """
    # --bacteria selects Medaka's bacterial methylation model and overrides -m.
    model_arg = None if bacteria else (model if model and model.lower() != "auto" else None)
    polisher = "bacterial methylation (--bacteria)" if bacteria else (model_arg or "auto")

    out_path = out_dir / f"{barcode}.fasta"
    output: Path | None = None
    polished_length: int | None = None
    trimmed_overlap = 0
    note = ""
    # Medaka parallelises across contigs/regions, so a single small plasmid barely uses -t; the
    # real lever for a one-contig polish is the ML/BLAS backend's intra-op thread count, set via
    # these env vars. Together with -t (alignment) this lets polish actually use `threads`.
    env = os.environ.copy()
    if threads and threads > 0:
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "TF_NUM_INTRAOP_THREADS"):
            env[var] = str(threads)
    deadline = time.monotonic() + timeout if timeout and timeout > 0 else None
    counts = {"sampled": 0, "cut": 0}
    if offline:                       # before Medaka can try to download it
        _offline_check(bacteria, model_arg, reads_path, medaka_cmd)
    try:
        done = None
        tools = _direct_tools(medaka_cmd)
        if tools is not None:
            done = _polish_direct(barcode, draft_path, reads_path, work_dir, tools,
                                  bacteria=bacteria, model_arg=model_arg, polisher=polisher,
                                  threads=threads, max_depth=max_depth, env=env,
                                  deadline=deadline, counts=counts, reuse=reuse_alignment)
        if done is None:
            done = _polish_wrapper(barcode, draft_path, reads_path, out_dir, work_dir,
                                   medaka_cmd=medaka_cmd, bacteria=bacteria,
                                   model_arg=model_arg, polisher=polisher, threads=threads,
                                   max_depth=max_depth, env=env, deadline=deadline,
                                   counts=counts)
        returncode, stdout, polisher = done
    except _PassTimeout:
        returncode = -1
        stdout = f"ERROR: Medaka exceeded the {timeout}s timeout"
        log.warning("%s: Medaka exceeded the %ds timeout; killed and treating as a polish "
                    "failure (the un-polished draft is delivered).", barcode, timeout)
    except _ReadsUnreadable as exc:
        returncode = 1
        stdout = f"ERROR: could not read the reads for Medaka ({exc})"
    except Exception as exc:          # noqa: BLE001 - what stops Medaka running is a failed polish
        _reraise_job_timeout(exc)
        # its Python or the wrapper missing, the portal's Medaka host raising, a full disk:
        # these errored the whole barcode, so the cause never reached QC or the run's end
        returncode = None
        stdout = f"Medaka could not run: {type(exc).__name__}: {exc}"
    reads_sampled = counts["sampled"]

    consensus = work_dir / "consensus.fasta"
    if returncode == 0 and consensus.exists():
        # Trim any terminal self-overlap (wrap-around circular redundancy) before
        # writing the final FASTA, so the deliverable carries no duplicated seam.
        # Undo any substitution Medaka made against overwhelming read evidence (see
        # _guard_medaka_substitutions). Read support comes from refine's per-base calls,
        # written next to the draft; without that file this is a no-op.
        calls = _read_base_calls(draft_path)
        guarded = []
        reverted = 0
        draft_seq = _read_fasta(draft_path)
        draft_seq = draft_seq[0][1] if draft_seq else ""
        for name, seq in _read_fasta(consensus):
            seq, n_rev = _guard_medaka_substitutions(draft_seq, seq, calls)
            reverted += n_rev
            guarded.append((name, seq))
        if reverted:
            log.info("%s: kept the reads' base at %d position(s) Medaka had substituted "
                     "against >=%.0f%% read support", barcode, reverted,
                     _GUARD_MIN_AGREEMENT * 100)
        # No sequence-only seam trim: refine's read pileup on the doubled draft already
        # removed a real duplicated seam, and trimming any exact start == end cut whole
        # units off a correct plasmid that starts inside an exact tandem array.
        records = [(name, (seq, 0)) for name, seq in guarded]
        length = sum(len(trimmed) for _, (trimmed, _) in records)
        if length > 0:
            trimmed_overlap = sum(cut for _, (_, cut) in records)
            out_records = [(name, trimmed) for name, (trimmed, _) in records]
            _write_fasta(out_path, out_records)
            if trimmed_overlap:
                log.info("%s: trimmed %d bp terminal self-overlap", barcode, trimmed_overlap)
            output = out_path
            polished_length = length
        else:
            note = "Medaka produced an empty consensus"
    elif returncode is None:
        note = stdout
    elif returncode != 0:
        note = f"Medaka exit {returncode}: {_error_line(stdout)}"
    else:
        note = "Medaka produced no consensus.fasta"
    if counts.get("model_check"):
        # the same model through medaka_consensus, but not silently
        fallback = (f"Medaka's model check failed ({counts['model_check']}), so it ran "
                    f"through {_MEDAKA_WRAPPER}")
        note = f"{note}; {fallback}" if note else fallback

    status = "ok"
    if output is None:
        # Fail loud, but DELIVER the un-polished draft (labelled) rather than nothing.
        delivered = _deliver_unpolished(draft_path, out_path, max_overlap)
        if delivered is not None:
            output, polished_length, trimmed_overlap = delivered
            status = "polish_failed"
            log.warning("%s: Medaka polish failed (%s); delivering un-polished draft (%d bp)",
                        barcode, note, polished_length)
        else:
            status = "failed"
            log.warning("%s: Medaka polish failed (%s) and no draft to deliver", barcode, note)

    return output, polished_length, status, trimmed_overlap, note, polisher, reads_sampled


def _polish_worker(task) -> PolishResult:
    (barcode, draft_path, reads_path, out_dir, model, threads,
     medaka_cmd, max_overlap, bacteria, timeout, max_depth, hac_hybrid, basecaller,
     offline) = task
    return polish_barcode(
        barcode, draft_path, reads_path, out_dir,
        model=model, threads=threads, medaka_cmd=medaka_cmd,
        max_overlap=max_overlap, bacteria=bacteria, timeout=timeout,
        max_depth=max_depth, progress=None, hac_hybrid=hac_hybrid,
        **({"basecaller": basecaller} if basecaller else {}),
        **({"offline": True} if offline else {}),
    )


def write_summary(path: Path, results: list[PolishResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("barcode\tpolished_length\ttrimmed_overlap\tstatus\tnote\tmodel\treads_sampled\n")
        for r in results:
            length = "" if r.polished_length is None else str(r.polished_length)
            note = (r.note or "").replace("\t", " ").replace("\n", " ").replace("\r", " ")
            model = (r.model or "").replace("\t", " ").replace("\n", " ").replace("\r", " ")
            fh.write(f"{r.barcode}\t{length}\t{r.trimmed_overlap}\t{r.status}\t{note}\t{model}"
                     f"\t{r.reads_sampled}\n")


def run(
    drafts_dir: Path,
    reads_dir: Path,
    output_dir: Path,
    *,
    processes: int = 1,
    model: str | None = None,
    threads: int = 1,
    medaka_cmd: str = "medaka_consensus",
    max_overlap: int = 200,
    bacteria: bool = False,
    timeout: int = 0,
    max_depth: float = 0.0,
    progress: "BarcodeProgress | None" = None,
    hac_hybrid: bool = False,
    basecaller: str = "",
    offline: bool = False,
) -> list[PolishResult]:
    """Polish every consensus FASTA in *drafts_dir* using reads from *reads_dir*."""
    drafts_dir = Path(drafts_dir)
    reads_dir = Path(reads_dir)
    output_dir = Path(output_dir)
    processes = max(1, processes)

    output_dir.mkdir(parents=True, exist_ok=True)
    drafts = sorted(drafts_dir.glob("*.fasta"))
    if not drafts:
        # No consensus was reconciled — e.g. nothing assembled, or no alignment survived.
        # That's a genuine FAILURE of the sample, not a pipeline crash: skip polishing so
        # the run completes with "no assembly produced" (a FAIL verdict) instead of raising
        # and erroring the whole job.
        log.warning("no consensus FASTA in %s — assembly failed, nothing to polish", drafts_dir)
        write_summary(output_dir / SUMMARY_FILENAME, [])   # marker so the stage reads 'done'
        return []

    tasks = [
        (draft.stem, draft, _find_reads(reads_dir, draft.stem), output_dir,
         model, threads, medaka_cmd, max_overlap, bacteria, timeout, max_depth, hac_hybrid,
         basecaller, offline)
        for draft in drafts
    ]

    results: list[PolishResult] = []
    if processes == 1:
        for bc, draft, reads, od, mdl, th, mcmd, mov, bact, tmo, mdep, hyb, bcm, off in tasks:
            results.append(
                polish_barcode(bc, draft, reads, od, model=mdl, threads=th,
                               medaka_cmd=mcmd, max_overlap=mov, bacteria=bact,
                               timeout=tmo, max_depth=mdep, progress=progress,
                               hac_hybrid=hyb,
                               **({"basecaller": bcm} if bcm else {}),
                               **({"offline": True} if off else {}))
            )
    else:
        with mp.Pool(processes=processes) as pool:
            for result in pool.imap_unordered(_polish_worker, tasks):
                results.append(result)
                if progress is not None:
                    progress.complete(result.barcode, 0, result.seconds)
        results.sort(key=lambda r: r.barcode)

    write_summary(output_dir / SUMMARY_FILENAME, results)
    return results

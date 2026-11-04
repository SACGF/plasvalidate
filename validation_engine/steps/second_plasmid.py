"""Say what the second plasmid is (1.2 #42): assemble it from the reads the delivered one leaves.

A sample the mixed-clone pass finds to be two plasmids (more than 10% of its plasmid-length
reads from a molecule the delivered sequence does not explain, from 25 such reads) was failed
as "not a single plasmid" and nothing more: barcode17's other plasmid on every flow cell is
barcode24's, and on FBC27848 barcode11 delivered barcode21's plasmid while its own design sat
in the reads it left. Here those reads are assembled as a sample of their own, ``<bc>_2``:

1. every read of 1 kb or more is mapped to the delivered sequence (doubled, for the circle),
   and the ones it does not explain end to end are kept (the mixed-clone pass's own rule),
   less those that map to E. coli;
2. they are run through the same pipeline as any barcode, in ``16_second/barcodes/<bc>_2``,
   with the mixed-clone, structural and second-plasmid checks off (no recursion), and given
   QC of their own;
3. the sequence is matched to the designs when the run has them (``reference_match.rank``),
   and, once every barcode is done, to the run's delivered plasmids (``crosscheck``).

Labels only: the sample's own verdict does not change.
"""

from __future__ import annotations

import dataclasses
import logging
from dataclasses import dataclass
from pathlib import Path

from ..fastq import gzip_open, iter_records, read_hash, shared_records, write_record

log = logging.getLogger(__name__)

SUMMARY_FILENAME = "second_plasmid_summary.tsv"
SUFFIX = "_2"                 # the second plasmid's sample name: <barcode>_2
MIN_SHARE = 0.10              # assembled above this share of the plasmid-length reads ...
MIN_READS = 25                # ... from at least this many of them (QC's MIN_CALL_READS)
MIN_READ_LEN = 1000           # shorter reads add little to an assembly
MAX_DEPTH = 600.0             # kept reads: at most this many x of the delivered length
OFF_NOTE = "switched off in this run's settings"   # qc's note on a check not run


@dataclass
class SecondResult:
    barcode: str
    status: str = "not_needed"    # not_needed | assembled | no_assembly | error
    share: float = 0.0            # the second-species share that triggered it
    reads_kept: int = 0           # unexplained reads handed to the assembly
    bases_kept: int = 0
    reads_ecoli: int = 0          # unexplained reads dropped as E. coli
    length: int | None = None
    circular: bool = False
    verdict: str = ""             # the second plasmid's own QC
    reasons: str = ""
    design: str = ""              # the closest design (with --references)
    design_differences: int | None = None
    error: str = ""


def needed(share: float | None, informative: int | None) -> bool:
    """Assemble when more than MIN_SHARE of the plasmid-length reads, and MIN_READS of them,
    come from a molecule the delivered sequence does not explain."""
    if not share or not informative:
        return False
    return share > MIN_SHARE and round(share * informative) >= MIN_READS


def _explained(hits, qlen: int, L: int, span_frac: float, identity: float) -> bool:
    longest = max(hits, key=lambda h: h.q_en - h.q_st, default=None)
    if longest is None:
        return False
    span = longest.q_en - longest.q_st
    return (span >= span_frac * min(qlen, L)
            and longest.mlen / max(1, longest.blen) >= identity)


def collect_reads(consensus: str, reads_path: Path, out_fastq: Path, *,
                  span_frac: float = 0.9, identity: float = 0.8,
                  ecoli_fasta: str | None = None, max_depth: float = MAX_DEPTH
                  ) -> tuple[int, int, int]:
    """Write the reads of 1 kb or more that *consensus* does not explain to *out_fastq*:
    those whose longest alignment covers less than ``span_frac`` of min(read, plasmid), or
    at under ``identity`` (the mixed-clone pass's rule). Reads that map to E. coli are left
    out. Past ``max_depth`` x the delivered length, the reads lowest in hash order are kept,
    so the same reads in any file order give the same set. Returns ``(reads, bases,
    ecoli_dropped)``."""
    import mappy  # lazy - worker env only

    L = len(consensus)
    aligner = mappy.Aligner(seq=consensus + consensus, preset="map-ont")
    if not aligner or L == 0:
        return 0, 0, 0
    eco = None
    if ecoli_fasta and Path(ecoli_fasta).is_file():
        from .heterogeneity import _genome_aligner
        eco = _genome_aligner(ecoli_fasta)
    buf = mappy.ThreadBuffer()
    cap = max_depth * L if max_depth and max_depth > 0 else None
    records = shared_records(reads_path)
    if records is not None and cap is not None:
        keep, bases, dropped = _collect_to_cap(records, aligner, eco, buf, L, cap,
                                               span_frac, identity)
        _write_kept(reads_path, out_fastq, keep)
        return len(keep), bases, dropped
    picked: list[tuple[float, str, int]] = []       # (hash, read ID, length)
    dropped = 0
    for rec in iter_records(reads_path):
        q = rec.seq.upper()
        if len(q) < MIN_READ_LEN:
            continue
        if _explained(list(aligner.map(q, buf=buf)), len(q), L, span_frac, identity):
            continue
        if eco is not None and _is_ecoli(eco, q, buf):
            dropped += 1
            continue
        picked.append((read_hash(rec), rec.header.split()[0], len(q)))
    picked.sort()
    keep: set[str] = set()
    bases = 0
    for _, name, n in picked:
        if cap is not None and bases >= cap:
            break
        keep.add(name)
        bases += n
    _write_kept(reads_path, out_fastq, keep)
    return len(keep), bases, dropped


def _is_ecoli(eco, q: str, buf) -> bool:
    return any((h.q_en - h.q_st) >= 0.5 * len(q) and h.mlen >= 0.8 * h.blen
               for h in eco.map(q, buf=buf))


def _collect_to_cap(records, aligner, eco, buf, L: int, cap: float, span_frac: float,
                    identity: float) -> tuple[set, int, int]:
    """:func:`collect_reads`'s ``(names kept, bases kept, E. coli dropped)``, for reads held
    in memory, without mapping every read to both genomes. The reads are walked in the order
    the kept ones are chosen in (hash, then ID, then length), so the reads kept are the first
    unexplained, not E. coli ones until the cap is reached, as before. Past the cap no read is
    kept, and only the count of unexplained reads that map to E. coli is still wanted: each read
    is mapped to E. coli first, and to the delivered sequence only when it is E. coli. Without
    an E. coli genome there is nothing past the cap to count."""
    order = sorted((read_hash(rec), rec.header.split()[0], len(rec.seq), i)
                   for i, rec in enumerate(records) if len(rec.seq) >= MIN_READ_LEN)
    keep: set[str] = set()
    bases = dropped = 0
    for _, name, n, i in order:
        q = records[i].seq.upper()
        if bases < cap:
            if _explained(list(aligner.map(q, buf=buf)), n, L, span_frac, identity):
                continue
            if eco is not None and _is_ecoli(eco, q, buf):
                dropped += 1
                continue
            keep.add(name)
            bases += n
        elif eco is None:
            break
        elif _is_ecoli(eco, q, buf) and not _explained(list(aligner.map(q, buf=buf)), n, L,
                                                         span_frac, identity):
            dropped += 1
    return keep, bases, dropped


def _write_kept(reads_path: Path, out_fastq: Path, keep: set) -> None:
    """The reads named in *keep*, in file order, to *out_fastq*."""
    out_fastq.parent.mkdir(parents=True, exist_ok=True)
    with gzip_open(out_fastq, "wt", compresslevel=1) as fh:
        for rec in iter_records(reads_path):
            if rec.header.split()[0] in keep:
                write_record(fh, rec)


def _load(path: Path) -> str:
    from .reorient import _longest_seq
    return (_longest_seq(path) or "") if path.is_file() else ""


def _design(seq: str, references: Path | None, inserts=()) -> tuple[str, int | None]:
    """The design *seq* differs from least, and by how many bases (None: not aligned)."""
    if references is None or not seq:
        return "", None
    from .. import reference_match
    try:
        ranked = reference_match.rank(seq, reference_match.all_records(references), inserts)
    except Exception as exc:                          # labels only: never fail the barcode
        log.warning("second plasmid: designs not usable: %s", exc)
        return "", None
    if not ranked:
        return "", None
    best = ranked[0]
    return best.name, (best.differences if best.aligned else None)


def _own_verdict(verdict: str, reasons: list[str]) -> tuple[str, str]:
    """The nested QC's verdict less its notes on the checks this step switches off itself:
    those are not findings about the second plasmid, so a WARN with nothing else is a PASS."""
    own = [r for r in reasons if OFF_NOTE not in r]
    if verdict == "WARN" and not own:
        verdict = "PASS"
    return verdict, "; ".join(own)


def run(barcode: str, final_fasta: Path, reads_path: Path, out_dir: Path, config, *,
        share: float | None, informative: int | None, references: Path | None = None,
        ecoli_fasta: str | None = None) -> SecondResult:
    """Assemble *barcode*'s second plasmid into ``out_dir`` when it is needed (see the module
    docstring) and write its summary. Never raises: a failure is recorded, not passed on."""
    from .. import pipeline, qc

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    res = SecondResult(barcode, share=round(share or 0.0, 4))
    if needed(share, informative):
        name = barcode + SUFFIX
        try:
            consensus = _load(Path(final_fasta)).upper()
            raw = out_dir / "reads" / name
            res.reads_kept, res.bases_kept, res.reads_ecoli = collect_reads(
                consensus, Path(reads_path), raw / f"{name}.fastq.gz", ecoli_fasta=ecoli_fasta)
            if res.reads_kept:
                sub_cfg = dataclasses.replace(config, het_enabled=False,
                                              structural_enabled=False, second_plasmid=False)
                nested = out_dir / "barcodes" / name
                br = pipeline.run_barcode(name, raw, nested, sub_cfg)
                if br.status == "error":
                    raise RuntimeError(br.error)
                pipeline.publish(out_dir)
                (raw / f"{name}.fastq.gz").unlink(missing_ok=True)
                rec = next((r for r in qc.run(out_dir) if r.barcode == name), None)
                seq = ""
                for sub in ("10b_polish", "10_reorient", "09_polish"):
                    seq = _load(nested / sub / f"{name}.fasta")
                    if seq:
                        break
                if seq:
                    res.status, res.length = "assembled", len(seq)
                    res.circular = bool(br.circular)
                    (out_dir / f"{name}.fasta").write_text(f">{name}\n{seq}\n",
                                                           encoding="utf-8")
                    res.design, res.design_differences = _design(
                        seq, references, getattr(config, "reference_inserts", ()))
                else:
                    res.status = "no_assembly"
                if rec is not None:
                    res.verdict, res.reasons = _own_verdict(rec.verdict, rec.reasons)
            else:
                res.status = "no_assembly"
        except Exception as exc:                      # labels only: never fail the barcode
            log.warning("%s: second plasmid not assembled: %s", barcode, exc)
            res.status, res.error = "error", f"{type(exc).__name__}: {exc}"
    write_summary(out_dir / SUMMARY_FILENAME, [res])
    return res


_COLUMNS = ["barcode", "status", "share", "reads_kept", "bases_kept", "reads_ecoli", "length",
            "circular", "verdict", "reasons", "design", "design_differences", "error"]


def write_summary(path: Path, results: list[SecondResult]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_COLUMNS) + "\n")
        for r in results:
            fh.write("\t".join(str(v).replace("\t", " ") for v in [
                r.barcode, r.status, r.share, r.reads_kept, r.bases_kept, r.reads_ecoli,
                "" if r.length is None else r.length, "yes" if r.circular else "no",
                r.verdict, r.reasons, r.design,
                "" if r.design_differences is None else r.design_differences, r.error,
            ]) + "\n")


def describe(row: dict[str, str] | None, match: tuple[str, int] | None = None,
             names: dict[str, str] | None = None) -> str:
    """One plain clause for the second-plasmid reason: what the reads the delivered sequence
    leaves assembled into, and what that matches. "" when nothing was assembled or tried."""
    if not row:
        return ""
    status = row.get("status", "")
    if status == "no_assembly":
        return "the reads this sequence leaves did not assemble into a plasmid"
    if status != "assembled":
        return ""
    try:
        text = f"the reads this sequence leaves assemble into a {int(row['length']):,} bp plasmid"
    except (KeyError, ValueError):
        return ""
    names = names or {}
    if match:
        other, n = match
        alias = names.get(other)
        who = f"{other} ({alias})" if alias and alias != other else other
        text += (f", {who}'s plasmid" + (" exactly" if n == 0
                                         else f" with {n} base{'s' if n != 1 else ''} different"))
    design, diffs = row.get("design", ""), row.get("design_differences", "")
    if design:
        text += (f"; closest design {design}" + (", identical" if diffs == "0"
                                                  else f", {diffs} differences" if diffs
                                                  else ", not aligned"))
    return text


def read_summary(path: Path) -> dict[str, dict[str, str]]:
    """``{barcode: row}`` from a (merged) summary; {} when there is none."""
    path = Path(path)
    if not path.is_file():
        return {}
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return {}
    head = lines[0].split("\t")
    return {row[0]: dict(zip(head, row)) for row in (ln.split("\t") for ln in lines[1:]) if row}

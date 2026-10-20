"""Benchmark PlasValidate output against an EPI2ME wf-clone-validation run.

For every sample EPI2ME produced a final assembly for, this compares our pipeline's
recovered plasmid to EPI2ME's and reports scientist-facing metrics + a verdict, so
you can state plainly: *we recovered every plasmid EPI2ME did, cleaner or the same.*

Comparison is circular-aware (a plasmid has no fixed start/strand): the shorter
sequence is aligned to the DOUBLED longer one, so rotation and terminal-redundancy
(circular over-read) differences don't masquerade as real variants. What remains —
base substitutions, internal indels, and any unaligned sequence — are the genuine
differences; the pure length difference is reported separately as redundancy_bp
(a cleanliness measure, not a sequence difference).

Bases of the LONGER sequence that the shorter one does not cover are also a genuine
difference (the shorter one is missing them), unless they are a >= 20 bp copy of the
sequence right next to them, i.e. real terminal redundancy. Without that check a
truncated assembly scored as CLEANER. Sequences are compared case-insensitively.

Verdicts
  IDENTICAL          same circular sequence, same length
  CLEANER            same circular sequence, ours shorter (EPI2ME carries terminal redundancy)
  SAME_LESS_CLEAN    same circular sequence, ours carries a few extra redundant bp
  DIFFERS            real base/indel difference (snps/indels/unaligned > 0)
  MISSING            EPI2ME produced a plasmid, we did not

"cleaner_or_same" (the headline claim) holds when there are zero real differences
and our sequence is no longer than EPI2ME's.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from .samplesheet import sanitize_alias
from .steps.reorient import _longest_seq, revcomp

_FASTA_SUFFIXES = (".fasta", ".fa", ".fna")

# Shortest uncovered stretch that can count as terminal redundancy rather than missing
# sequence (matches the seam-trim floor in reconcile/polish).
_MIN_REDUNDANCY_BP = 20


@dataclass
class SampleRow:
    barcode: str
    alias: str
    expected_size: int | None
    our_produced: bool = False
    our_len: int | None = None
    epi_len: int | None = None
    identity: float = 0.0
    snps: int = 0
    indel_bp: int = 0
    unaligned_bp: int = 0
    redundancy_bp: int = 0
    our_circular: str = ""
    our_features: int | None = None
    epi_features: int | None = None
    verdict: str = "MISSING"

    @property
    def real_diff(self) -> int:
        return self.snps + self.indel_bp + self.unaligned_bp

    @property
    def len_delta(self) -> int | None:
        if self.our_len is None or self.epi_len is None:
            return None
        return self.our_len - self.epi_len

    @property
    def claim_ok(self) -> bool:
        """True if we recovered the same circular sequence, no longer than EPI2ME."""
        return (
            self.our_produced
            and self.real_diff == 0
            and self.our_len is not None
            and self.epi_len is not None
            and self.our_len <= self.epi_len
        )


def load_sample_sheet(path: Path, barcodes=None) -> list[tuple[str, str, int | None]]:
    """(barcode, alias, approx_size) rows. With *barcodes* (the run's folder names) sheet
    barcodes are matched to them ignoring case and zero-padding (see samplesheet)."""
    from .samplesheet import load_sample_sheet as _load
    return [(e.barcode, e.alias, e.approx_size) for e in _load(path, barcodes)]


def _align_best(query: str, ref_doubled: str):
    """Best alignment of *query* to the doubled reference over both strands/presets."""
    import mappy

    for preset in ("asm5", "asm10", "asm20", "map-ont"):
        aligner = mappy.Aligner(seq=ref_doubled, preset=preset)
        if not aligner:
            continue
        best = None
        for q in (query, revcomp(query)):
            for hit in aligner.map(q):
                # We try both orientations explicitly, so only accept forward-strand
                # hits — then walking the CIGAR against q compares the right bases.
                if hit.strand != 1:
                    continue
                span = hit.q_en - hit.q_st
                if best is None or span > (best[0].q_en - best[0].q_st):
                    best = (hit, q)
        if best is not None:
            return best
    return None


def _uncovered_ref(ref_len: int, hit) -> tuple[int, int]:
    """(start, length) of the part of a circular reference that *hit* did not cover.

    *hit* is against the doubled reference, so the covered span is r_st..r_en and the
    uncovered remainder runs from r_en round to r_st + ref_len."""
    span = hit.r_en - hit.r_st
    return hit.r_en, max(0, ref_len - span)


def _is_terminal_redundancy(seq: str, start: int, length: int) -> bool:
    """True if seq[start:start+length] (circular) is a >= 20 bp exact copy of the bases
    immediately before or after it, i.e. a duplicated seam rather than unique sequence."""
    n = len(seq)
    if length < _MIN_REDUNDANCY_BP or length * 2 > n:
        return False
    dbl = seq + seq + seq
    s = start % n + n
    seg = dbl[s:s + length]
    return seg == dbl[s - length:s] or seg == dbl[s + length:s + 2 * length]


def compare_sequences(our: str, epi: str) -> dict:
    """Circular-aware comparison. Returns identity, snps, indel_bp, unaligned_bp, redundancy_bp."""
    our, epi = our.upper(), epi.upper()
    our_len, epi_len = len(our), len(epi)
    short, long_ = (our, epi) if our_len <= epi_len else (epi, our)
    redundancy_bp = abs(our_len - epi_len)

    res = _align_best(short, long_ + long_)
    if res is None:
        # No alignment => the whole shorter sequence is unaligned; it is NOT also N
        # substitutions. Reporting snps=len(short) double-counted those bases (they are
        # already in unaligned_bp) and inflated the SNP total. The DIFFERS verdict is
        # preserved by unaligned_bp; this matches compare_detail's failure branch.
        return {"identity": 0.0, "snps": 0, "indel_bp": 0,
                "unaligned_bp": len(short), "redundancy_bp": redundancy_bp, "aligned": False}

    hit, q = res
    ref2 = long_ + long_
    snps = ins = dele = 0
    r, qi = hit.r_st, hit.q_st
    for length, op in hit.cigar:
        if op == 0:                      # M: compare bases
            for i in range(length):
                if ref2[r + i] != q[qi + i]:
                    snps += 1
            r += length
            qi += length
        elif op == 1:                    # I: query (shorter) has extra bases
            ins += length
            qi += length
        elif op == 2:                    # D: longer has extra within the block
            dele += length
            r += length
        elif op == 3:
            r += length

    unaligned_bp = len(short) - (hit.q_en - hit.q_st)
    # Longer-side bases the shorter sequence never covers: missing sequence unless they
    # are a duplicated seam (terminal redundancy) on the longer side.
    u_start, u_len = _uncovered_ref(len(long_), hit)
    if u_len and not _is_terminal_redundancy(long_, u_start, u_len):
        unaligned_bp += u_len
    identity = hit.mlen / hit.blen if hit.blen else 0.0
    return {"identity": identity, "snps": snps, "indel_bp": ins + dele,
            "unaligned_bp": unaligned_bp, "redundancy_bp": redundancy_bp, "aligned": True}


def compare_detail(our: str, ref: str, *, want_msa: bool = True) -> dict:
    """Circular-aware, base-level comparison of an assembly (*our*) to a *ref* sequence.

    Aligns *our* (both strands) to the doubled reference so rotation/terminal redundancy
    don't masquerade as variants, then walks the CIGAR to produce a full variant list
    (ref-coordinate) and a base-for-base MSA (aligned reference / match / assembly rows).
    Returns identity, snps, indel_bp, unaligned_bp, missing_bp, redundancy_bp, aligned,
    variants, msa.

    ``missing_bp`` is reference sequence the assembly does not contain at all (e.g. bases
    lost at the circular seam). It is reported as a deletion variant and counted in
    ``indel_bp``, so a truncated assembly can never read as a clean match.
    """
    our, ref = our.upper(), ref.upper()
    our_len, ref_len = len(our), len(ref)
    redundancy_bp = abs(our_len - ref_len)
    base = {"identity": 0.0, "snps": 0, "indel_bp": 0, "unaligned_bp": our_len,
            "missing_bp": ref_len, "redundancy_bp": redundancy_bp, "aligned": False, "variants": [], "msa": None,
            "our_len": our_len, "ref_len": ref_len}
    if not our or not ref:
        return base
    res = _align_best(our, ref + ref)
    if res is None:
        return base
    hit, q = res
    # q is the plasmid, or its reverse complement when it aligned to the other strand
    minus = q is not our
    from .steps.variants import _base_matches
    dbl = ref + ref
    snps = ins = dele = 0
    variants: list[dict] = []
    ra: list[str] = []; qa: list[str] = []; ma: list[str] = []
    r, qi = hit.r_st, hit.q_st
    for length, op in hit.cigar:
        if op == 0:                                  # M
            for i in range(length):
                rc, qc = dbl[r + i], q[qi + i]
                ra.append(rc); qa.append(qc)
                if rc == qc:
                    ma.append("|")
                elif _base_matches(rc, qc):
                    ma.append(":")          # an IUPAC code in the design allows this base
                else:
                    snps += 1; ma.append(" ")
                    variants.append({"pos": (r + i) % ref_len + 1, "ref": rc, "alt": qc, "kind": "SNP"})
            r += length; qi += length
        elif op == 1:                                # I: assembly has extra bases
            seg = q[qi:qi + length]
            ra.append("-" * length); qa.append(seg); ma.append(" " * length)
            variants.append({"pos": r % ref_len + 1, "ref": "-", "alt": seg, "kind": "INS", "len": length})
            ins += length; qi += length
        elif op == 2:                                # D: reference has extra bases (missing in assembly)
            seg = dbl[r:r + length]
            ra.append(seg); qa.append("-" * length); ma.append(" " * length)
            variants.append({"pos": r % ref_len + 1, "ref": seg, "alt": "-", "kind": "DEL", "len": length})
            dele += length; r += length
        elif op == 3:
            r += length
    # Reference bases outside the aligned span are absent from the assembly: a deletion.
    u_start, missing_bp = _uncovered_ref(ref_len, hit)
    if missing_bp:
        # read round the circle: the hit may sit in the second copy, and cutting the doubled
        # reference past its end gave a short or empty stretch
        s0 = u_start % ref_len
        seg = dbl[s0:s0 + missing_bp]
        ra.append(seg); qa.append("-" * missing_bp); ma.append(" " * missing_bp)
        variants.append({"pos": u_start % ref_len + 1, "ref": seg, "alt": "-", "kind": "DEL",
                         "len": missing_bp})
        dele += missing_bp
    unaligned_bp = our_len - (hit.q_en - hit.q_st)
    identity = hit.mlen / hit.blen if hit.blen else 0.0
    msa = None
    if want_msa:
        msa = {"ref": "".join(ra), "mid": "".join(ma), "qry": "".join(qa),
               "ref_start": hit.r_st % ref_len + 1, "ref_len": ref_len,
               # where the plasmid's row starts (0-based on the walked sequence) and whether
               # that is the plasmid's reverse complement, to number its row
               "qry_start": hit.q_st, "qry_len": our_len, "minus": minus}
    return {"identity": identity, "snps": snps, "indel_bp": ins + dele,
            "unaligned_bp": max(0, unaligned_bp), "missing_bp": missing_bp,
            "redundancy_bp": redundancy_bp,
            "aligned": True, "variants": variants, "msa": msa,
            "our_len": our_len, "ref_len": ref_len}


def exact_match(our: str, ref: str) -> bool:
    """Strict design check: the assembly IS the reference, circularly (any rotation or
    strand), base for base and at the same length. No differences, nothing missing, and
    no extra (redundant) sequence."""
    if not our or not ref or len(our) != len(ref):
        return False
    d = compare_detail(our, ref, want_msa=False)
    return d["aligned"] and d["snps"] + d["indel_bp"] + d["unaligned_bp"] == 0


def _verdict(row: SampleRow) -> str:
    if not row.our_produced:
        return "MISSING"
    if row.real_diff > 0:
        return "DIFFERS"
    if row.len_delta == 0:
        return "IDENTICAL"
    if row.len_delta is not None and row.len_delta < 0:
        return "CLEANER"
    return "SAME_LESS_CLEAN"


def _stage_root(run_dir: Path, barcode: str) -> Path:
    """Where this barcode's stage outputs live — supports both layouts:

      * **merged** (CLI ``auto``):  ``run_dir/09_polish/<barcode>.fasta``
      * **per-barcode** (web/portal): ``run_dir/<barcode>/09_polish/<barcode>.fasta``

    Auto-detected per barcode, so a run dir mixing the two still resolves.
    """
    sub = run_dir / barcode
    if (sub / "09_polish").is_dir() or (sub / "08_reconcile").is_dir():
        return sub
    return run_dir


def _deliverable_dir(run_dir: Path, barcode: str) -> Path | None:
    """The packaged-deliverable folder for a barcode, if this is a delivered run.

    The packaged (customer-facing) layout drops the numbered stage dirs and ships one
    folder per barcode named ``<barcode>_<barcode>/`` holding ``<barcode>.final.fasta``,
    ``<barcode>.annotations.csv``, ``<barcode>.annotations.gbk`` and the HTML report —
    e.g. what ``FBC24981_all_validations.zip`` unpacks to. Returns the folder if it
    carries this barcode's final FASTA, else None.
    """
    cand = run_dir / f"{barcode}_{barcode}"
    if (cand / f"{barcode}.final.fasta").exists():
        return cand
    return None


def _find_our_final(run_dir: Path, barcode: str) -> Path | None:
    """Our most-processed sequence: prefer reorient, else polish, else delivered FASTA."""
    root = _stage_root(run_dir, barcode)
    for sub in ("10b_polish", "10_reorient", "09_polish"):
        for suffix in _FASTA_SUFFIXES:
            cand = root / sub / f"{barcode}{suffix}"
            if cand.exists():
                return cand
    deliv = _deliverable_dir(run_dir, barcode)
    if deliv is not None:
        return deliv / f"{barcode}.final.fasta"
    return None


def _find_epi_final(epi_dir: Path, alias: str) -> Path | None:
    cand = epi_dir / f"{sanitize_alias(alias)}.final.fasta"
    return cand if cand.exists() else None


def _count_our_features(run_dir: Path, barcode: str) -> int | None:
    csv_path = _stage_root(run_dir, barcode) / "11_annotate" / f"{barcode}_pLann.csv"
    if not csv_path.exists():
        deliv = _deliverable_dir(run_dir, barcode)
        csv_path = deliv / f"{barcode}.annotations.csv" if deliv else csv_path
    if not csv_path.exists():
        return None
    # Parse as CSV, not raw lines: annotation rows carry quoted fields with embedded
    # commas (and can span lines), so a line-count would over- or under-count.
    with open(csv_path, newline="", encoding="utf-8") as fh:
        return max(0, sum(1 for _ in csv.reader(fh)) - 1)  # minus header


def _count_epi_features(epi_dir: Path, alias: str) -> int | None:
    bed = epi_dir / f"{sanitize_alias(alias)}.annotations.bed"
    if not bed.exists():
        return None
    with open(bed, encoding="utf-8") as fh:
        return sum(1 for ln in fh if ln.strip())


def _our_circular(run_dir: Path, barcode: str) -> str:
    """'yes'/'no' for one barcode from its reconcile_summary.tsv, if present. Reads
    per-barcode so it works for both the merged and per-barcode-subtree layouts."""
    path = _stage_root(run_dir, barcode) / "08_reconcile" / "reconcile_summary.tsv"
    if not path.exists():
        # Delivered runs have no reconcile_summary; topology lives in the GenBank
        # LOCUS line (e.g. "... DNA circular SYN ...").
        deliv = _deliverable_dir(run_dir, barcode)
        if deliv is not None:
            gbk = deliv / f"{barcode}.annotations.gbk"
            if gbk.exists():
                with open(gbk, encoding="utf-8") as fh:
                    locus = fh.readline().lower()
                if "circular" in locus:
                    return "yes"
                if "linear" in locus:
                    return "no"
        return ""
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row.get("barcode") or "").strip() == barcode:
                return (row.get("circular") or "").strip()
    return ""


def run(run_dir: Path, epi_dir: Path, sample_sheet: Path | None = None) -> list[SampleRow]:
    run_dir = Path(run_dir)
    epi_dir = Path(epi_dir)
    if sample_sheet is None:
        sample_sheet = epi_dir / "sample_sheet.csv"

    samples = load_sample_sheet(sample_sheet)

    rows: list[SampleRow] = []
    for barcode, alias, expected in samples:
        epi_path = _find_epi_final(epi_dir, alias)
        if epi_path is None:
            continue  # EPI2ME produced no plasmid for this sample -> not in scope

        row = SampleRow(barcode=barcode, alias=alias, expected_size=expected)
        row.our_circular = _our_circular(run_dir, barcode)
        epi = _longest_seq(epi_path) or ""
        row.epi_len = len(epi)
        row.epi_features = _count_epi_features(epi_dir, alias)

        our_path = _find_our_final(run_dir, barcode)
        if our_path is not None:
            our = _longest_seq(our_path) or ""
            if our:
                row.our_produced = True
                row.our_len = len(our)
                row.our_features = _count_our_features(run_dir, barcode)
                m = compare_sequences(our, epi)
                row.identity = m["identity"]
                row.snps = m["snps"]
                row.indel_bp = m["indel_bp"]
                row.unaligned_bp = m["unaligned_bp"]
                row.redundancy_bp = m["redundancy_bp"]

        row.verdict = _verdict(row)
        rows.append(row)

    rows.sort(key=lambda r: r.barcode)
    return rows


_COLUMNS = [
    "barcode", "alias", "expected_size", "our_produced", "our_len", "epi_len",
    "len_delta", "identity_pct", "snps", "indel_bp", "unaligned_bp",
    "real_diff_bp", "redundancy_bp", "our_circular", "our_features", "epi_features",
    "verdict", "cleaner_or_same",
]


def write_tsv(path: Path, rows: list[SampleRow]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(v) for v in [
                r.barcode, r.alias, r.expected_size if r.expected_size is not None else "",
                "yes" if r.our_produced else "no",
                r.our_len if r.our_len is not None else "",
                r.epi_len if r.epi_len is not None else "",
                r.len_delta if r.len_delta is not None else "",
                f"{r.identity * 100:.3f}", r.snps, r.indel_bp, r.unaligned_bp,
                r.real_diff, r.redundancy_bp, r.our_circular,
                r.our_features if r.our_features is not None else "",
                r.epi_features if r.epi_features is not None else "",
                r.verdict, "yes" if r.claim_ok else "no",
            ]) + "\n")

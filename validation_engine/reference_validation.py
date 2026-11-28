"""Checking a delivered plasmid against its design: one verdict for every route.

The command line checks a reference inside a run (the variants step, then QC); the portal
checks one after the run, from the sample's page. The portal used its own rule (WARN for
any difference at 95% identity or more) on its own comparison, so a clone the command line
FAILed, listing the difference with the reads behind it, came out WARN in the portal with a
count and nothing else. Both now use this module: the engine's comparison
(steps.variants.compare) and these rules.

The rules: a plasmid that doesn't align to the reference FAILs; one that doesn't cover the
whole reference FAILs; a reference that leaves part of the plasmid out FAILs, naming how
much; any difference FAILs, each listed; a reference much shorter than the plasmid (an insert
on its own) is a region check, a WARN saying how much it covers.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

EXPECTED_IDENTITY = 99.0      # percent identity to the reference (mirrored in qc.py)


def coverage_text(covered: float | None, plasmid_len: int | None) -> tuple[str, str]:
    """``(how much of the plasmid the reference covers, what that leaves unchecked)`` in words:
    ``("62% of the plasmid", "about 2,000 bp")``. A whole percentage says "100%" for a
    reference that misses a few bases, so near the whole plasmid it gives one decimal, then
    "all but about 30 bp", and "the whole plasmid" when nothing is left; the second part is
    "" when nothing is unchecked. "only" is the caller's, for a share it calls short."""
    cov = max(0.0, min(1.0, covered or 0.0))
    left = round((1 - cov) * (plasmid_len or 0))
    if not plasmid_len or left <= 0:
        return ("the whole plasmid" if cov >= 0.995 else f"{cov * 100:.0f}% of the plasmid"), ""
    rest = f"{left:,} bp" if left < 100 else f"about {round(left, -1):,} bp"
    if cov < 0.99:
        return f"{cov * 100:.0f}% of the plasmid", rest
    if f"{cov * 100:.1f}" != "100.0":
        return f"{cov * 100:.1f}% of the plasmid", rest
    return f"all but {rest} of the plasmid", rest
def identity_coverage(summary: dict) -> dict | None:
    """The identity with the share of the reference the plasmid covers, for the run page,
    its share page and the report (1.3.5, Ashi): ``{"identity": "100%", "coverage": "6%",
    "bp": "213/3,434 bp"}``. The identity is of the aligned part only, so a small plasmid
    that covers a fifth of its reference still reads 100%: the coverage says how much was
    compared. Neither rounds to 100% while a base differs or is missing. None when the summary
    has no identity, or no reference coverage (one stored before 1.3.5)."""
    ident, cov, ref_len = summary.get("identity"), summary.get("ref_covered"), summary.get("ref_len")
    if not summary.get("aligned") or ident is None or cov is None or not ref_len:
        return None
    if summary.get("n_differences") or ident < 99.995:
        ident_s = f"{min(ident, 99.99):.2f}%"
    else:
        ident_s = "100%"
    covered = min(int(ref_len), round(max(0.0, min(1.0, cov)) * ref_len))
    if covered >= ref_len:
        cov_s = "100%"
    elif covered / ref_len >= 0.99:
        cov_s = f"{min(99.9, int(covered / ref_len * 1000) / 10):.1f}%"
    else:
        cov_s = f"{covered / ref_len * 100:.0f}%" if covered / ref_len >= 0.01 else "<1%"
    return {"identity": ident_s, "coverage": cov_s, "bp": f"{covered:,}/{int(ref_len):,} bp"}


# the variants step's statuses that carry an identity and coverage
_ALIGNED = ("ok", "identical", "low_coverage", "partial", "region")


def reference_reasons(*, status: str | None, identity: float | None, n_differences: int | None,
                      ref_len: int | None, plasmid_len: int | None,
                      plasmid_covered: float | None, ref_covered: float | None,
                      difference_texts: list[str] | None = None,
                      differences: list[dict] | None = None) -> tuple[list[str], list[str]]:
    """``(failures, warnings)`` for one comparison with a reference. *identity* is the
    aligned-block identity in percent (None when nothing aligned); the coverages are
    fractions; *difference_texts* are the differences in a sentence each. With
    *differences* (reference_support.describe dicts, from which the texts are then made), a
    long run's length the reads don't settle (reference_support.unresolved_run) is a
    warning, not a difference."""
    from .reference_support import summarise, unresolved_run, unresolved_text
    fail: list[str] = []
    warn: list[str] = []
    difference_texts = difference_texts or []
    unresolved = []
    if differences:
        unresolved = [d for d in differences if unresolved_run(d)]
        difference_texts = [summarise(d) for d in differences if not unresolved_run(d)]
        if n_differences:
            n_differences = max(0, n_differences - len(unresolved))
    if status == "no_alignment":
        # A reference was supplied but the assembly did not align to it at all -- the
        # deliverable does not match the design; this must not pass silently.
        fail.append("assembly does not align to the supplied reference")
    elif identity is not None:
        # identity is the ALIGNED-BLOCK identity: for a truncated ("partial") or under-covered
        # ("low_coverage") assembly it can read ~100% while a large arc of the reference is
        # simply missing. That is not a match -- FAIL it, else a 30% truncation would be
        # certified as a perfect reference match.
        # The whole reference is there, but part of the plasmid isn't in it: a partial design,
        # or a clone carrying extra sequence. It fails either way; say which part is missing.
        extra = (status in ("partial", "ok")
                 and (ref_covered or 0) >= 0.98
                 and plasmid_covered is not None
                 and plasmid_covered < 0.95)
        if extra:
            cov = plasmid_covered
            unaligned = round((1 - cov) * (plasmid_len or 0), -1)
            fail.append(f"the reference ({ref_len or 0:,} bp) covers only {cov * 100:.0f}% "
                        f"of the plasmid: about {unaligned:,.0f} bp of the plasmid are not in it. "
                        f"If the reference is part of the design, supply the insert alone "
                        f"(checked as a region) or the full design; if it is the full design, "
                        f"the plasmid carries extra sequence")
        if status in ("partial", "low_coverage") and not extra:
            fail.append("assembly does not cover the whole reference "
                        f"(only the aligned region matches; {status})")
        elif n_differences:
            pass                              # the differences below say it, with the identity
        elif identity < 95.0:
            fail.append(f"identity {identity:.1f}% < 95%")
        elif identity < EXPECTED_IDENTITY:
            warn.append(f"identity {identity:.2f}% < {EXPECTED_IDENTITY:.0f}%")
        # Any difference from the reference FAILs: the sequence is not the reference there.
        # The reason names each (up to three) with the reads behind it, so the user can tell
        # the clone differing from a mixture or a miscalled homopolymer.
        if n_differences:
            n = n_differences
            shown = difference_texts[:3]
            more = f"; and {n - len(shown)} more" if shown and n > len(shown) else ""
            fail.append(f"differs from the reference at {n} position{'s' if n != 1 else ''} "
                        f"(identity {identity:.2f}%)"
                        + (": " + "; ".join(shown) + more if shown else ""))
        if unresolved:
            shown = [unresolved_text(d) for d in unresolved[:3]]
            more = f"; and {len(unresolved) - 3} more" if len(unresolved) > 3 else ""
            warn.append("run length unresolved, consistent with the reference: "
                        + "; ".join(shown) + more)
        # A reference much shorter than the plasmid (an insert on its own) checks that region
        if status == "region":
            cov = plasmid_covered or 0.0
            size = f" ({ref_len:,} bp)" if ref_len else ""
            covers, rest = coverage_text(cov, plasmid_len)
            only = "only " if cov < 0.95 else ""
            if rest:
                warn.append(f"the reference{size} covers {only}{covers}; within it the identity "
                            f"is {identity:.2f}%, and the rest of the plasmid ({rest}) was not "
                            f"checked")
            else:
                warn.append(f"the reference{size} covers the whole plasmid, checked as an "
                            f"insert; the identity is {identity:.2f}%")
    return fail, warn


@dataclass
class ReferenceCheck:
    verdict: str                          # PASS | WARN | FAIL
    status: str                           # the comparison's status (ok, identical, region, ...)
    identity: float | None                # aligned-block identity, percent
    ref_len: int
    plasmid_len: int
    ref_covered: float | None             # share of the reference the plasmid covers
    plasmid_covered: float | None         # share of the plasmid the reference covers
    failures: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    differences: list[dict] = field(default_factory=list)   # describe() dicts, plus "reading"
    read_shares: bool = False             # a support track for this sequence was used
    # what the differences do, in one or two sentences (consequence.summary), and the
    # stretch of the plasmid the reference was compared over (1-based, may cross base 1)
    summary: str = ""
    plasmid_span: tuple | None = None

    @property
    def reasons(self) -> list[str]:
        return self.failures + self.warnings

    def to_dict(self) -> dict:
        return {"verdict": self.verdict, "status": self.status, "identity": self.identity,
                "ref_len": self.ref_len, "plasmid_len": self.plasmid_len,
                "ref_covered": self.ref_covered, "plasmid_covered": self.plasmid_covered,
                "failures": self.failures, "warnings": self.warnings,
                "differences": self.differences, "read_shares": self.read_shares,
                "summary": self.summary,
                "plasmid_span": list(self.plasmid_span) if self.plasmid_span else None}


def _rows(variants) -> list[dict]:
    """Variants in the differences-file form reference_support.describe reads."""
    return [{"ref_pos": str(v.pos), "plasmid_pos": "" if v.plasmid_pos is None else str(v.plasmid_pos),
             "kind": v.kind, "ref": v.ref, "alt": v.alt, "context": v.context or "",
             "likely_artifact": "yes" if v.likely_artifact else "no", "feature": v.feature or "",
             "frame": v.frame_consequence or "", "strand": getattr(v, "strand", "+") or "+",
             "removes": getattr(v, "removes", "") or ""}
            for v in sorted(variants, key=lambda x: x.pos)]


def _track_matches(track: list[dict] | None, seq: str) -> bool:
    """The support track was made on this very sequence (same length and bases)."""
    if not track or len(track) != len(seq):
        return False
    return all((row.get("base") or "").upper() == b for row, b in zip(track, seq))


def reference_verdict(assembly: str, reference: str, *, features=None,
                      support_rows: list[dict] | None = None, runs: dict | None = None,
                      min_coverage: float = 0.5, insert: bool = False,
                      design_features=None) -> ReferenceCheck:
    """Compare *assembly* (the delivered plasmid) with *reference* and judge it by the rules
    above. *features* are its annotated features (steps.variants.load_features form);
    *support_rows* its per-base read support track (13_support base_support.tsv rows) and
    *runs* its per-read run-length counts, used only when they were made on this sequence,
    to give each difference the share of reads carrying each version. *insert* checks the
    reference as an insert (a region of the plasmid) unless it is about the plasmid's own
    length (steps.variants.checks_region). *design_features*
    (the reference's own, in its positions) name what a long deletion removes."""
    from .reference_support import describe, interpret, summarise
    from .steps.variants import compare

    assembly = assembly.upper()
    cmp = compare(assembly, reference, min_coverage=min_coverage, features=features,
                  insert=insert, design_features=design_features)
    status = cmp.status
    aligned = status in _ALIGNED
    identity = round(cmp.identity * 100, 3) if aligned else None
    use_track = _track_matches(support_rows, assembly)
    rows = _rows(cmp.variants)
    differences = describe(rows, assembly,
                           support_rows if use_track else None, runs if use_track else None)
    for d, r in zip(differences, rows):
        d["reading"] = interpret(d)
        d["bases"] = max(1, abs(len(r["alt"]) - len(r["ref"])))   # bases changed
        if d.get("plasmid_share") is None:
            # why the reads behind it aren't given: an insertion or deletion is measured from
            # the reads' kept alignments (read_alignments, #7), which a sample run before they
            # were kept lacks
            d["share_note"] = (
                "the read support wasn't kept for this sequence" if not use_track else
                "no reads cover this base" if d["kind"] == "SNP" else
                "no reads span this change" if getattr(runs, "has_alignments", False) else
                "not measured: this sample's read alignments weren't kept (it ran before "
                "they were), so an insertion or deletion is measured read by read only for "
                "the reference the run was checked against, and in runs of 6 or more of one "
                "base")
    # what each difference does (the validation report's deep dive)
    from .consequence import describe_all, summary as _summary
    if aligned and differences:
        differences = describe_all(assembly, differences, features)
    fail, warn = reference_reasons(
        status=status, identity=identity, n_differences=len(differences) if aligned else None,
        ref_len=len(reference), plasmid_len=len(assembly),
        plasmid_covered=cmp.plasmid_covered if aligned else None,
        ref_covered=cmp.ref_covered if aligned else None,
        differences=differences if aligned else None)
    return ReferenceCheck(
        verdict="FAIL" if fail else ("WARN" if warn else "PASS"), status=status,
        identity=identity, ref_len=len(reference), plasmid_len=len(assembly),
        ref_covered=cmp.ref_covered if aligned else None,
        plasmid_covered=cmp.plasmid_covered if aligned else None,
        failures=fail, warnings=warn, differences=differences if aligned else [],
        read_shares=use_track,
        summary=_summary(differences) if aligned and differences else "",
        plasmid_span=cmp.plasmid_span if aligned else None)


_STATUS_WORDS = {"reference_not_found": "no reference matched this barcode",
                 "reference_unusable": "the reference could not be used",
                 "no_alignment": "the plasmid does not align to the reference"}


def _summary_row(run_dir: Path, barcode: str) -> dict | None:
    from .tsv import read_tsv
    for folder in (run_dir, run_dir / "barcodes" / barcode):
        p = folder / "12_variants" / "variant_summary.tsv"
        if p.is_file():
            header, rows = read_tsv(p)
            for r in rows:
                row = dict(zip(header, r))
                if row.get("barcode") == barcode:
                    return row
    return None


def _num(v, kind=float):
    try:
        return kind(v) if v not in (None, "") else None
    except ValueError:
        return None


def run_summary(run_dir: Path, barcode: str) -> dict | None:
    """One sample's check against its reference, from a run folder: which design (and how
    it was chosen), the identity, how many differences (mutations), the design's length
    against the plasmid's, the reference verdict and its reasons, and the runner-up when
    the closest of several was taken. None when the sample wasn't checked against one.

    Shared by the report (its summary by QC), the portal (the run page's batch table) and
    the command line, so they all say the same."""
    from .reference_match import read_match
    from .reference_support import briefs, describe_differences, signature, unresolved_run
    from .steps.variants import checks_region

    run_dir = Path(run_dir)
    row = _summary_row(run_dir, barcode)
    match = None
    for folder in (run_dir, run_dir / "barcodes" / barcode):
        match = read_match(folder / "10a_reference", barcode)
        if match:
            break
    if row is None and match is None:
        return None
    status = (row or {}).get("status") or ""
    if status == "no_reference":
        return None
    aligned = status in _ALIGNED
    identity = _num((row or {}).get("identity_pct")) if aligned else None
    ref_len = _num((row or {}).get("ref_len"), int) or (match or {}).get("length")
    plasmid_len = _num((row or {}).get("asm_len"), int)
    pc = _num((row or {}).get("plasmid_covered_pct"))
    rc = _num((row or {}).get("ref_covered_pct"))
    diffs = describe_differences(run_dir, barcode) if aligned else []
    n_diff = len(diffs) if aligned else None
    fail, warn = reference_reasons(
        status=status or None, identity=identity, n_differences=n_diff,
        ref_len=ref_len, plasmid_len=plasmid_len,
        plasmid_covered=pc / 100 if pc is not None else None,
        ref_covered=rc / 100 if rc is not None else None,
        differences=diffs)
    if status in _STATUS_WORDS and status != "no_alignment":
        warn = warn + [_STATUS_WORDS[status]]
    span = (row or {}).get("plasmid_span") or ""
    out = {
        "name": (row or {}).get("ref_name") or (match or {}).get("chosen") or "",
        "mode": (match or {}).get("mode") or "name",
        "n_references": (match or {}).get("n_references") or 1,
        "status": status, "aligned": aligned, "identity": identity,
        "n_differences": n_diff,
        "snps": sum(1 for d in diffs if d["kind"] == "SNP") if aligned else None,
        "indels": sum(1 for d in diffs if d["kind"] != "SNP") if aligned else None,
        # the indels apart, for the run page's "1 ins · 0 sub · 2 del" beside the identity
        "insertions": sum(1 for d in diffs if d["kind"] == "INS") if aligned else None,
        "deletions": sum(1 for d in diffs if d["kind"] == "DEL") if aligned else None,
        "likely_artifacts": sum(1 for d in diffs if d.get("likely_artifact")) if aligned else None,
        # long runs' lengths the reads don't settle (a warning, not a difference)
        "unresolved_runs": sum(1 for d in diffs if unresolved_run(d)) if aligned else None,
        # each difference in a few words, most serious first, and one key for the set (the run
        # page shows them and groups the samples carrying the same changes)
        "differences": briefs(diffs) if aligned else None,
        "difference_key": signature(diffs) if aligned else None,
        "ref_len": ref_len, "plasmid_len": plasmid_len,
        # marked as an insert, and checked as one (not when about the plasmid's own length)
        "insert": status == "region" or (
            ((row or {}).get("insert") == "yes" or bool((match or {}).get("insert")))
            and checks_region(ref_len or 0, plasmid_len, True)),
        "plasmid_covered": pc / 100 if pc is not None else None,
        "ref_covered": rc / 100 if rc is not None else None,
        "plasmid_span": [int(x) for x in span.split("-")] if "-" in span else None,
        "verdict": "FAIL" if fail else ("WARN" if warn else "PASS"),
        "failures": fail, "warnings": warn,
        "runner_up": None,
        # an insert chosen over the backbone it went into (reference_match._backbone_insert)
        "backbone": (match or {}).get("backbone") or "",
    }
    # the alias names another design than the closest (a tube swap, or a mislabelled clone)
    if (match or {}).get("intended"):
        out["intended"] = match["intended"]
        out["intended_differences"] = match.get("intended_differences")
        out["warnings"] = out["warnings"] + [
            f"named for {match['intended']}, but closest to {out['name']}"]
        if out["verdict"] == "PASS":
            out["verdict"] = "WARN"
    cands = (match or {}).get("candidates") or []
    if (match or {}).get("mode") == "closest" and len(cands) > 1:
        best, nxt = cands[0], cands[1]
        out["runner_up"] = {"name": nxt["name"], "differences": nxt["differences"],
                            "aligned": nxt["aligned"], "tier": nxt.get("tier"),
                            "more": (nxt["differences"] - best["differences"]
                                     if nxt.get("tier") == best.get("tier") else None)}
    out["cover"] = identity_coverage(out)
    return out


# One row per sample of a run's check against its designs: the portal's reference summary
# CSV and the command line's reference_summary.tsv.
SUMMARY_COLUMNS = [
    "barcode", "alias", "reference", "chosen", "identity_pct", "differences", "substitutions",
    "insertions_deletions", "where_reads_often_go_wrong", "what_differs", "reference_bp", "plasmid_bp",
    "plasmid_bp_range", "size_difference_bp", "reference_check", "qc_verdict",
]


def summary_chosen(rr: dict | None) -> str:
    """How the design was chosen, in a word or two: "closest of 3", "chosen", plus "named
    for pA" when the sample's alias names another one."""
    rr = rr or {}
    if rr.get("mode") == "closest" and (rr.get("n_references") or 1) > 1:
        text = f"closest of {rr['n_references']}"
    elif rr:
        text = "chosen"
    else:
        return ""
    if rr.get("backbone"):
        text += f"; insert in {rr['backbone']}"
    if rr.get("intended"):
        text += f"; named for {rr['intended']}"
    return text


def what_differs(rr: dict | None) -> str:
    """The differences in words, most serious first ("MYB nonsense Tyr10* (T→G, 99.3%); +A at
    4,175 ..."), as the run page gives them; empty without any, or for a check stored before
    the words were kept."""
    return "; ".join((rr or {}).get("differences") or [])


def summary_row(barcode: str, alias: str, rr: dict | None, *, chosen: str | None = None,
                length_range: str = "", qc_verdict: str = "", cell=str) -> list:
    """A sample's SUMMARY_COLUMNS row from its run_summary (*rr*, None when unchecked).
    *cell* makes text safe for a spreadsheet (the portal's)."""
    rr = rr or {}
    delta = (rr["plasmid_len"] - rr["ref_len"]
             if rr.get("plasmid_len") and rr.get("ref_len") and not rr.get("insert") else "")
    num = lambda k: "" if rr.get(k) is None else rr[k]                     # noqa: E731
    return [
        barcode, cell(alias or barcode), cell(rr.get("name", "")),
        summary_chosen(rr) if chosen is None else chosen,
        "" if rr.get("identity") is None else f"{rr['identity']:.3f}",
        num("n_differences"), num("snps"), num("indels"), num("likely_artifacts"),
        cell(what_differs(rr)), rr.get("ref_len") or "", rr.get("plasmid_len") or "", length_range or "", delta,
        rr.get("verdict", ""), qc_verdict or "",
    ]


def write_summary(run_dir: Path, path: Path, barcodes, aliases: dict | None = None) -> int:
    """The run's reference_summary.tsv (SUMMARY_COLUMNS, tab-separated), one row per barcode
    checked against a design, with its QC verdict from qc_summary.tsv. Returns the rows."""
    import csv
    verdicts = {}
    qc = Path(run_dir) / "qc_summary.tsv"
    if qc.is_file():
        with open(qc, encoding="utf-8") as fh:
            verdicts = {r.get("barcode"): r.get("verdict", "")
                        for r in csv.DictReader(fh, delimiter="\t")}
    rows = []
    for bc in barcodes:
        rr = run_summary(Path(run_dir), bc)
        if rr:
            rows.append(summary_row(bc, (aliases or {}).get(bc, ""), rr,
                                    qc_verdict=verdicts.get(bc, "")))
    if not rows:
        return 0
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(SUMMARY_COLUMNS)
        w.writerows(rows)
    return len(rows)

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


# Validation (1.3.5): how a sample compares with its design, apart from its QC. A clone that
# differs from its design is what some users are after (a variant made on purpose), so a
# difference is not a failure: it is DIFFERS, which the user reads against what they meant
# to make. The QC verdict no longer counts the design at all.
MATCH, DIFFERS, PARTIAL, NO_MATCH, NOT_COMPARED = (
    "MATCH", "DIFFERS", "PARTIAL", "NO_MATCH", "NOT_COMPARED")
VALIDATION_LABELS = {MATCH: "MATCH", DIFFERS: "DIFFERS", PARTIAL: "PARTIAL",
                     NO_MATCH: "NO MATCH", NOT_COMPARED: "NOT COMPARED"}
# the run page's sort order: the clone that is the design first, the unchecked last
VALIDATION_ORDER = {MATCH: 0, DIFFERS: 1, PARTIAL: 2, NO_MATCH: 3, NOT_COMPARED: 4}


# a design and a plasmid that each cover less than this share of the other only share part of
# their sequence (a backbone): NO MATCH, not PARTIAL
SHARED_ONLY = 0.8


def _down(x: float, places: int = 0) -> float:
    """*x* rounded down to *places* decimals, so a share just under a line reads under it."""
    import math
    f = 10 ** places
    return math.floor(x * f + 1e-9) / f


def _pct(share: float) -> str:
    """A share as a percentage rounded down to one decimal, without a trailing ".0" ("97.9%",
    "56%"), so 94.96% never reads "95%" and nothing short of all reads "100%"."""
    p = share * 100
    if p >= 100:
        return "100%"
    return f"{_down(p, 1):.1f}".removesuffix(".0") + "%"


def _real_and_doubtful(rr: dict) -> tuple[int, int, int]:
    """``(differences the reads back, possible read errors, unresolved run lengths)`` of a
    run_summary; one stored before 1.3.5 has only the totals, so its possible read errors are
    those reference_class counted (all of them, when every difference is one)."""
    n = rr.get("n_differences") or 0
    runs = min(n, rr.get("unresolved_runs") or 0)
    if rr.get("real_differences") is not None:
        return rr["real_differences"], rr.get("possible_read_errors") or 0, runs
    left = n - runs
    # a long run's length sits where reads go wrong, so it is among the likely artifacts too
    errors = left if left and (rr.get("likely_artifacts") or 0) - runs >= left else 0
    return left - errors, errors, runs


def validation(rr: dict | None) -> dict:
    """A sample's Validation from its run_summary (*rr*; None when it had no design):
    ``{"state", "label", "reason", "notes", "insert"}``.

    - MATCH: the plasmid is the design, base for base, over the whole design. Changes the
      reads don't back (a base or a few where reads often go wrong) and long runs' lengths
      the reads don't settle are notes, not differences: QC's consensus checks speak to them.
    - DIFFERS: the reads back at least one difference.
    - PARTIAL: the plasmid covers only part of the design, or the design only part of the
      plasmid (extra sequence, or a design that is part of the construct).
    - NO MATCH: it doesn't align, is under 95% identical, or is named for another design than
      the one it is closest to (a swapped tube or a mislabelled clone).
    - NOT COMPARED: a design was asked for but none matched, or it couldn't be used.

    A design marked as an insert, checked as a region, is a MATCH or DIFFERS over the insert
    (``insert`` True), with how much of the plasmid it covers in the notes."""
    def out(state, reason="", notes=(), insert=False):
        return {"state": state, "label": VALIDATION_LABELS[state], "reason": reason,
                "notes": list(notes), "insert": insert}

    if not rr:
        return out(NOT_COMPARED, "no design for this sample")
    status = rr.get("status") or ""
    name = rr.get("name") or "the design"
    if status == "reference_not_found":
        return out(NOT_COMPARED, "no design matched this sample's name or alias")
    if status == "reference_unusable":
        return out(NOT_COMPARED, "the design could not be used")
    if rr.get("intended"):
        return out(NO_MATCH, f"named for {rr['intended']}, but closest to {name}")
    if status == "no_alignment" or not rr.get("aligned"):
        return out(NO_MATCH, f"the plasmid does not align to {name}")
    ident = rr.get("identity")
    if ident is not None and ident < 95.0:
        # rounded down, so a value under the line never prints as on it ("95.0%")
        return out(NO_MATCH, f"only {_down(ident, 1):.1f}% identical to {name}")
    insert = status == "region"
    ref_len, plasmid_len = rr.get("ref_len") or 0, rr.get("plasmid_len") or 0
    pc, rc = rr.get("plasmid_covered"), rr.get("ref_covered")
    # each covers only part of the other: a design sharing a backbone with the clone (the
    # wrong design, or a swapped tube), not a part-match (Ashi, 2 Dec)
    if (not insert and rc is not None and pc is not None
            and rc < SHARED_ONLY and pc < SHARED_ONLY):
        return out(NO_MATCH, f"the plasmid and {name} share only part of their sequence: the "
                             f"plasmid covers {_pct(rc)} of {name}, and {name} {_pct(pc)} of "
                             "the plasmid")
    notes = []
    if insert:
        covers = coverage_text(pc, plasmid_len)[0]
        notes.append(f"insert: {ref_len:,} bp, {covers}" if ref_len else f"insert: {covers}")
    # the design leaves part of the plasmid out: extra sequence, or a part of the design (and
    # a "partial" check whose design is all there is that too, the extra under 5% of it)
    if (not insert and status in ("partial", "ok", "low_coverage") and (rc or 0) >= 0.98
            and pc is not None and (pc < 0.95 or (status != "ok" and pc < 0.995))):
        left = round((1 - pc) * plasmid_len)
        left_s = f"{left:,} bp" if left < 100 else f"about {round(left, -1):,} bp"
        return out(PARTIAL, f"{name} covers {_pct(pc)} of the plasmid"
                            + (f": {left_s} of the plasmid are not in it" if left > 0 else ""))
    if status in ("partial", "low_coverage"):
        cover = rr.get("cover") or identity_coverage(rr)
        how = (f"{cover['coverage']} of {name} ({cover['bp']})" if cover
               else f"only part of {name}")
        return out(PARTIAL, f"the plasmid covers {how}")
    real, errors, runs = _real_and_doubtful(rr)
    if runs:
        notes.append(f"{runs} run length{'s' if runs != 1 else ''} unresolved")
    if errors:
        notes.append(f"{errors} possible read error{'s' if errors != 1 else ''}")
    if real:
        # only those the reads back; a check stored before 1.3.5 lists every difference, so its
        # list is used only when it holds no others
        backed = rr.get("backed_differences")
        if backed is None:
            listed = rr.get("differences") or []
            backed = listed if len(listed) == real else []
        shown = backed[:3]
        return out(DIFFERS, f"{real} difference{'s' if real != 1 else ''} from {name}"
                            + (": " + "; ".join(shown) if shown else ""), notes, insert)
    if ident is not None and ident < EXPECTED_IDENTITY and not (errors or runs):
        return out(DIFFERS, f"{ident:.2f}% identical to {name}", notes, insert)
    return out(MATCH, f"{'the insert matches' if insert else 'matches'} {name}", notes, insert)


def check_validation(check: dict | None, name: str = "",
                     intended: str | None = None) -> dict | None:
    """:func:`validation` of a ReferenceCheck (its to_dict, as the portal's validation
    report keeps it), or None without one. *intended*: the design the sample's name names when
    it isn't *name* (reference_match.intended_name), which makes it NO MATCH."""
    if not check:
        return None
    from .reference_support import brief, possible_read_error, unresolved_run
    diffs = check.get("differences") or []
    status = check.get("status") or ""
    return validation({
        "name": name, "status": status, "aligned": status in _ALIGNED,
        "intended": intended if intended and intended != name else None,
        "identity": check.get("identity"), "ref_len": check.get("ref_len"),
        "plasmid_len": check.get("plasmid_len"), "ref_covered": check.get("ref_covered"),
        "plasmid_covered": check.get("plasmid_covered"), "n_differences": len(diffs),
        "unresolved_runs": sum(1 for d in diffs if unresolved_run(d)),
        "possible_read_errors": sum(1 for d in diffs if possible_read_error(d)),
        "real_differences": sum(1 for d in diffs
                                if not unresolved_run(d) and not possible_read_error(d)),
        "backed_differences": [brief(d) for d in diffs
                               if not unresolved_run(d) and not possible_read_error(d)]})


def validation_text(v: dict | None) -> str:
    """A Validation in one line, for a CSV cell or the command line: "DIFFERS: 2 differences
    from pUC19 ...", "MATCH (insert): matches pGFP; insert: 1,200 bp, 19% of the plasmid"."""
    if not v:
        return ""
    head = v["label"] + (" (insert)" if v.get("insert") else "")
    rest = "; ".join([x for x in [v.get("reason")] + list(v.get("notes") or []) if x])
    return f"{head}: {rest}" if rest else head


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
    from .reference_support import (_seriousness, briefs, describe_differences,
                                    possible_read_error, signature, table_row, unresolved_run)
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
        # changes of a base or a few where reads often go wrong, which the reads don't back,
        # and the differences the reads do back (Validation, 1.3.5)
        "possible_read_errors": (sum(1 for d in diffs if possible_read_error(d))
                                 if aligned else None),
        "real_differences": (sum(1 for d in diffs if not unresolved_run(d)
                                 and not possible_read_error(d)) if aligned else None),
        "backed_differences": (briefs([d for d in diffs if not unresolved_run(d)
                                       and not possible_read_error(d)]) if aligned else None),
        # every difference as a row of the run page's Validation popover, most serious first
        # (those that don't count marked), at most 12
        "diff_table": ([table_row(d) for d in sorted(diffs, key=_seriousness)][:12]
                       if aligned else None),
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
    out["validation"] = validation(out)
    return out


# One row per sample of a run's check against its designs: the portal's reference summary
# CSV and the command line's reference_summary.tsv.
SUMMARY_COLUMNS = [
    "barcode", "alias", "reference", "chosen", "identity_pct", "differences", "substitutions",
    "insertions_deletions", "where_reads_often_go_wrong", "what_differs", "reference_bp", "plasmid_bp",
    "plasmid_bp_range", "size_difference_bp", "reference_check", "qc_verdict", "validation",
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
        cell(validation_text(rr.get("validation") or validation(rr))) if rr else "",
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

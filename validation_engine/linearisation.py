"""Linearisation efficiency (#43): how much of a sample was cut at one site, from where its
plasmid reads end. Information only: no verdict or QC reason reads it.

Labs that use a plasmid as an in-vitro transcription template cut it at one site and want to
know how much of it was cut. EPI2ME wf-clone-validation's ``cut_site`` divides by every raw
read, host DNA and short fragments included, and on the rapid kit a broken read of an uncut
circle misses the site too, so it counts as cut. This counts only the reads the support step
piles up (those aligned highly to the delivered sequence), by their alignment ends:

* a read *ends at the site* when an alignment end lies within ``END_TOLERANCE`` bases of the
  site, at one end or both;
* a read *runs through it* when its alignment covers the site with ``THROUGH_MARGIN`` bases
  aligned either side;
* any other read *ends elsewhere*: shown, not counted.

A cut molecule gives two read ends at the site whatever the kit: the rapid kit's transposase
breaks it into two reads with one end there each, and the ligation kit reads it whole, both
ends there. An uncut molecule gives one read through it. So the linearised share is
(ends / 2) / (ends / 2 + through), with a Wilson 95% interval on those molecule counts.

The site is found on the delivered sequence, on both strands and across base 1, so no design
is needed. One that isn't there, or is there more than once, gives no number, and the output
says which. The cut is taken to be anywhere in the site's span, give or take the tolerance:
the cut on either strand, and a Type IIS enzyme's a few bases beyond its site (BsaI's 1 and 5,
BbsI's 2 and 6), all fall inside it, so no strand's cut has to be chosen.
"""

from __future__ import annotations

import csv
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

SUFFIX = "linearisation.tsv"
SUMMARY_FILENAME = "linearisation_summary.tsv"     # every barcode's row, merged by publish
# EPI2ME's cut_site: 5 to 30 bases of A, C, G and T, so its sample sheets work unchanged
SITE_LENGTH = (5, 30)
END_TOLERANCE = 10          # bases between a read's alignment end and the site, at most
THROUGH_MARGIN = 50         # bases aligned either side of the site, at least
END_BINS = 100              # the read ends drawn around the plasmid, in this many bins
Z95 = 1.959964

_SEQUENCE = re.compile(r"^[ACGT]+$")
# a maker's suffix on an enzyme name: NEB's BsaI-HFv2, EcoRI-HF and BsmBI-v2 cut as BsaI,
# EcoRI and BsmBI do
_MAKER_SUFFIX = re.compile(r"-?(HF(v\d+)?|v\d+)$", re.IGNORECASE)


@dataclass(frozen=True)
class CutSite:
    """A cut site as given (an enzyme's name or a sequence), with the sequence searched for."""
    given: str
    site: str                 # an enzyme's may hold IUPAC letters (AlwNI's CAGNNNCTG)
    enzyme: str = ""          # its name in confirm.ENZYMES, when one was given


def parse_cut_site(value: str | None) -> CutSite | None:
    """*value* as a cut site: None when empty; an enzyme in the engine's table (confirm.ENZYMES,
    any case, a maker's -HF or -v2 suffix allowed) as its recognition sequence; otherwise 5 to
    30 bases of A, C, G and T. Anything else is a ValueError saying so."""
    text = (value or "").strip()
    if not text:
        return None
    from .confirm import ENZYMES
    names = {name.lower(): (name, site) for name, site, _top, _bottom in ENZYMES}
    hit = names.get(text.lower()) or names.get(_MAKER_SUFFIX.sub("", text).lower())
    if hit is not None:
        return CutSite(text, hit[1], hit[0])
    seq = text.upper()
    if _SEQUENCE.match(seq) and SITE_LENGTH[0] <= len(seq) <= SITE_LENGTH[1]:
        return CutSite(text, seq)
    raise ValueError(f"cut site {text!r} is neither an enzyme PlasValidate knows nor "
                     f"{SITE_LENGTH[0]} to {SITE_LENGTH[1]} bases of A, C, G and T")


def check_cut_site(value: str | None) -> str:
    """*value* stripped, once parse_cut_site accepts it ("" for none); its ValueError if not."""
    parse_cut_site(value)
    return (value or "").strip()


@dataclass(frozen=True)
class Site:
    start: int                # 0-based first base of the site on the top strand
    length: int
    strand: str               # "+" or "-": the strand it reads 5' to 3' on; "both" a palindrome

    def span(self, n: int) -> str:
        """The site's bases, 1-based (an end before its start crosses base 1), and strand."""
        return f"{self.start + 1}-{(self.start + self.length - 1) % n + 1}:{self.strand}"


def find_sites(seq: str, site: str) -> list[Site]:
    """Every place *site* (IUPAC letters honoured) is on circular *seq*, on either strand and
    across base 1, in order. A palindrome reads the same on both strands: one place."""
    from .confirm import _patterns
    seq = seq.upper()
    n, k = len(seq), len(site)
    if not n or n < k:
        return []
    text = seq + seq[:k - 1]
    fwd, rev = _patterns(site)
    found: dict[int, str] = {}
    for strand, rx in (("+" if rev is not None else "both", fwd), ("-", rev)):
        if rx is None:
            continue
        for m in rx.finditer(text):
            if m.start() < n:
                found.setdefault(m.start(), strand)
    return [Site(start, k, strand) for start, strand in sorted(found.items())]


def wilson(k: float, n: float, z: float = Z95) -> tuple[float, float]:
    """The Wilson score interval for *k* of *n* (n > 0)."""
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


def estimate(ends: int, through: int) -> tuple[float, float, float] | None:
    """(linearised share, 95% low, 95% high) from the read ends at the site and the reads
    through it: two ends per cut molecule, one read per uncut one. None with neither."""
    cut = ends / 2
    n = cut + through
    if n <= 0:
        return None
    return (cut / n, *wilson(cut, n))


class Tally:
    """The reads the support pileup used, by where their alignments end on a plasmid of
    *length* with one *site*. ``add`` takes the pileup's kept ``(start on the doubled
    sequence, strand, cigar)`` of each read."""

    def __init__(self, length: int, site: Site, *, tolerance: int = END_TOLERANCE,
                 margin: int = THROUGH_MARGIN, bins: int = END_BINS):
        self.length, self.site = length, site
        self.tolerance, self.margin = tolerance, margin
        self.reads = self.one_end = self.both_ends = self.through = 0
        self.bin_bp = max(1, math.ceil(length / bins))
        self.ends_by_bin = [0] * math.ceil(length / self.bin_bp)

    def _gap(self, x: int) -> int:
        """Bases from the point *x* (between bases x - 1 and x) to the site's span, round
        the circle: 0 inside it."""
        d = (x - self.site.start) % self.length
        return 0 if d <= self.site.length else min(d - self.site.length, self.length - d)

    def classify(self, start: int, span: int) -> tuple[int, bool]:
        """(read ends at the site, runs through it) for an alignment of *span* reference
        bases from *start* on the doubled sequence."""
        n, s, k, m = self.length, self.site.start, self.site.length, self.margin
        ends = ((self._gap(start % n) <= self.tolerance)
                + (self._gap((start + span) % n) <= self.tolerance))
        # the site's copies on the doubled sequence the alignment can cover
        through = any(start <= c - m and c + k + m <= start + span for c in (s, s + n))
        return ends, through

    def add(self, alignments) -> None:
        n = self.length
        for start, _strand, cigar in alignments:
            span = sum(ln for ln, op in cigar if op in (0, 2, 3))
            if span <= 0:
                continue
            self.reads += 1
            self.ends_by_bin[(start % n) // self.bin_bp] += 1
            self.ends_by_bin[((start + span - 1) % n) // self.bin_bp] += 1
            ends, through = self.classify(start, span)
            if ends == 2:
                self.both_ends += 1
            elif ends == 1:
                self.one_end += 1
            elif through:
                self.through += 1


# The table's columns, in order: one row per barcode.
COLUMNS = ("barcode", "cut_site", "enzyme", "site", "status", "sites", "positions",
           "design_sites", "reads_used", "reads_ending_at_site", "reads_both_ends_at_site",
           "read_ends_at_site", "reads_through", "reads_elsewhere", "cut_molecules",
           "uncut_molecules", "linearised", "ci_low", "ci_high", "tolerance_bp", "margin_bp",
           "end_bin_bp", "read_ends_by_bin")

# What each status says, in a sentence's middle (the report, the CLI and the portal).
STATUS_WORDS = {
    "ok": "measured",
    "absent": "the site is not in the delivered sequence",
    "repeated": "the site is in the delivered sequence more than once",
    "no_reads": "no read ends at the site or runs through it",
}


@dataclass
class Result:
    """One barcode's linearisation: the site, what was found, and the counts."""
    barcode: str
    cut: CutSite
    status: str = "ok"                     # ok | absent | repeated | no_reads
    sites: list[Site] = field(default_factory=list)
    length: int = 0
    design_sites: int | None = None        # the site's places in the design; None: no design
    tally: Tally | None = None

    def as_row(self) -> dict:
        t = self.tally
        row = dict.fromkeys(COLUMNS, "")
        row.update(barcode=self.barcode, cut_site=self.cut.given, enzyme=self.cut.enzyme,
                   site=self.cut.site, status=self.status, sites=str(len(self.sites)),
                   positions=";".join(s.span(self.length) for s in self.sites),
                   design_sites="" if self.design_sites is None else str(self.design_sites),
                   tolerance_bp=str(END_TOLERANCE if t is None else t.tolerance),
                   margin_bp=str(THROUGH_MARGIN if t is None else t.margin))
        if t is None:
            return row
        ends = t.one_end + 2 * t.both_ends
        row.update(reads_used=str(t.reads), reads_ending_at_site=str(t.one_end + t.both_ends),
                   reads_both_ends_at_site=str(t.both_ends), read_ends_at_site=str(ends),
                   reads_through=str(t.through),
                   reads_elsewhere=str(t.reads - t.one_end - t.both_ends - t.through),
                   cut_molecules=f"{ends / 2:g}", uncut_molecules=str(t.through),
                   end_bin_bp=str(t.bin_bp),
                   read_ends_by_bin=",".join(str(c) for c in t.ends_by_bin))
        est = estimate(ends, t.through)
        if est is not None:
            row.update(linearised=f"{est[0]:.4f}", ci_low=f"{est[1]:.4f}",
                       ci_high=f"{est[2]:.4f}")
        return row


def measure(barcode: str, seq: str, cut: CutSite, design_seq: str | None = None) -> Result:
    """The barcode's Result before any read is counted: its site on delivered *seq*, and a
    Tally to count reads with when the site is there exactly once."""
    seq = seq.upper()
    sites = find_sites(seq, cut.site)
    res = Result(barcode, cut, sites=sites, length=len(seq),
                 design_sites=(None if design_seq is None
                               else len(find_sites(design_seq, cut.site))))
    if not sites:
        res.status = "absent"
    elif len(sites) > 1:
        res.status = "repeated"
    else:
        res.tally = Tally(len(seq), sites[0])
    return res


def finish(res: Result) -> Result:
    """*res* once its reads are counted: no_reads when none ended at the site or ran
    through it."""
    t = res.tally
    if t is not None and t.one_end + t.both_ends + t.through == 0:
        res.status = "no_reads"
    return res


def path_for(folder: Path, barcode: str) -> Path:
    return Path(folder) / f"{barcode}.{SUFFIX}"


def write(path: Path, res: Result) -> Path:
    row = res.as_row()
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        fh.write("\t".join(row[c] for c in COLUMNS) + "\n")
    return Path(path)


def read(path: Path) -> dict | None:
    """The row of a barcode's linearisation table, or None when there is none."""
    path = Path(path)
    if not path.is_file():
        return None
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows[0] if rows else None


def _int(v) -> int | None:
    try:
        return int(v)
    except (TypeError, ValueError):
        return None


def _float(v) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def record(row: dict | None) -> dict | None:
    """A table row as JSON's types (provenance.json, the report, the portal), without the
    per-bin read ends; None for no row."""
    if not row:
        return None
    ints = ("sites", "design_sites", "reads_used", "reads_ending_at_site",
            "reads_both_ends_at_site", "read_ends_at_site", "reads_through", "reads_elsewhere",
            "uncut_molecules", "tolerance_bp", "margin_bp", "end_bin_bp")
    floats = ("cut_molecules", "linearised", "ci_low", "ci_high")
    out: dict = {}
    for c in COLUMNS:
        if c == "read_ends_by_bin":
            continue
        v = row.get(c, "")
        out[c] = _int(v) if c in ints else _float(v) if c in floats else v
    out["information_only"] = True
    return out


def percent(rec: dict | None) -> str:
    """'72% (95% CI 69-75%)', to a tenth where the interval is narrower than 4 points (0.9%
    (95% CI 0.6-1.4%)), or what stopped the measure: the command line, the run page and the
    results CSV."""
    if not rec:
        return ""
    if rec.get("linearised") is None:
        status = rec.get("status") or ""
        if status == "repeated":
            return f"site found {rec.get('sites')} times"
        return {"absent": "site not found", "no_reads": "no reads at the site"}.get(status,
                                                                                    status)
    share, lo, hi = (rec[k] * 100 for k in ("linearised", "ci_low", "ci_high"))
    f = ".1f" if hi - lo < 4 else ".0f"
    return f"{share:{f}}% (95% CI {lo:{f}}-{hi:{f}}%)"


def where(rec: dict) -> str:
    """'at bases 3,630-3,635', or for several places 'at bases 301-306 and 607-612'."""
    spans = []
    for part in (rec.get("positions") or "").split(";"):
        if part:
            a, _, b = part.split(":")[0].partition("-")
            spans.append(f"{int(a):,}-{int(b):,}")
    if not spans:
        return ""
    return "at bases " + (spans[0] if len(spans) == 1
                          else ", ".join(spans[:-1]) + " and " + spans[-1])


def status_note(rec: dict) -> str:
    """Why there is no number, in a sentence, with what the design shows when it has the
    site; "" when there is one."""
    status = rec.get("status")
    if status == "ok":
        return ""
    design = rec.get("design_sites")
    if status == "absent":
        if design:
            return ("The site is in the design (" + ("once" if design == 1 else f"{design} times")
                    + ") but not in the delivered sequence, so nothing was measured.")
        return "The site is not in the delivered sequence, so nothing was measured."
    if status == "repeated":
        return (f"The site is in the delivered sequence {rec.get('sites')} times ({where(rec)}), "
                "so a read end can't be put down to one cut: nothing was measured.")
    if status == "no_reads":
        return "No read ends at the site or runs through it, so nothing was measured."
    return ""

"""A design's features, carried over to the clone.

A design uploaded as GenBank carries the user's own annotation: their genes by their own
names, exactly where they put them. What each difference does was worked out from
pLannotate's features alone, so a change in a gene pLannotate doesn't know came out "between
features", and a frameshift that made pLannotate call a fragment couldn't count codons. Here
the design's features are read (:func:`genbank_features`) and lifted onto the delivered
plasmid through the alignment of the two (:func:`lift`), turned with it when the design runs
the other way round, and cut short where the clone lacks the design's ends. They come first
when consequence says what a difference does (marked ``source="design"``).

A design uploaded as FASTA brings no annotation, so a change in a gene the clone has lost (a
deletion that takes out most of AmpR) couldn't be named. :class:`DesignAnnotator` gives such
a design pLannotate's features, annotated once and kept in the same cache as the samples'
(annotate_cache), marked ``source="design-pLannotate"``: the report names them plainly and
says where they came from on hover. A GenBank design keeps its own.

Features are in steps.variants.load_features form with a seventh element, the source:
(name, type, start, end, strand, partial, "design" or "design-pLannotate"); 1-based,
inclusive, a feature across base 1 has start > end. Reading GenBank needs Biopython (the
genbank extra): without it a design simply brings no features.
"""

from __future__ import annotations

import hashlib
import io
import json
import logging
from pathlib import Path

log = logging.getLogger(__name__)

GENBANK_SUFFIXES = (".gb", ".gbk", ".genbank", ".gbff")
# Beside a references file: {design name: features} for the designs that came as GenBank, when
# the file itself holds only their sequences (the portal writes one FASTA of a run's designs).
SIDECAR_SUFFIX = ".features.json"
PLANNOTATE_SOURCE = "design-pLannotate"

# Feature types that aren't features of the plasmid's sequence.
_SKIP = {"source", "misc_difference", "variation", "primer", "old_sequence"}


def _name(f) -> str:
    q = f.qualifiers
    for key in ("label", "gene", "product", "standard_name", "note", "locus_tag"):
        if q.get(key):
            return str(q[key][0])
    return f.type


def genbank_features(source) -> dict[str, list[tuple]]:
    """{record name: features} from a GenBank file or text, in the design's own positions.
    Empty without Biopython or when it can't be read."""
    try:
        from Bio import SeqIO
    except ImportError:
        return {}
    try:
        text = Path(source).read_text(encoding="utf-8") if isinstance(source, Path) else source
        records = list(SeqIO.parse(io.StringIO(text), "genbank"))
    except (OSError, ValueError) as exc:
        log.warning("design features not read: %s", exc)
        return {}
    out = {}
    for rec in records:
        n = len(rec.seq)
        feats = []
        for f in rec.features:
            if f.type in _SKIP or f.location is None:
                continue
            parts = sorted(getattr(f.location, "parts", [f.location]), key=lambda p: int(p.start))
            starts = [int(p.start) for p in parts]
            ends = [int(p.end) for p in parts]
            if len(parts) > 1 and min(starts) == 0 and max(ends) == n:
                # a join across base 1: from the part at the end round to the part at the start
                start = max(s for s in starts if s > 0) + 1 if any(s > 0 for s in starts) else 1
                end = min(e for e, s in zip(ends, starts) if s == 0)
            else:
                start, end = min(starts) + 1, max(ends)
            strand = -1 if (f.location.strand or 1) < 0 else 1
            feats.append((_name(f), f.type, start, end, strand, None, "design"))
        out[(rec.name or rec.id or "").split()[0]] = feats
    return out


def _position_map(design: str, assembly: str) -> tuple[dict[int, int], bool] | None:
    """{design position: assembly position} (0-based) where the two align base to base, and
    whether the design runs the other way round. None when they don't align."""
    from .benchmark import compare_detail
    d = compare_detail(assembly, design, want_msa=True)
    msa = d.get("msa")
    if not d.get("aligned") or not msa:
        return None
    n_ref, n_asm, minus = msa["ref_len"], msa["qry_len"], bool(msa.get("minus"))
    rp, qp = msa["ref_start"] - 1, msa["qry_start"]
    out = {}
    for rc, qc in zip(msa["ref"], msa["qry"]):
        if rc != "-" and qc != "-":
            q = qp % n_asm
            out.setdefault(rp % n_ref, (n_asm - 1 - q) if minus else q)
        if rc != "-":
            rp += 1
        if qc != "-":
            qp += 1
        if rp - (msa["ref_start"] - 1) >= n_ref:
            break                         # past one turn of the design: the uncovered tail
    return out, minus


def lift(features: list[tuple], design: str, assembly: str) -> list[tuple]:
    """*features* (on *design*) placed on *assembly*: each end at the base it aligns to,
    turned when the design runs the other way, and cut back to the part the clone holds
    (then marked partial). A feature with no aligned base is left out."""
    if not features:
        return []
    mapped = _position_map(design.upper(), assembly.upper())
    if mapped is None:
        return []
    pos, minus = mapped
    n = len(design)
    out = []
    for f in features:
        name, ftype, start, end, strand = f[:5]
        span = (list(range(start - 1, end)) if start <= end
                else list(range(start - 1, n)) + list(range(0, end)))
        hit = [p for p in span if p in pos]
        if not hit:
            continue
        first, last = pos[hit[0]], pos[hit[-1]]
        partial = (len(hit), len(span)) if (hit[0] != span[0] or hit[-1] != span[-1]) else None
        if minus:
            first, last, strand = last, first, -strand
        out.append((name, ftype, first + 1, last + 1, strand, partial,
                    f[6] if len(f) > 6 else "design"))
    return out


def is_design(f) -> bool:
    """*f* is a design's feature (its GenBank's, or pLannotate's on the design)."""
    return len(f) > 6 and str(f[6]).startswith("design")


def write_sidecar(references: Path, features: dict[str, list[tuple]]) -> None:
    """Keep *features* ({design name: features}) beside the *references* file."""
    path = Path(references).with_name(Path(references).stem + SIDECAR_SUFFIX)
    path.write_text(json.dumps({k: [list(f) for f in v] for k, v in features.items()}),
                    encoding="utf-8")


def _sidecar(references: Path) -> dict[str, list[tuple]]:
    path = Path(references).with_name(Path(references).stem + SIDECAR_SUFFIX)
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    out = {}
    for name, feats in (raw.items() if isinstance(raw, dict) else ()):
        try:
            out[name] = [(str(f[0]), str(f[1]), int(f[2]), int(f[3]), int(f[4]),
                          tuple(f[5]) if f[5] else None, "design") for f in feats]
        except (IndexError, TypeError, ValueError):
            continue
    return out


class DesignAnnotator:
    """The features of the design a sample is checked against, in the design's own positions:
    ``annotator(name, seq)``. Its GenBank's when it came as GenBank (a GenBank file among
    *references*, or the sidecar beside a references file), else pLannotate's on the design,
    annotated once per sequence (*cache*, the samples' annotation cache) with its files kept
    in *out_dir*. Empty when there are none or pLannotate can't run: a design without
    features is still compared, as before. Picklable, for a pool of variant workers."""

    def __init__(self, references: Path | None = None, *, cache=None, threads: int = 1,
                 out_dir: Path | None = None, plannotate: bool = True, fast: bool = False,
                 rfam: bool = False):
        self.references = Path(references) if references is not None else None
        self.cache, self.threads, self.plannotate = cache, max(1, threads), plannotate
        # the samples' pLannotate mode (the Fast preset's --fast): a design annotated the other
        # way is a second, full search (Rfam included) and never the samples' cache entry
        self.fast, self.rfam = fast, rfam
        self.out_dir = Path(out_dir) if out_dir is not None else None
        self._genbank: dict | None = None
        self._seen: dict[str, list[tuple]] = {}

    def _genbank_features(self) -> dict[str, list[tuple]]:
        if self._genbank is None:
            found: dict[str, list[tuple]] = {}
            ref = self.references
            if ref is not None and ref.is_file():
                if ref.suffix.lower() in GENBANK_SUFFIXES:
                    found.update(genbank_features(ref))
                found.update(_sidecar(ref))
            elif ref is not None and ref.is_dir():
                for f in sorted(ref.iterdir()):
                    if f.is_file() and f.suffix.lower() in GENBANK_SUFFIXES:
                        found.update(genbank_features(f))
            self._genbank = found
        return self._genbank

    def __call__(self, name: str, seq: str) -> list[tuple]:
        own = self._genbank_features().get(name)
        if own:
            return own
        seq = (seq or "").upper()
        if not seq or self.out_dir is None:
            return []
        digest = hashlib.sha256(seq.encode()).hexdigest()[:16]
        if digest not in self._seen:
            self._seen[digest] = self._annotate(seq, digest)
        return self._seen[digest]

    def _annotate(self, seq: str, digest: str) -> list[tuple]:
        from .steps.annotate import annotate_barcode
        from .steps.variants import load_features
        label = f"design_{digest}"
        folder = self.out_dir / label
        try:
            if not load_features(folder, label):
                if not self.plannotate:
                    return []
                folder.mkdir(parents=True, exist_ok=True)
                fasta = folder / f"{label}.fasta"
                fasta.write_text(f">{label}\n{seq}\n", encoding="utf-8")
                result = annotate_barcode(label, fasta, folder, threads=self.threads,
                                          cache=self.cache, fast=self.fast,
                                          rfam=self.rfam)
                if result.status != "ok":
                    log.warning("the design wasn't annotated (%s): its differences are named "
                                "from the clone's features only", result.status)
                    return []
            feats = load_features(folder, label)
        except Exception as exc:          # never fails a sample: the design is still compared
            log.warning("the design wasn't annotated: %s", exc)
            return []
        return [tuple(f[:6]) + (PLANNOTATE_SOURCE,) for f in feats]


USED_SUFFIX = "design_features.json"


def save_used(folder: Path, barcode: str, features: list[tuple]) -> None:
    """Keep the design features a barcode's check used beside its differences (12_variants),
    for what reads the run folder later (the consequences table, comparing two clones)."""
    path = Path(folder) / f"{barcode}.{USED_SUFFIX}"
    if features:
        path.write_text(json.dumps([list(f) for f in features]), encoding="utf-8")
    else:
        path.unlink(missing_ok=True)


def read_used(path: Path) -> list[tuple] | None:
    """One file :func:`save_used` wrote, or None when there is none."""
    try:
        raw = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    out = []
    for f in raw if isinstance(raw, list) else ():
        try:
            out.append((str(f[0]), str(f[1]), int(f[2]), int(f[3]), int(f[4]),
                        tuple(f[5]) if f[5] else None, str(f[6]) if len(f) > 6 else "design"))
        except (IndexError, TypeError, ValueError):
            continue
    return out


def load_used(run_dir: Path, barcode: str) -> list[tuple]:
    """What :func:`save_used` kept for *barcode* in a run folder (or a batch run's), else []."""
    for folder in (Path(run_dir), Path(run_dir) / "barcodes" / barcode):
        got = read_used(folder / "12_variants" / f"{barcode}.{USED_SUFFIX}")
        if got is not None:
            return got
    return []


class LazyFeatures(dict):
    """{design name: features}, each annotated only when it is asked for: a set can hold 96
    designs, and the validation report uses the closest and the runner-up."""

    def __init__(self, annotator: DesignAnnotator, designs: dict[str, str]):
        super().__init__()
        self._annotator, self._designs = annotator, designs

    def __bool__(self):
        # true while it holds or can make any: callers write "design_features or {}"
        return bool(self._designs) or dict.__len__(self) > 0

    def get(self, name, default=None):
        if name not in self and name in self._designs:
            self[name] = self._annotator(name, self._designs[name])
        return super().get(name, default)


def removed(deleted: set[int], features: list[tuple], length: int) -> list[dict]:
    """The design's *features* a deletion takes bases out of: *deleted* are the design's
    positions it lacks (1-based). Each as {name, type, bases, length}, genes first."""
    out = []
    for f in features or ():
        name, ftype, start, end = f[:4]
        span = (range(start, end + 1) if start <= end
                else list(range(start, length + 1)) + list(range(1, end + 1)))
        gone = sum(1 for p in span if p in deleted)
        if gone:
            out.append({"name": name, "type": ftype, "bases": gone, "length": len(span)})
    out.sort(key=lambda x: (x["type"] != "CDS", -x["bases"], x["name"]))
    return out

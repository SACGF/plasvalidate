"""Which reference a barcode is checked against: the one named for it, or the closest one.

A run can carry one design per sample, or a set of designs that the samples are drawn from
(4 plasmids x 12 clones, a parent and its mutants, a library of inserts in one backbone).
``--references`` used to need each design named after its barcode or alias; with
``--reference-match closest`` every record of the set is scored against the polished
plasmid and the closest is used, so a set needs no naming.

The closest is the design the plasmid differs from least: substitutions, inserted and
missing bases, and (for a whole-plasmid design) plasmid bases the design doesn't hold.
Whole-plasmid designs that align are preferred to inserts, and both to designs that don't
align at all. A design marked as an insert (``--insert-reference``), or shorter than half
the plasmid, is an insert: only the stretch it covers counts. One marked as an insert but
within 5% of the plasmid's own length is the whole design (steps.variants.checks_region).

The chosen design is written to ``10a_reference/<barcode>.reference.fasta``, so the
reorient and variants steps both use the same one, and every candidate's score to
``<barcode>.match.json`` for the report. Pure Python apart from the alignment (mappy).
"""

from __future__ import annotations

import json
import logging
from dataclasses import asdict, dataclass
from pathlib import Path

log = logging.getLogger(__name__)

MATCH_SUFFIX = "match.json"
REFERENCE_SUFFIX = "reference.fasta"
MODES = ("name", "closest")      # (and "chosen", recorded when the sheet names one)
# A design under this share of the plasmid's length is an insert (as steps.variants
# treats it: a region check).
INSERT_FRACTION = 0.5


@dataclass
class Candidate:
    name: str
    length: int
    insert: bool
    aligned: bool = False
    identity: float = 0.0          # aligned-block identity, 0..1
    differences: int = 0           # substitutions + inserted/missing bases (+ unaligned)
    snps: int = 0
    indel_bp: int = 0
    unaligned_bp: int = 0
    ref_covered: float = 0.0       # share of the design the plasmid holds
    ambiguous: int = 0             # IUPAC codes in the design (a library design, NNK...)
    # an insert chosen over the backbone it went into (backbone + insert): the backbone's name
    # and its differences from the plasmid
    backbone: str = ""
    backbone_differences: int | None = None

    @property
    def tier(self) -> int:
        """0: a whole-plasmid design that aligns, 1: an insert that aligns, 2: neither."""
        if not self.aligned or self.ref_covered < 0.5:
            return 2
        return 1 if self.insert else 0


def _key(c: Candidate):
    # an IUPAC code isn't a difference, so a library design (NNK) would tie with the
    # specific variant a clone carries: the fewer ambiguous bases, the closer
    return (c.tier, c.differences, c.ambiguous, -c.identity, c.name)


def score(assembly: str, name: str, seq: str, *, insert: bool = False) -> Candidate:
    """How far *assembly* (the plasmid) is from the design *seq*, circular-aware and on
    either strand. An IUPAC code in the design matches any base it stands for."""
    from .benchmark import compare_detail
    from .steps.variants import _base_matches, checks_region

    seq = seq.upper()
    # marked as an insert but about the plasmid's own length, it is the whole design (#61)
    insert = (checks_region(len(seq), len(assembly), insert) if assembly
              else insert or len(seq) < INSERT_FRACTION * len(assembly))
    cand = Candidate(name=name, length=len(seq), insert=insert,
                     ambiguous=sum(1 for b in seq if b not in "ACGT"))
    if not assembly or not seq:
        return cand
    d = compare_detail(assembly, seq, want_msa=False)
    if not d["aligned"]:
        return cand
    snps = sum(1 for v in d["variants"]
               if v["kind"] == "SNP" and not _base_matches(v["ref"], v["alt"]))
    cand.aligned = True
    cand.identity = d["identity"]
    cand.snps = snps
    cand.indel_bp = d["indel_bp"]
    cand.unaligned_bp = d["unaligned_bp"]
    cand.ref_covered = 1.0 - (d["missing_bp"] / len(seq) if seq else 1.0)
    # the plasmid's own bases outside an insert are the backbone, not a difference
    cand.differences = snps + d["indel_bp"] + (0 if insert else d["unaligned_bp"])
    return cand


# Backbone + insert (1.2 #35): a set of one backbone and a library of inserts. A whole design
# that aligns always ranked before an insert, so for backbone + insA the bare backbone, with
# insA's length of plasmid bases it lacks, beat insA with none: the clone failed and its insert
# went unnamed. An insert that matches (BACKBONE_INSERT_MAX_DIFF) is now chosen when the
# closest whole design matches the plasmid with that insert cut out (BACKBONE_MAX_DIFF), and
# that backbone is recorded with its differences outside the insert.
BACKBONE_INSERT_MAX_DIFF = 0.005     # of the insert's length (at least 2 bases)
BACKBONE_MAX_DIFF = 0.01             # of the backbone's length (at least 10 bases)


def _without(assembly: str, insert: str) -> str | None:
    """*assembly* (circular) with the stretch *insert* aligns to cut out, or None."""
    try:
        import mappy
    except ImportError:
        return None
    L = len(assembly)
    a = mappy.Aligner(seq=assembly + assembly, preset="asm5")
    hits = [h for h in a.map(insert) if h.is_primary] if a else []
    if not hits:
        return None
    h = max(hits, key=lambda h: h.mlen)
    st, en = h.r_st % L, h.r_st % L + (h.r_en - h.r_st)
    if en - st >= L:
        return None
    return (assembly + assembly)[en:st + L]


def _backbone_insert(assembly: str, records: dict, ranked: list[Candidate]) -> list[Candidate]:
    """*ranked* with the insert first when the closest whole design is the backbone it went
    into (see BACKBONE_INSERT_MAX_DIFF); unchanged otherwise."""
    if not ranked or ranked[0].tier != 0 or ranked[0].differences <= 0:
        return ranked
    bb = ranked[0]
    fits = sorted((c for c in ranked if c.tier == 1 and c.differences < bb.differences
                   and c.differences <= max(2, BACKBONE_INSERT_MAX_DIFF * c.length)),
                  key=lambda c: (c.differences, -c.length, c.name))
    for ins in fits:
        rest = _without(assembly, records[ins.name])
        if not rest:
            continue
        outside = score(rest, bb.name, records[bb.name])
        if (outside.aligned and outside.ref_covered >= 0.95
                and outside.differences <= max(10, BACKBONE_MAX_DIFF * bb.length)):
            ins.backbone, ins.backbone_differences = bb.name, outside.differences
            return [ins] + [c for c in ranked if c is not ins]
    return ranked


def rank(assembly: str, records: list[tuple[str, str]], inserts=()) -> list[Candidate]:
    """Every design in *records* ((name, sequence) pairs) scored against *assembly*,
    closest first. *inserts* names the designs to check as inserts. An insert goes first
    when the closest whole design is just the backbone it went into (_backbone_insert)."""
    inserts = set(inserts or ())
    assembly = assembly.upper()
    ranked = sorted((score(assembly, name, seq, insert=name in inserts) for name, seq in records),
                    key=_key)
    return _backbone_insert(assembly, {n: s.upper() for n, s in records}, ranked)


def intended_name(alias: str | None, names, barcode: str | None = None) -> str | None:
    """The design a sample's alias names (a clone called "pA-3" was meant to be pA): the
    longest design name the alias holds as a whole word, ignoring case, or None when it names
    none, or two equally long ones. A tube swap then shows as "named for pA; closest is pB"
    rather than a quiet "identical to pB"."""
    import re
    alias = (alias or "").strip()
    if not alias or (barcode and alias.lower() == barcode.lower()):
        return None
    hits = [n for n in names if n and re.search(
        r"(?<![A-Za-z0-9])" + re.escape(n) + r"(?![A-Za-z0-9])", alias, re.IGNORECASE)]
    if not hits:
        return None
    longest = max(len(n) for n in hits)
    top = [n for n in hits if len(n) == longest]
    return top[0] if len(top) == 1 else None


def record_name(header: str, fallback: str) -> str:
    """A design's name: the first word of its header (GenBank: its LOCUS name)."""
    words = (header or "").split()
    return words[0] if words else fallback


def all_records(references: Path) -> list[tuple[str, str]]:
    """(name, sequence) for every design in *references*: one FASTA or GenBank file of any
    number of records, or a folder of them. A record without a header takes its file's
    name. Raises ReferenceError when a file can't be read or holds no sequence."""
    from .steps.reorient import (ReferenceError, _clean_sequence, _reference_records,
                                 _reference_stem)

    references = Path(references)
    if references.is_dir():
        files = [p for p in sorted(references.iterdir())
                 if p.is_file() and not p.name.startswith(".") and _reference_stem(p)]
    else:
        files = [references]
    out: list[tuple[str, str]] = []
    for path in files:
        stem = _reference_stem(path) or path.stem
        recs = _reference_records(path)
        for i, (header, raw) in enumerate(recs):
            name = record_name(header, stem if len(recs) == 1 else f"{stem}_{i + 1}")
            out.append((name, _clean_sequence(raw, f"{path.name} record {name}")))
    if not out:
        raise ReferenceError(f"{references.name}: no sequence records")
    # a name picks one sequence: a second "pX" is "pX_2" (the portal names a set the same way)
    seen: dict[str, int] = {}
    taken = {name for name, _ in out}
    named = []
    for name, seq in out:
        if name in seen:
            k = seen[name] + 1
            while f"{name}_{k}" in taken:
                k += 1
            seen[name] = k
            taken.add(f"{name}_{k}")
            named.append((f"{name}_{k}", seq))
        else:
            seen[name] = 1
            named.append((name, seq))
    return named


# A sample sheet's reference cell that asks for no check (as the portal reads it).
NO_REFERENCE = ("none", "no", "-")


def resolve(references: Path | None, barcode: str, assembly: str, out_dir: Path, *,
            mode: str = "name", alias: str | None = None, inserts=(),
            named: str | None = None) -> Path | None:
    """The design *barcode* is checked against, written to ``out_dir`` as a one-record
    FASTA (with its match record beside it), or None when there is none to use: no
    references, none named for this barcode (``name``), or a file that can't be read. Then
    the steps are handed *references* as given, so they report it as before."""
    from .steps.reorient import ReferenceError, find_reference, load_reference_record

    if references is None:
        return None
    if mode not in MODES:
        raise ValueError(f"reference match must be one of {', '.join(MODES)}, not {mode!r}")
    inserts = tuple(inserts or ())
    try:
        chosen_name = None
        if named and named.lower() not in ("", "closest", "auto"):
            # the sample sheet names the design (its reference column): that one, scored
            # alone; a name the set lacks falls back to the run's own way, with a warning
            records = all_records(references)
            chosen_name = next((n for n, _s in records if n.lower() == named.lower()), None)
            if chosen_name is None:
                log.warning("%s: the sample sheet names the reference %r, which isn't in %s; "
                            "using the %s one", barcode, named, Path(references).name,
                            "closest" if mode == "closest" else "named")
        if chosen_name is not None:
            name, seq = chosen_name, dict(records)[chosen_name]
            candidates = [score(assembly.upper(), name, seq, insert=name in inserts)]
            mode = "chosen"
        elif mode == "closest":
            records = all_records(references)
            candidates = rank(assembly, records, inserts) if assembly else []
            if not candidates:
                return None
            best = candidates[0]
            name, seq = best.name, dict(records)[best.name]
        else:
            path = find_reference(references, barcode, alias)
            if path is None:
                return None
            name, seq = load_reference_record(path, barcode, alias)
            candidates = [score(assembly.upper(), name, seq, insert=name in inserts)]
    except (ReferenceError, OSError) as exc:
        log.warning("%s: reference not usable: %s", barcode, exc)
        return None
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ref_path = out_dir / f"{barcode}.{REFERENCE_SUFFIX}"
    with open(ref_path, "w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i:i + 80] + "\n")
    chosen = next(c for c in candidates if c.name == name)
    record = {"barcode": barcode, "mode": mode, "chosen": name, "insert": chosen.insert,
              **({"backbone": chosen.backbone,
                  "backbone_differences": chosen.backbone_differences}
                 if chosen.backbone else {}),
              "length": len(seq), "n_references": len(candidates),
              "candidates": [asdict(c) | {"tier": c.tier} for c in candidates]}
    if mode == "closest":
        meant = intended_name(alias, [c.name for c in candidates], barcode)
        if meant and meant != name:
            other = next(c for c in candidates if c.name == meant)
            record["intended"] = meant
            record["intended_differences"] = other.differences if other.aligned else None
    (out_dir / f"{barcode}.{MATCH_SUFFIX}").write_text(json.dumps(record, indent=1),
                                                     encoding="utf-8")
    log.info("%s: checked against %s%s (%s of %d)", barcode, name,
             f" in {chosen.backbone}" if chosen.backbone else "",
             {"closest": "closest", "chosen": "chosen in the sheet"}.get(mode, "named"),
             len(candidates))
    return ref_path


def read_match(folder: Path, barcode: str) -> dict | None:
    """The match record :func:`resolve` wrote for *barcode* in *folder*, or None."""
    p = Path(folder) / f"{barcode}.{MATCH_SUFFIX}"
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None

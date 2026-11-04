"""Stage 12b (with ``--primers``): each sample's insert from its primers (validation_engine.inserts).

Writes, in the barcode's ``12b_inserts``:

* ``<barcode>.insert.fasta``: each insert found, 5' primer first, primers included;
* ``insert_summary.tsv``: one row per primer pair (or per insert, when a pair binds more than
  once): where it sits, its strand, the mismatches in each primer, and, when the sample was
  checked against a design whose insert is known, where that insert reference lies.

Coordinates are 1-based and inclusive on the forward strand of the delivered sequence, with
start > end across base 1, as ``plasmid_span`` is. For EPI2ME's BED, use start - 1 and end.
A label only: QC reads none of it.
"""

from __future__ import annotations

import logging
from pathlib import Path

from .. import inserts as ins
from ..tsv import read_tsv
from .reorient import _longest_seq, read_fasta_records

log = logging.getLogger(__name__)

SUMMARY = "insert_summary.tsv"
SUFFIX = "insert.fasta"
COLUMNS = ("barcode", "alias", "primers", "status", "candidate", "start", "end", "length",
           "strand", "mismatches_5", "mismatches_3", "crosses_origin", "insert_reference",
           "reference_span", "reference_differences")


def _record_ids(barcode: str, found: list[tuple[str, list]]) -> list[list[str]]:
    """The FASTA IDs of each pair's inserts: the barcode alone for one insert in all, else
    ``barcode.set``, or ``barcode.set.k`` when a pair binds more than once."""
    total = sum(len(f) for _, f in found)
    out = []
    for name, f in found:
        if total == 1:
            out.append([barcode] * len(f))
        elif len(f) == 1:
            out.append([f"{barcode}.{name}"])
        else:
            out.append([f"{barcode}.{name}.{k}" for k in range(1, len(f) + 1)])
    return out


def write_fasta(path: Path, records: list[tuple[str, str]], width: int = 60) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def _variant_row(variants_dir: Path | None, barcode: str) -> dict | None:
    p = (variants_dir / "variant_summary.tsv") if variants_dir else None
    if p is None or not p.is_file():
        return None
    header, rows = read_tsv(p)
    for r in rows:
        if r and r[0] == barcode:
            return dict(zip(header, r))
    return None


def _insert_reference(final: str, barcode: str, variants_dir: Path | None,
                      insert_reference: Path | None) -> tuple[str, str, str]:
    """(name, span "a-b", differences) of the insert reference on the plasmid, or blanks.

    When the design the sample was checked against is itself an insert, its span comes from
    the variants stage; when it has a separate stored insert (the portal's design inserts,
    by design name), that insert is compared once here, as variants compares a region."""
    row = _variant_row(variants_dir, barcode)
    if row and (row.get("insert") == "yes" or row.get("status") == "region") \
            and row.get("plasmid_span"):
        return row.get("ref_name", ""), row["plasmid_span"], row.get("total", "")
    if insert_reference is None or not Path(insert_reference).is_file() or not row:
        return "", "", ""
    design = row.get("ref_name") or ""
    seq = next((s for name, s in read_fasta_records(Path(insert_reference))
                if name.split()[0] == design), None) if design else None
    if not seq:
        return "", "", ""
    from .variants import compare
    cmp = compare(final, seq, insert=True)
    if cmp.status == "no_alignment" or not cmp.plasmid_span:
        return design, "", ""
    return design, f"{cmp.plasmid_span[0]}-{cmp.plasmid_span[1]}", str(len(cmp.variants))


def run(final_fasta: Path, out_dir: Path, primers, *, barcode: str, alias: str | None = None,
        max_mismatches: int = 2, variants_dir: Path | None = None,
        insert_reference: Path | None = None) -> list[dict]:
    """Find each primer pair's insert on *final_fasta* (see the module docstring). *primers*
    is a primers file or a list of PrimerPair. Returns the summary rows."""
    pairs = primers if isinstance(primers, list) else ins.read_primers(Path(primers))
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    seq = (_longest_seq(Path(final_fasta)) or "").upper() if Path(final_fasta).is_file() else ""
    L = len(seq)
    ref_cells = ("", "", "")
    if seq and (variants_dir is not None or insert_reference is not None):
        try:
            ref_cells = _insert_reference(seq, barcode, variants_dir, insert_reference)
        except Exception as exc:                 # it labels; never lose the inserts to it
            log.warning("%s: insert reference not placed: %s", barcode, exc)
    rows: list[dict] = []
    found: list[tuple[str, list]] = []
    for pair in pairs:
        base = {"barcode": barcode, "alias": alias or barcode, "primers": pair.name}
        status, inserts = ins.find(seq, pair, max_mismatches) if seq else (ins.NO_SEQUENCE, [])
        if inserts:
            found.append((pair.name, inserts))
            for k, x in enumerate(inserts, 1):
                rows.append({**base, "status": status, "candidate": str(k),
                             "start": str(x.start), "end": str(x.end), "length": str(x.length),
                             "strand": x.strand, "mismatches_5": str(x.mismatches_5),
                             "mismatches_3": str(x.mismatches_3),
                             "crosses_origin": "yes" if x.crosses_origin else "no",
                             **dict(zip(("insert_reference", "reference_span",
                                         "reference_differences"),
                                        ref_cells if status == ins.FOUND else ("", "", "")))})
            continue
        row = {**base, "status": status}
        if status in (ins.ONLY_5, ins.ONLY_3):
            # where the one primer found binds, so the report can say so
            primer = pair.five if status == ins.ONLY_5 else pair.three
            s = min(ins.sites(seq, primer, max_mismatches),
                    key=lambda x: (x.mismatches, x.start))
            a, b = ins.site_span(s, L)
            row.update({"start": str(a), "end": str(b), "strand": s.strand,
                        ("mismatches_5" if status == ins.ONLY_5 else "mismatches_3"):
                            str(s.mismatches)})
        rows.append(row)
    fasta = out_dir / f"{barcode}.{SUFFIX}"
    if found:
        recs = []
        for (name, inserts), ids in zip(found, _record_ids(barcode, found)):
            for x, rid in zip(inserts, ids):
                recs.append((f"{rid} primers={name} {x.start}-{x.end} strand={x.strand} "
                             f"length={x.length}", x.seq))
        write_fasta(fasta, recs)
    else:
        fasta.unlink(missing_ok=True)
    with open(out_dir / SUMMARY, "w", encoding="utf-8") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")).replace("\t", " ") for c in COLUMNS) + "\n")
    return rows


def read_summary(path: Path, barcode: str | None = None) -> list[dict]:
    """The rows of an insert summary (all, or one barcode's)."""
    path = Path(path)
    if not path.is_file():
        return []
    header, rows = read_tsv(path)
    out = [dict(zip(header, r)) for r in rows if r and any(r)]
    return [r for r in out if barcode is None or r.get("barcode") == barcode]

"""The delivered plasmid as its reverse complement: FASTA, GenBank and pLannotate's table.

Without a reference the sequence starts at its origin of replication and reads in the
origin's direction, which can be the other way round from a lab's own design file; free
SnapGene can't flip a sequence on import. These turn the deliverables round as they are
downloaded: pLannotate's features stay the same features, each on the other strand at the
mirrored position (base i of an L bp plasmid becomes base L - i + 1), so nothing is
annotated again. The interactive map can't be turned round this way and isn't offered.
"""

from __future__ import annotations

import csv
import io

_COMP = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn", "TGCAYRMKVHDBNtgcayrmkvhdbn")


def revcomp(seq: str) -> str:
    """The reverse complement, IUPAC codes and case kept."""
    return seq.translate(_COMP)[::-1]


def fasta(text: str) -> str:
    """Each record of a FASTA text reverse-complemented, its header marked as such."""
    out, header, chunks = [], None, []

    def flush():
        if header is not None:
            seq = revcomp("".join(chunks))
            out.append(f">{header} reverse complement\n")
            out.extend(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60))

    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            flush()
            header, chunks = line[1:].strip(), []
        elif line and header is not None:
            chunks.append(line)
    flush()
    return "".join(out)


def genbank(text: str) -> str:
    """Each record of a GenBank text reverse-complemented with its features (each on the
    other strand at the mirrored position, a feature across base 1 still across it) and its
    annotations (molecule type, topology) kept. Needs Biopython (the genbank extra): a
    ValueError without it."""
    try:
        from Bio import SeqIO
    except ImportError as exc:
        raise ValueError("turning a GenBank file round needs Biopython") from exc

    records = []
    for rec in SeqIO.parse(io.StringIO(text), "genbank"):
        rc = rec.reverse_complement(id=True, name=True, description=True, features=True,
                                    annotations=True, letter_annotations=True, dbxrefs=True)
        rc.description = (rec.description + " (reverse complement)").strip()
        records.append(rc)
    buf = io.StringIO()
    SeqIO.write(records, buf, "genbank")
    return buf.getvalue()


def plannotate_csv(text: str, length: int) -> str:
    """pLannotate's feature table for the reverse complement of an *length* bp plasmid: each
    feature's 0-based start and exclusive end mirrored, its strand turned. Other columns as
    they were (a feature's own sequence reads the same on its own strand)."""
    rows = list(csv.reader(io.StringIO(text)))
    if not rows:
        return text
    head = rows[0]
    try:
        si, ei = head.index("start location"), head.index("end location")
    except ValueError:
        return text
    ti = head.index("strand") if "strand" in head else None
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(head)
    for r in rows[1:]:
        if len(r) <= max(si, ei):
            w.writerow(r)
            continue
        try:
            start, end = int(float(r[si])), int(float(r[ei]))
        except ValueError:
            w.writerow(r)
            continue
        r = list(r)
        r[si], r[ei] = str(length - end), str(length - start)
        if ti is not None and ti < len(r):
            try:
                r[ti] = str(-int(float(r[ti])))
            except ValueError:
                pass
        w.writerow(r)
    return out.getvalue()


def sequence_length(fasta_text: str) -> int:
    """The length of the first record of a FASTA text."""
    n, seen = 0, False
    for line in fasta_text.splitlines():
        if line.startswith(">"):
            if seen:
                break
            seen = True
        elif seen:
            n += len(line.strip())
    return n

"""Export per-sample deliverables in EPI2ME-style, alias-named layout.

Repackages the pipeline's per-barcode outputs into client/reviewer-friendly files
named by the sample-sheet alias, matching EPI2ME wf-clone-validation so results can
be opened or compared side-by-side:

  <alias>.final.fasta        polished plasmid sequence (header '>alias')
  <alias>.final.fastq        the same bases with their read-support quality (support_quality),
                             when the support step ran on them
  <alias>.annotations.gbk    GenBank annotation (load into SnapGene/Benchling)
  <alias>.plasmid_map.html   interactive circular plasmid map
  <alias>.annotations.csv    feature table

and, when the sample was checked against a reference:

  <alias>.design.fasta       the design it was checked against (the closest, or its own)
  <alias>.differences.tsv    each difference from that design, on the plasmid
  <alias>.consequences.tsv   what each difference does: codon, amino acid, HGVS, the reads

and, for a sample holding two versions of its plasmid (1.3.4):

  <alias>.second_version.fasta   the other version, built from the reads that carry it, its
                                 header naming its share of the reads; and in support/, every
                                 such sample's row of second_version_summary.tsv (the sites,
                                 the reads used, the share, and why one was not delivered)

and, with --primers, <alias>.insert.fasta: the insert between the primers, primers included;
and <alias>.dotplot.svg, the report's dot plot of the sequence against itself (when there is
one to draw); with a cut site, <alias>.linearisation.tsv: how much of the sample was cut there
(linearisation.py, information only); and always, when the run recorded it:

  <alias>.provenance.json    what produced it: versions and settings (schema_version 1)

The sequence is our final assembly (reorient output if it ran, else polish); the
annotation files are the pLannotate outputs, copied and renamed, the GenBank named after the
sample with the version, QC verdict and reference in its description.
"""

from __future__ import annotations

import csv
import logging
import re
import shutil
import textwrap
from dataclasses import dataclass, field
from pathlib import Path

from . import support_quality
from .samplesheet import load_sample_sheet, sanitize_alias
from .steps.reorient import _longest_seq

log = logging.getLogger(__name__)

_FASTA_SUFFIXES = (".fasta", ".fa", ".fna")


@dataclass
class ExportResult:
    barcode: str
    alias: str
    files: list = field(default_factory=list)
    status: str = "ok"          # ok | no_assembly


def _final_fasta(run_dir: Path, barcode: str) -> Path | None:
    """Our most-processed sequence: prefer reorient, else the Medaka polish (which now
    polishes the read-anchored consensus)."""
    for sub in ("10b_polish", "10_reorient", "09_polish"):
        for suffix in _FASTA_SUFFIXES:
            cand = run_dir / sub / f"{barcode}{suffix}"
            if cand.exists():
                return cand
    return None


def _write_fasta(path: Path, name: str, seq: str, width: int = 60) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), width):
            fh.write(seq[i : i + width] + "\n")


# pLannotate names every record "construct" with an empty definition, so 96 clones imported
# into Benchling or Geneious were 96 records called "construct". The exported copy is named
# after the sample (the annotation cache keeps pLannotate's own file).
_LOCUS = re.compile(r"^LOCUS\s+\S+\s+(\d+) bp(.*)$")
_CONT = " " * 12                         # a GenBank continuation line's indent


def locus_name(alias: str | None, barcode: str | None = None) -> str:
    """A GenBank LOCUS name for the sample: its alias with anything but letters, digits,
    '_', '-' and '.' made '_', at most 16 characters (what GenBank readers accept)."""
    name = re.sub(r"[^A-Za-z0-9_.\-]", "_", (alias or barcode or "").strip())[:16]
    return name or "plasmid"


def _qc_verdict(run_dir: Path, barcode: str) -> str | None:
    """The barcode's QC verdict from the run's qc_summary.tsv, when QC has run."""
    for p in (run_dir / "qc_summary.tsv", run_dir.parent.parent / "qc_summary.tsv"):
        if p.is_file():
            with open(p, encoding="utf-8") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    if row.get("barcode") == barcode:
                        return row.get("verdict") or None
    return None


def genbank_title(run_dir: Path, barcode: str, alias: str,
                  verdict: str | None = None) -> tuple[str, str]:
    """(definition, comment) for the sample's GenBank: its alias, the PlasValidate version,
    the QC verdict (*verdict*, else the run's qc_summary.tsv) and the reference it was
    checked against with the identity."""
    from . import __version__
    from .reference_validation import run_summary
    verdict = verdict or _qc_verdict(Path(run_dir), barcode)
    try:
        ref = run_summary(Path(run_dir), barcode) or {}
    except Exception:                    # the title informs; never lose the export to it
        ref = {}
    parts = [alias or barcode, f"PlasValidate {__version__} consensus"]
    if verdict:
        parts.append(f"QC {verdict}")
    if ref.get("name"):
        parts.append(f"vs {ref['name']}" + (f" {ref['identity']:.2f}%"
                                            if ref.get("identity") is not None else ""))
    comment = (f"Assembled from the reads of {barcode} by PlasValidate {__version__}"
               + (f"; QC verdict {verdict}" if verdict else "")
               + (f"; checked against {ref['name']}" if ref.get("name") else "") + ".")
    return ", ".join(parts) + ".", comment


def titled_genbank(text: str, name: str, definition: str, comment: str) -> str:
    """*text* (a one-record GenBank) with its LOCUS name, DEFINITION and an added COMMENT
    line set; the length, topology and everything else kept. Left as it was when its first
    line isn't a LOCUS line."""
    lines = text.splitlines()
    if not lines:
        return text
    m = _LOCUS.match(lines[0])
    if not m:
        return text
    out = [f"LOCUS       {name:<16} {m.group(1):>11} bp{m.group(2)}"]
    wrapped = lambda head, words: [((head if i == 0 else _CONT) + w)                 # noqa: E731
                                   for i, w in enumerate(textwrap.wrap(words, 67) or ["."])]
    i, n, added = 1, len(lines), False
    while i < n:
        line = lines[i]
        if line.startswith("DEFINITION"):
            out += wrapped("DEFINITION  ", definition)
            i += 1
            while i < n and lines[i].startswith(_CONT):
                i += 1
            continue
        if line.startswith("COMMENT") and not added:
            out.append(line)
            i += 1
            while i < n and lines[i].startswith(_CONT):
                out.append(lines[i])
                i += 1
            out += [_CONT + w for w in textwrap.wrap(comment, 67)]
            added = True
            continue
        if line.startswith("FEATURES") and not added:
            out += wrapped("COMMENT     ", comment)
            added = True
        out.append(line)
        i += 1
    return "\n".join(out) + "\n"


def insert_fasta_named(text: str, barcode: str, stem: str) -> str:
    """An insert FASTA (12b_inserts) with each record's ID, the barcode or ``barcode.set...``,
    named after the sample instead."""
    out = []
    for line in text.splitlines():
        if line.startswith(">"):
            rid, _, rest = line[1:].partition(" ")
            if rid == barcode or rid.startswith(barcode + "."):
                rid = stem + rid[len(barcode):]
            line = f">{rid} {rest}".rstrip()
        out.append(line)
    return "\n".join(out) + "\n"


def export_barcode(run_dir: Path, barcode: str, alias: str, out_dir: Path,
                   *, stem: str | None = None, verdict: str | None = None) -> ExportResult:
    # The barcode is a directory name from the uploaded run, so sanitise it too: a deliverable
    # filename must never be able to escape its output directory (E8).
    stem = stem or sanitize_alias(alias or barcode)
    fasta = _final_fasta(run_dir, barcode)
    if fasta is None:
        return ExportResult(barcode, alias, status="no_assembly")

    seq = _longest_seq(fasta) or ""
    if not seq:
        return ExportResult(barcode, alias, status="no_assembly")

    files: list[str] = []
    final_fasta = out_dir / f"{stem}.final.fasta"
    _write_fasta(final_fasta, stem, seq)
    files.append(final_fasta.name)

    # the same bases with their read-support quality, when the support track is of them
    rsq = support_quality.for_sequence(run_dir, barcode, seq)
    if rsq is not None:
        support_quality.write_fastq(out_dir / f"{stem}.final.fastq", stem, seq, rsq[0])
        files.append(f"{stem}.final.fastq")

    # pLannotate outputs, renamed to EPI2ME-style alias names.
    annotate = run_dir / "11_annotate"
    for src_suffix, dst_name in (
        ("_pLann.gbk", f"{stem}.annotations.gbk"),
        ("_pLann.html", f"{stem}.plasmid_map.html"),
        ("_pLann.csv", f"{stem}.annotations.csv"),
    ):
        src = annotate / f"{barcode}{src_suffix}"
        if src.exists():
            if src_suffix.endswith(".gbk"):
                definition, comment = genbank_title(run_dir, barcode, alias or barcode,
                                                    verdict)
                (out_dir / dst_name).write_text(
                    titled_genbank(src.read_text(encoding="utf-8"),
                                   locus_name(alias, barcode), definition, comment),
                    encoding="utf-8")
            else:
                shutil.copyfile(src, out_dir / dst_name)
            files.append(dst_name)

    # the design it was checked against, and each difference from it
    for src, dst_name in (
        (run_dir / "10a_reference" / f"{barcode}.reference.fasta", f"{stem}.design.fasta"),
        (run_dir / "12_variants" / f"{barcode}.differences.tsv", f"{stem}.differences.tsv"),
    ):
        if src.exists():
            shutil.copyfile(src, out_dir / dst_name)
            files.append(dst_name)

    # the insert between the primers (--primers), its IDs named after the sample as EPI2ME's
    ins_src = run_dir / "12b_inserts" / f"{barcode}.insert.fasta"
    if ins_src.is_file():
        (out_dir / f"{stem}.insert.fasta").write_text(
            insert_fasta_named(ins_src.read_text(encoding="utf-8"), barcode, stem),
            encoding="utf-8")
        files.append(f"{stem}.insert.fasta")

    # the second version of a mixed clone, built from the reads that carry it (1.3.4)
    version = second_version_fasta(run_dir, barcode, stem)
    if version is not None:
        (out_dir / f"{stem}{SECOND_VERSION_SUFFIX}").write_text(version, encoding="utf-8")
        files.append(f"{stem}{SECOND_VERSION_SUFFIX}")

    # what each of those differences does (the validation report's table, in a spreadsheet)
    if f"{stem}.differences.tsv" in files:
        try:
            from .validation_report import consequences_tsv
            table = consequences_tsv(run_dir, barcode)
        except Exception as exc:                # the table informs; never lose the export
            log.warning("%s: consequences table not written: %s", barcode, exc)
            table = None
        if table:
            (out_dir / f"{stem}.consequences.tsv").write_text(table, encoding="utf-8")
            files.append(f"{stem}.consequences.tsv")

    # the report's dot plot as a file, for a report or a lab notebook (EPI2ME writes none)
    dot = write_dotplot(run_dir, barcode, seq, out_dir / f"{stem}.dotplot.svg", alias or stem)
    if dot:
        files.append(dot)

    # how much of the sample was cut at its cut site, when it was given one
    linear = linearisation_path(run_dir, barcode)
    if linear is not None:
        shutil.copyfile(linear, out_dir / f"{stem}.linearisation.tsv")
        files.append(f"{stem}.linearisation.tsv")

    prov = copy_provenance(run_dir, barcode, out_dir, stem)
    if prov:
        files.append(prov)

    return ExportResult(barcode, alias, files=files)


SECOND_VERSION_SUFFIX = ".second_version.fasta"


def second_version_fasta(run_dir: Path, barcode: str, stem: str) -> str | None:
    """The barcode's second version (steps/second_version, in ``16_second``) as a FASTA named
    after the sample, its header's share kept; None when none was delivered."""
    from .steps import second_version
    src = Path(run_dir) / "16_second" / f"{barcode}{second_version.FASTA_SUFFIX}"
    if not src.is_file():
        return None
    head, _, body = src.read_text(encoding="utf-8").partition("\n")
    _, _, words = head[1:].partition(" ")
    return f">{stem}.second_version {words}\n{body}"


def second_version_rows(run_dir: Path, barcode: str) -> dict[str, str] | None:
    """The barcode's row of the second-version summary (its status, sites, reads and share),
    or None when no check flagged a second version."""
    from .steps import second_version
    return second_version.read_summary(
        Path(run_dir) / "16_second" / second_version.SUMMARY_FILENAME).get(barcode)


def linearisation_path(run_dir: Path, barcode: str) -> Path | None:
    """The barcode's linearisation table (13_support), in *run_dir* itself or in
    ``barcodes/<barcode>``; None without a cut site."""
    from .linearisation import SUFFIX
    for path in (Path(run_dir) / "13_support" / f"{barcode}.{SUFFIX}",
                 Path(run_dir) / "barcodes" / barcode / "13_support" / f"{barcode}.{SUFFIX}"):
        if path.is_file():
            return path
    return None


def repeats_path(run_dir: Path, barcode: str) -> Path | None:
    """The tandem arrays repeats.py found for the barcode (13_support), in *run_dir* itself or
    in ``barcodes/<barcode>``, as the report reads them."""
    for path in (Path(run_dir) / "13_support" / f"{barcode}.repeats.tsv",
                 Path(run_dir) / "barcodes" / barcode / "13_support" / f"{barcode}.repeats.tsv"):
        if path.is_file():
            return path
    return None


def write_dotplot(run_dir: Path, barcode: str, seq: str, dest: Path, name: str) -> str | None:
    """Write the sequence's dot plot to *dest* (dotplot.svg) and return its name; None when
    there is nothing to draw (a sequence too short or too repetitive) or it can't be made."""
    try:
        from . import dotplot
        path = repeats_path(run_dir, barcode)
        text = dotplot.svg(dotplot.for_report(seq, dotplot.read_arrays(path) if path else []),
                           name)
        if text is None:
            return None
        Path(dest).write_text(text, encoding="utf-8")
    except Exception as exc:            # it draws; never lose the export to it
        log.warning("%s: dot plot not written: %s", barcode, exc)
        return None
    return Path(dest).name


def provenance_path(run_dir: Path, barcode: str) -> Path | None:
    """The barcode's ``provenance.json``: in *run_dir* itself (a barcode's subtree, as the
    portal keeps it), else in ``barcodes/<barcode>`` (a command-line run folder)."""
    for path in (Path(run_dir) / "provenance.json",
                 Path(run_dir) / "barcodes" / barcode / "provenance.json"):
        if path.is_file():
            return path
    return None


def copy_provenance(run_dir: Path, barcode: str, out_dir: Path, stem: str) -> str | None:
    """Copy the barcode's provenance.json, as it was written, to ``<stem>.provenance.json``
    in *out_dir*; its name, or None when the run wrote none."""
    src = provenance_path(run_dir, barcode)
    if src is None:
        return None
    name = f"{stem}.provenance.json"
    try:
        shutil.copyfile(src, Path(out_dir) / name)
    except OSError as exc:              # it informs; never lose the export to it
        log.warning("%s: provenance not copied: %s", barcode, exc)
        return None
    return name


def run(run_dir: Path, sample_sheet: Path | None, output_dir: Path) -> list[ExportResult]:
    run_dir = Path(run_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if sample_sheet:
        entries = [(e.barcode, e.alias) for e in load_sample_sheet(sample_sheet)]
    else:
        # No sheet: export whatever final FASTAs exist, named by barcode.
        polish = run_dir / "09_polish"
        entries = [
            (p.stem, p.stem)
            for p in sorted(polish.glob("*.fasta"))
        ] if polish.is_dir() else []

    results: list[ExportResult] = []
    versions: list[dict] = []       # second-version summary rows of the samples exported
    used: set[str] = set()          # alias stems already written, to avoid silent overwrites
    for barcode, alias in entries:
        stem = sanitize_alias(alias or barcode)
        if stem in used:
            # Two aliases sanitized to the same stem: writing both would silently overwrite
            # the first. Disambiguate with the (unique) barcode so both deliverables survive.
            uniq = f"{stem}__{barcode}"
            log.warning("export: alias stem %r collides; writing %s as %s.* instead",
                        stem, barcode, uniq)
            stem = uniq
        res = export_barcode(run_dir, barcode, alias, output_dir, stem=stem)
        # Skip samples the run didn't produce (e.g. a full sheet vs a subset run).
        if res.status == "no_assembly" and not _final_fasta(run_dir, barcode):
            continue
        used.add(stem)
        results.append(res)
        row = second_version_rows(run_dir, barcode)
        if row is not None:
            versions.append(row)
    if versions:
        from .steps import second_version
        (output_dir / "support").mkdir(exist_ok=True)
        with open(output_dir / "support" / second_version.SUMMARY_FILENAME, "w",
                  encoding="utf-8") as fh:
            fh.write("\t".join(second_version._COLUMNS) + "\n")
            for row in versions:
                fh.write("\t".join(row.get(c, "") for c in second_version._COLUMNS) + "\n")
    return results

"""Service functions - the operations the routes call, kept out of the view layer.

Registering a run is where the project's core mapping happens: a ``fastq_pass`` +
sample sheet become Run/Sample/Job rows, each barcode optionally tagged with an
originating-lab :class:`models.Client` label (from the sheet's optional ``client``
column, or assigned later), and each sample enqueued as its own pipeline job.
"""

from __future__ import annotations

import csv
import datetime as dt
import io
import json
import logging
import math
import shutil
import time
import re
import uuid
from pathlib import Path

from sqlalchemy import or_, select
from sqlalchemy.exc import IntegrityError
from sqlalchemy.orm import Session, selectinload

from validation_engine.fastq import is_reads

from . import audit, configs as configs_mod, jobs, models, portal_settings, usage
from . import references as references_mod
from .config import (ANON_INPUT_RETENTION_HOURS, ANON_OWNER_EMAIL, ANON_RETENTION_DAYS,  # noqa: F401
                     INPUT_RETENTION_HOURS, RETENTION_DAYS, redact_url, settings)
# (the retention constants are the environment's defaults; portal_settings.current() is what
# is in force)

log = logging.getLogger("plasvalidate")

# Canonical sample-sheet columns (order preserved in generated/example sheets).
SHEET_COLUMNS = ["barcode", "alias", "approx_size", "client", "config", "reference", "type"]
# A sample sheet's reference cell: blank (or one of these) for the closest of the run's
# designs, one of _NO_REFERENCE for none, otherwise the name of the design.
_CLOSEST_REFERENCE = {"", "closest", "auto", "best", "closest match"}
_NO_REFERENCE = {"none", "no", "-", "n/a", "na"}

# Stage dir -> friendly label, for the "currently doing" hint on running jobs.
STAGE_LABELS = [
    ("01_concat", "Concatenating"), ("03_trim", "Read QC"), ("04_predict", "Sizing"),
    ("05_subsample", "Subsampling"), ("06_assemble", "Assembling"),
    ("07_deconcat", "De-concatenating"), ("08_reconcile", "Reconciling"),
    ("09_polish", "Polishing"), ("10_reorient", "Reorienting"),
    ("11_annotate", "Annotating"), ("12_variants", "Variants"),
]


def current_stage(subtree_path: str | None) -> str:
    """Infer the furthest stage a running job has reached from its scratch subtree."""
    if not subtree_path:
        return "starting"
    out = Path(subtree_path)
    label = "starting"
    for d, lab in STAGE_LABELS:
        p = out / d
        if p.is_dir() and any(p.iterdir()):
            label = lab
    return label


def get_or_create_client(db: Session, name: str) -> models.Client:
    name = name.strip()
    client = db.scalar(select(models.Client).where(models.Client.name == name))
    if client is not None:
        return client
    # Client.name is globally unique (models.Client), so a concurrent request can insert
    # the same name between our SELECT and our flush. Do the insert in a savepoint: if we
    # lose that race the flush raises IntegrityError, we roll back just the savepoint (the
    # caller's outer transaction - e.g. the run being registered - stays intact) and
    # re-select the row the winner created.
    try:
        with db.begin_nested():
            client = models.Client(name=name)
            db.add(client)
            db.flush()
        return client
    except IntegrityError:
        return db.scalar(select(models.Client).where(models.Client.name == name))


def _resolve_fastq_pass(raw_path: Path) -> Path:
    """Accept a fastq_pass dir directly, or a run folder that contains one."""
    if raw_path.is_dir() and any(
        d.is_dir() and d.name.startswith("barcode") for d in raw_path.iterdir()
    ):
        return raw_path
    cand = raw_path / "fastq_pass"
    return cand if cand.is_dir() else raw_path


def _present_barcodes(fastq_pass: Path) -> set[str]:
    # Use the engine's suffix sets (.fastq/.fq/.fastq.gz/.fq.gz, and .bam) so this gate stays
    # in sync with the upload filter and the engine reader. A bare glob("*.fastq*") misses
    # .fq/.fq.gz entirely, which silently dropped those barcodes at registration.
    return {
        d.name for d in fastq_pass.iterdir()
        if d.is_dir() and d.name.startswith("barcode")
        and any(f.is_file() and is_reads(f) for f in d.iterdir())
    }


# approx_size cells that mean "no size, predict it from the reads"
_NO_SIZE = {"", "predict", "auto", "-", "na", "n/a", "none"}

# The expected (approx) plasmid sizes the portal takes, wherever one is entered: the sample
# sheet, the run page (one sample, or many at once), the tandem-repeat re-run and a
# configuration's default. The engine ignores reads shorter than 500 bp (min_size), and a
# BAC is a few hundred kb; a size outside this range is a typo. Nothing bounded it, so a
# negative or astronomical size was stored and handed to the pipeline.
APPROX_SIZE_MIN = 500
APPROX_SIZE_MAX = 500_000
APPROX_SIZE_RANGE = f"between {APPROX_SIZE_MIN:,} and {APPROX_SIZE_MAX:,} bp"


def check_approx_size(size: int, what: str = "The expected size") -> int:
    """*size* when it is within APPROX_SIZE_MIN..APPROX_SIZE_MAX, else a ValueError that
    says the range."""
    if not APPROX_SIZE_MIN <= size <= APPROX_SIZE_MAX:
        raise ValueError(f"{what} must be {APPROX_SIZE_RANGE}, not {size:,} (leave it blank "
                         "to predict the size from the reads).")
    return size


def parse_approx_size(raw: str, what: str = "The expected size") -> int | None:
    """An expected size typed on the run page: None when blank (the engine predicts it),
    else a whole number of bp in range ('3,000' and '3000.0' are 3000), or a ValueError
    saying what is wrong. int(float('inf')) used to be a 500, and '-5' was stored."""
    text = (raw or "").strip().replace(",", "").replace(" ", "")
    if not text:
        return None
    try:
        value = float(text)
    except ValueError:
        value = math.nan
    if not math.isfinite(value) or value != int(value):
        raise ValueError(f"{what} must be a whole number of bp, {APPROX_SIZE_RANGE}, not "
                         f"'{raw.strip()[:40]}' (leave it blank to predict the size from the reads).")
    return check_approx_size(int(value), what)


def _sheet_size(barcode: str, raw: str) -> int | None:
    """An approx_size cell as a whole number of bp, read the way the engine reads it ('3,000'
    and '3000.0' are 3000), or None for a blank or a 'predict' placeholder. Anything else is
    refused with the barcode and value named: 'inf' used to raise OverflowError (a 500), and
    a size the operator typed but the portal quietly dropped would silently change what the
    size checks test against. 0 is no size, as it always was (a 0 size was stored and the
    pipeline predicted the size); any other size must be in the portal's range."""
    from validation_engine.samplesheet import _parse_approx
    if raw.strip().lower() in _NO_SIZE:
        return None
    size = _parse_approx(raw)
    if size is None:
        raise ValueError(f"sample sheet: approx_size '{raw}' for {barcode} isn't a whole number "
                         "of base pairs (leave it blank to predict the size from the reads)")
    if size == 0:
        return None
    if not APPROX_SIZE_MIN <= size <= APPROX_SIZE_MAX:
        raise ValueError(f"sample sheet: approx_size '{raw}' for {barcode} must be "
                         f"{APPROX_SIZE_RANGE} (leave it blank to predict the size from the reads)")
    return size


def _sheet_cut_site(barcode: str, raw: str) -> str:
    """A cut_site cell as the engine takes it (an enzyme's name or 5-30 bases), or "" for a
    blank; anything else is refused with the barcode named, before the run is made."""
    from validation_engine.linearisation import check_cut_site
    try:
        return check_cut_site(raw)
    except ValueError as exc:
        raise ValueError(f"sample sheet: {barcode}'s {exc}") from None


def _read_sheet(path: Path, barcodes=None) -> dict[str, dict]:
    """Read barcode -> {alias, approx_size, client, config, reference, role, cut_site} from a
    sample sheet CSV.

    Tolerant of column naming/casing; ``client`` and ``config`` are optional
    (originating-lab grouping label / per-sample pipeline configuration by name).

    The text, delimiter and barcode matching are the engine's (the live report reads the same
    sheet with it): UTF-8 with or without a BOM, else cp1252; comma, semicolon or tab; and
    with *barcodes* (the run's folder names) a sheet barcode is keyed by the folder it names,
    whatever its case or zero-padding ('barcode1' is barcode01). A barcode on two rows is
    refused (ValueError): the last row used to win silently, and the live reports went blank.
    """
    from validation_engine.samplesheet import _read_text
    if not path or not Path(path).exists():
        return {}
    text = _read_text(Path(path))
    if "\x00" in text:
        # Python 3.10's csv refuses a NUL byte; 3.11 and later read it into the cell
        raise ValueError("sample sheet: it couldn't be read as a CSV file (line contains NUL)")
    try:
        return _sheet_rows(text, barcodes)
    except csv.Error as exc:
        # a cell over the csv module's field limit: csv.Error is not a ValueError, so the
        # upload routes let it through as a 500
        raise ValueError(f"sample sheet: it couldn't be read as a CSV file ({exc})") from exc


def _sheet_rows(text: str, barcodes=None) -> dict[str, dict]:
    """_read_sheet's rows from the sheet's text (which see)."""
    from validation_engine.samplesheet import _delimiter, barcode_key, parse_role
    rows: dict[str, dict] = {}
    folder_for = {barcode_key(b): b for b in (barcodes or ())}
    seen: dict[str, list[str]] = {}
    reader = csv.DictReader(io.StringIO(text, newline=None), delimiter=_delimiter(text))
    lower = {(c or "").strip().lower(): c for c in (reader.fieldnames or [])}
    bc_col = lower.get("barcode")
    al_col = lower.get("alias")
    sz_col = lower.get("approx_size") or lower.get("approx size")
    cl_col = lower.get("client")
    cfg_col = lower.get("config") or lower.get("configuration")
    ref_col = lower.get("reference") or lower.get("design") or lower.get("ref")
    type_col = lower.get("type") or lower.get("role")
    cut_col = lower.get("cut_site")
    if not bc_col:
        return rows
    for r in reader:
        bc = (r.get(bc_col) or "").strip()
        if not bc:
            continue
        # A short CSV row makes DictReader fill missing cells with None, so
        # r.get(sz_col, "") returns None (the key exists) and None.strip() crashed.
        sz_raw = (r.get(sz_col) or "").strip() if sz_col else ""
        size = _sheet_size(bc, sz_raw)
        seen.setdefault(barcode_key(bc), []).append(bc)
        alias = (r.get(al_col) or bc).strip() if al_col else bc
        bc = folder_for.get(barcode_key(bc), bc)
        rows[bc] = {
            "alias": alias,
            "approx_size": size,
            "client": (r.get(cl_col) or "").strip() if cl_col else "",
            "config": (r.get(cfg_col) or "").strip() if cfg_col else "",
            "reference": (r.get(ref_col) or "").strip() if ref_col else "",
            "role": parse_role((r.get(type_col) or "") if type_col else ""),
            "cut_site": _sheet_cut_site(bc, r.get(cut_col) or "") if cut_col else "",
        }
    dupes = {k: v for k, v in seen.items() if len(v) > 1}
    if dupes:
        listed = "; ".join(f"{k} ({', '.join(v)})" for k, v in dupes.items())
        raise ValueError(f"sample sheet: a barcode is listed on more than one row: {listed}")
    return rows


def _generate_sheet(fastq_pass: Path, barcodes: list[str], dest: Path) -> Path:
    """Write a minimal sample sheet (one row per barcode, alias = barcode) so a run
    registered without one still has a downloadable/editable sheet. Returns *dest*."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(SHEET_COLUMNS)
        for bc in barcodes:
            w.writerow([bc, bc, "", "", "", ""])
    return dest


def reference_cell(sample: models.Sample) -> str:
    """A sample's reference choice as a sample sheet writes it (see _CLOSEST_REFERENCE)."""
    if sample.reference_mode == models.REF_NONE:
        return "none"
    if sample.reference_mode == models.REF_CHOSEN and sample.reference is not None:
        return sample.reference.name
    return ""


def apply_reference_cell(sample: models.Sample, cell: str,
                         rs: "models.ReferenceSet | None") -> bool:
    """Set *sample*'s reference choice from a sample sheet cell. False when the cell names
    a design *rs* doesn't hold: the sample is then checked against the closest, and the
    configure screen says so."""
    value = (cell or "").strip()
    low = value.lower()
    sample.reference_id = None
    if low in _NO_REFERENCE:
        sample.reference_mode = models.REF_NONE
        return True
    sample.reference_mode = models.REF_CLOSEST
    if low in _CLOSEST_REFERENCE:
        return True
    ref = references_mod.find_record(rs, value)
    if ref is None:
        return False
    sample.reference_mode, sample.reference_id = models.REF_CHOSEN, ref.id
    return True


def sheet_reference_problems(run: models.Run) -> list[str]:
    """The sample sheet's reference cells that name no design in the run's references,
    as sentences for the configure screen (those samples are checked against the closest)."""
    if not run.sample_sheet_path or run.ref_set is None:
        return []
    try:
        rows = _read_sheet(Path(run.sample_sheet_path), {s.barcode for s in run.samples})
    except (OSError, ValueError):
        return []
    problems = []
    for s in sorted(run.samples, key=lambda x: x.barcode):
        cell = (rows.get(s.barcode) or {}).get("reference", "")
        low = cell.lower()
        if (cell and low not in _CLOSEST_REFERENCE and low not in _NO_REFERENCE
                and references_mod.find_record(run.ref_set, cell) is None):
            problems.append(f"{s.barcode} names the reference '{cell}', which isn't in "
                            f"{run.ref_set.name}; it is checked against the closest design")
    return problems


def sheet_column_notes(run: models.Run) -> list[str]:
    """What the configure screen says about an EPI2ME sheet's columns the portal doesn't
    use: its design columns name files on another computer (the portal never reads a path
    from a sheet), and two more aren't read at all (cut_site is, since 1.3.4). Nothing for a
    sheet without them."""
    from validation_engine.samplesheet import (DESIGN_COLUMNS, HOST_COLUMN, UNUSED_COLUMNS,
                                               _delimiter, _read_text)
    if not run.sample_sheet_path or not Path(run.sample_sheet_path).is_file():
        return []
    try:
        text = _read_text(Path(run.sample_sheet_path))
        reader = csv.DictReader(io.StringIO(text, newline=None), delimiter=_delimiter(text))
        # the command line reads host_reference (1.3.2); the portal doesn't
        filled = dict.fromkeys(DESIGN_COLUMNS + (HOST_COLUMN,) + UNUSED_COLUMNS, 0)
        for row in reader:
            norm = {(k or "").strip().lower(): v for k, v in row.items()}
            for col in filled:
                if (norm.get(col) or "").strip():
                    filled[col] += 1
    except (OSError, ValueError, csv.Error):
        return []
    notes = [f"The sample sheet's {col} column names files on another computer, which this "
             f"site can't open, so it isn't used ({n} sample{'s' if n != 1 else ''}). Add the "
             "designs to the run on this page: each sample is checked against the closest, or "
             "the one its reference column names"
             for col in DESIGN_COLUMNS if (n := filled[col])]
    unused = [col for col in ("host_reference", "regions_bedfile") if filled[col]]
    if unused:
        cols = (unused[0] if len(unused) == 1 else
                ", ".join(unused[:-1]) + " and " + unused[-1])
        notes.append(f"The sample sheet's {cols} column{'s are' if len(unused) > 1 else ' is'} "
                     "not used by PlasValidate")
    return notes


def samplesheet_csv(run: models.Run) -> str:
    """Serialise a run's current samples (barcode, alias, approx_size, client, config,
    reference, type, and cut_site when a sample has one) to CSV text - reflects any inline
    edits, ready to re-upload."""
    buf = io.StringIO()
    w = csv.writer(buf)
    cuts = any(s.cut_site for s in run.samples)
    w.writerow(SHEET_COLUMNS + (["cut_site"] if cuts else []))
    for s in sorted(run.samples, key=lambda x: x.barcode):
        w.writerow([
            s.barcode, s.alias or s.barcode,
            s.approx_size if s.approx_size else "",
            s.client.name if s.client else "",
            configs_mod.config_name_for_sample(s),
            reference_cell(s) if run.ref_set_id else "",
            s.role or "test_sample",
        ] + ([s.cut_site or ""] if cuts else []))
    return buf.getvalue()


def example_samplesheet_csv() -> str:
    """A documented example sample sheet operators can download and fill in."""
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(SHEET_COLUMNS)
    w.writerow(["barcode01", "pUC19-insertA", "2686", "Acme Bio", "", "pUC19-insertA",
                "test_sample"])
    w.writerow(["barcode02", "pET28-GFP", "5369", "Acme Bio", "High coverage", "", "test_sample"])
    w.writerow(["barcode03", "unknown-clone", "", "", "", "none", "test_sample"])
    w.writerow(["barcode04", "water", "", "", "", "none", "negative_control"])
    return buf.getvalue()


from validation_engine.reference_validation import SUMMARY_COLUMNS as REFERENCE_SUMMARY_COLUMNS  # noqa: E402


def _sheet_safe(value) -> str:
    """A cell a spreadsheet won't run as a formula: an alias or a design name is text the
    owner typed, and the file can be opened by whoever has the run's share link."""
    text = "" if value is None else str(value)
    return "'" + text if text.startswith(("=", "+", "-", "@")) else text


# How a sample compares with its reference, for the run page's tally (worded the same in
# app._ref_tally_text, console.js and run_share.html): the class, then its words.
REFERENCE_CLASSES = (
    ("identical", "identical", "identical"),
    ("identical_qc", "identical but with a QC warning or failure",
     "identical but with a QC warning or failure"),
    ("insert", "matches over its insert", "match over their insert"),
    ("run_length", "matches apart from a run length the reads can't settle",
     "match apart from a run length the reads can't settle"),
    ("read_errors", "differs only where reads often go wrong",
     "differ only where reads often go wrong"),
    ("differs", "differs", "differ"),
    ("no_match", "matches no reference", "match no reference"),
    ("other", "not compared", "not compared"),
    ("waiting", "to come", "to come"),
)


def reference_class(rr: dict | None, job: "models.Job | None") -> str:
    """One sample's place in the tally. Identical needs the sample's own QC too (a clone that
    matches its design but carries a second plasmid is not ready); an insert that matches is
    a match over the insert, not "not compared"; differences that all sit where nanopore
    reads go wrong are set apart from real ones."""
    if rr is None:
        done = job is not None and job.status in (models.JOB_DONE, models.JOB_ERROR)
        return "other" if done else "waiting"
    status = rr.get("status")
    if status == "no_alignment":
        return "no_match"
    if not rr.get("aligned"):
        return "other"
    if rr.get("intended"):
        return "differs"                   # named for another design than the one it matches
    n = rr.get("n_differences") or 0
    if n:
        if (rr.get("unresolved_runs") or 0) >= n:
            return "run_length"            # only long runs' lengths the reads don't settle
        return ("read_errors" if (rr.get("likely_artifacts") or 0) >= n else "differs")
    if status == "region":
        return "insert"
    if rr.get("verdict") != "PASS":
        return "differs"                   # covers only part of it: not the whole reference
    return "identical" if (job is not None and job.verdict == "PASS") else "identical_qc"


def _result_of(job: "models.Job | None") -> dict | None:
    if job is None or not job.reference_result:
        return None
    try:
        return json.loads(job.reference_result)
    except ValueError:
        return None


def reference_tally(run: models.Run) -> dict:
    """How the run's samples compare with their references, for the line above the run
    table: a count per REFERENCE_CLASSES class (samples set to no reference left out)."""
    out = {key: 0 for key, _one, _many in REFERENCE_CLASSES}
    for s in run.samples:
        if s.reference_mode == models.REF_NONE:
            continue
        out[reference_class(_result_of(s.job), s.job)] += 1
    return out


def reference_summary_csv(run: models.Run) -> str:
    """Every sample's check against its design, one row each: the batch summary (which
    design, the identity, how many differences of which kind, the design's length against
    the plasmid's, the reference check and the QC verdict)."""
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(REFERENCE_SUMMARY_COLUMNS)
    from validation_engine.reference_validation import summary_chosen, summary_row
    for s in sorted(run.samples, key=lambda x: x.barcode):
        rr = {}
        if s.job and s.job.reference_result:
            try:
                rr = json.loads(s.job.reference_result)
            except ValueError:
                rr = {}
        chosen = (summary_chosen(rr) if rr
                  else {models.REF_NONE: "none"}.get(s.reference_mode, ""))
        w.writerow(summary_row(
            s.barcode, s.alias or s.barcode, rr, chosen=chosen,
            length_range=(s.job.length_range if s.job else "") or "",
            qc_verdict=(s.job.verdict if s.job else "") or "", cell=_sheet_safe))
    return buf.getvalue()


def register_run(
    db: Session,
    *,
    name: str,
    raw_path: str,
    sample_sheet: str | None,
    owner: models.User,
    ref_set: "models.ReferenceSet | None" = None,
    sheet_labels: bool = True,
) -> tuple[models.Run, int]:
    """Create a Run, its Sample+Job rows, enqueue each job. Returns (run, n_enqueued).

    Barcodes present on disk are cross-referenced with the sample sheet: if a sheet
    is given we process only its listed barcodes (dropping junk/unused kit barcodes);
    otherwise every present barcode is processed. A sheet ``client`` column
    auto-tags each sample with the named originating-lab label. With *ref_set*, the
    samples are checked against its designs: the closest, or the one a sheet's
    ``reference`` column names. Without *sheet_labels* (a no-login run) the sheet's client
    and config columns are ignored: client names are shared across the install, and a
    no-login run has no configurations of its own.
    """
    fastq_pass = _resolve_fastq_pass(Path(raw_path))
    if not fastq_pass.is_dir():
        raise FileNotFoundError(f"not a directory: {raw_path}")
    present = _present_barcodes(fastq_pass)
    if not present:
        raise ValueError(f"no barcodeNN folders with FASTQ found under {fastq_pass}")

    sheet = _read_sheet(Path(sample_sheet), present) if sample_sheet else {}
    barcodes = sorted(present & set(sheet)) if sheet else sorted(present)
    if not barcodes:
        raise ValueError("none of the present barcodes match the sample sheet")

    run = models.Run(
        name=name or fastq_pass.parent.name or "run",
        owner_id=owner.id,
        raw_path=str(fastq_pass),
        sample_sheet_path=str(sample_sheet) if sample_sheet else None,
        status="registered",
        ref_set_id=ref_set.id if ref_set is not None else None,
    )
    db.add(run)
    db.flush()

    # Create the rows but DON'T run yet - the operator configures (client, approx
    # size) and then runs selected/all from the run page. Registration therefore
    # needs no broker; only running does.
    n = 0
    for bc in barcodes:
        sample = models.Sample(run_id=run.id, barcode=bc)
        _apply_sheet_row(db, sample, sheet.get(bc, {}), owner.id, ref_set, labels=sheet_labels)
        db.add(sample)
        db.flush()
        db.add(models.Job(sample_id=sample.id, status=models.JOB_PENDING))
        n += 1

    # No sheet supplied → synthesise one (alias = barcode) so the run still has a
    # downloadable, editable sheet. Stored under a stable per-run path.
    if not sample_sheet:
        gen = _generate_sheet(
            fastq_pass, barcodes,
            settings.user_samplesheets_dir(owner.id) / f"{run.token}.csv")
        run.sample_sheet_path = str(gen)

    db.commit()
    return run, n


def _apply_sheet_row(db: Session, sample: models.Sample, meta: dict, owner_id: int,
                     ref_set: "models.ReferenceSet | None", *, labels: bool = True) -> None:
    """A sample takes its sheet row: alias, expected size, whether it is a blank well (its
    type cell), client and configuration (with *labels*), and the design its reference cell
    names."""
    sample.alias = meta.get("alias") or sample.barcode
    sample.approx_size = meta.get("approx_size")
    sample.role = meta.get("role") or ""
    sample.cut_site = meta.get("cut_site") or ""
    client = get_or_create_client(db, meta["client"]) if labels and meta.get("client") else None
    cfg = (configs_mod.get_by_name(db, meta["config"], owner_id)
           if labels and meta.get("config") else None)
    sample.client_id = client.id if client else None
    sample.configuration_id = cfg.id if (cfg and not cfg.is_default) else None
    if ref_set is not None:
        apply_reference_cell(sample, meta.get("reference", ""), ref_set)


def apply_sheet(db: Session, run: models.Run, sheet_path: Path) -> list[str]:
    """A new sample sheet for a draft run, applied as if the run had been registered with it:
    the barcodes it lists that have reads become the samples (one left out at registration
    comes back; one it doesn't list goes), and each takes its row. Raises ValueError with
    nothing changed when the sheet can't be read or lists none of the run's barcodes. Returns
    a note for each listed barcode with no reads."""
    fastq_pass = _resolve_fastq_pass(Path(run.raw_path))
    present = _present_barcodes(fastq_pass) if fastq_pass.is_dir() else set()
    rows = _read_sheet(sheet_path, present)
    if not rows:
        raise ValueError("sample sheet: no rows with a barcode were found (it needs a barcode "
                         "column)")
    keep = present & set(rows)
    if not keep:
        raise ValueError("none of this run's barcodes are in the sample sheet")
    labels = not is_anonymous_run(run)
    by_bc = {s.barcode: s for s in run.samples}
    for bc, sample in by_bc.items():
        if bc not in keep:
            db.delete(sample)
    for bc in sorted(keep):
        sample = by_bc.get(bc)
        new = sample is None
        if new:
            sample = models.Sample(run_id=run.id, barcode=bc)
        _apply_sheet_row(db, sample, rows[bc], run.owner_id, run.ref_set, labels=labels)
        if new:
            db.add(sample)
            db.flush()
            db.add(models.Job(sample_id=sample.id, status=models.JOB_PENDING))
    run.sample_sheet_path = str(sheet_path)
    db.commit()
    return [f"{bc} is in the sample sheet but has no reads in this run"
            for bc in sorted(set(rows) - present)]


def _reset_results(job: models.Job) -> None:
    """Wipe a job's outcome back to a clean pre-run state."""
    job.verdict = job.length = job.circular = job.agreement = None
    job.verdict_reason = None
    job.refine_subs = job.refine_inserted_bp = job.refine_deleted_bp = None
    job.reference_result = job.length_range = None
    job.linearisation = None
    job.annotate_key = None             # its cache entries stay: a re-run is likely to use them
    job.error = None
    job.started_at = job.finished_at = None
    job.deliverables_path = job.subtree_path = None
    job.worker = None


def _select_samples(db: Session, run_id: int, sample_ids: list[int] | None):
    q = select(models.Sample).where(models.Sample.run_id == run_id)
    if sample_ids:
        q = q.where(models.Sample.id.in_(sample_ids))
    return db.scalars(q).all()


def _launch(db: Session, run_id: int, samples, *, force: bool, low_priority: bool = False) -> int:
    """Queue the given samples.

    ``force`` (requeue) resets results and re-runs any non-running job; otherwise
    (run) only not-yet-run/errored jobs are queued.

    The RQ job id is PRECOMPUTED and persisted in the same commit as ``status='queued'``,
    BEFORE the job is enqueued. So when a worker pops it the DB row already shows
    ``queued`` + the matching ``rq_id`` -- there is no window where a worker sees a job
    whose state (or rq_id) is not yet committed, which is what earlier two-phase-commit
    versions had to guard against.
    """
    if not jobs.queue_available():
        raise ValueError(
            f"job queue (Redis) is not reachable at {redact_url(settings.redis_url)} - "
            "start redis-server (or set REDIS_URL)"
        )
    queued = []
    for s in samples:
        job = s.job
        if job is None:
            job = models.Job(sample_id=s.id)
            db.add(job)
            db.flush()
        if force:
            if job.status == models.JOB_RUNNING:
                continue  # don't disturb an in-flight job
            if job.rq_id:
                jobs.cancel_job(job.rq_id)
            _reset_results(job)
        elif job.status not in (models.JOB_PENDING, models.JOB_ERROR):
            continue
        job.status = models.JOB_QUEUED
        job.error = None
        job.rq_id = uuid.uuid4().hex     # precomputed; committed WITH the status below
        job.queued_at = dt.datetime.now(dt.timezone.utc)   # for the watchdog's grace window
        queued.append((s.id, job))

    if queued:
        # it will finish again: tell whoever asked again, and remind again (mail.py). An UPDATE,
        # as mail.py marks them with one (the session's copy may not have seen the mark).
        from sqlalchemy import update
        db.execute(update(models.Run).where(models.Run.id == run_id)
                   .values(notified_done_at=None, reminded_at=None)
                   .execution_options(synchronize_session=False))
        run = db.get(models.Run, run_id)
        run.status = "running"
        _forget_crosscheck(run)      # the run's labels come back when every sample has finished
    db.commit()                      # status + rq_id + queued_at all visible before enqueue
    for i, (sid, job) in enumerate(queued):
        try:
            jobs.enqueue_sample(sid, job_id=job.rq_id, low_priority=low_priority)
        except Exception:
            # Broker down / enqueue failed mid-launch: roll THIS and every remaining
            # not-yet-enqueued job back to PENDING so they don't hang QUEUED forever
            # (the watchdog would otherwise have to reconcile them later).
            for _sid, j in queued[i:]:
                j.status = models.JOB_PENDING
                j.rq_id = None
            db.commit()
            raise
    return len(queued)


def _forget_crosscheck(run: "models.Run | None") -> None:
    """Drop the run-level labels (second-plasmid sources, same plasmid): they describe the
    run as it last finished, and a sample is about to change or has gone."""
    for s in (run.samples if run is not None else []):
        s.crosscheck = None


def _recount_if_finished(db: Session, run_id: int) -> None:
    """After samples were removed or a running one was killed, no job will finish to bring
    the labels back: queue them now if every remaining sample has finished."""
    run = db.get(models.Run, run_id)
    if run is None or not run.crosscheck or not run.samples:
        return
    if all(s.job is not None and s.job.status in (models.JOB_DONE, models.JOB_ERROR)
           for s in run.samples):
        try:
            jobs.enqueue_crosscheck(run_id)
        except Exception:
            log.warning("could not queue the run-level labels for run %s", run_id,
                        exc_info=True)


def run_samples(db: Session, run_id: int, sample_ids: list[int] | None = None,
                *, low_priority: bool = False) -> int:
    """Queue not-yet-run / errored samples (safe to re-click). None = all in the run.
    ``low_priority`` routes to the sample lane (anonymous demo runs)."""
    return _launch(db, run_id, _select_samples(db, run_id, sample_ids),
                   force=False, low_priority=low_priority)


def requeue_samples(db: Session, run_id: int, sample_ids: list[int], *, archive: bool = False) -> int:
    """Force re-run the SELECTED samples. Running jobs are left alone; everything else is
    reset and re-queued. (Archiving is retired - the archive feature was removed once raw
    input stopped being retained, so ``archive`` is a no-op left for signature stability.)"""
    if not sample_ids:
        return 0
    run = db.get(models.Run, run_id)
    if run is None:
        raise ValueError("run not found")
    if run.is_archived:
        raise ValueError("this run is archived (read-only) - it can't be re-run")
    if archive and _has_results(run):
        archive_run(db, run)
    return _launch(db, run_id, _select_samples(db, run_id, sample_ids), force=True)


def _has_results(run: models.Run) -> bool:
    """True if any sample has a finished job worth preserving before a requeue."""
    return any(s.job and s.job.status == models.JOB_DONE for s in run.samples)


def _deliverables_src(owner_id: int, run_id: int, barcode: str) -> Path:
    return settings.user_deliverables_dir(owner_id) / f"run{run_id}" / barcode


def archive_run(db: Session, run: models.Run) -> models.Run:
    """Snapshot a live run into a frozen, read-only copy: its samples, their job
    outcomes, and a COPY of each sample's deliverables (to the archive run's own dir, so
    the live run is free to overwrite its originals on re-run). Returns the archive run.
    """
    archive = models.Run(
        token=models._short_token(),
        name=run.name,
        owner_id=run.owner_id,
        lab_id=run.lab_id,
        raw_path=run.raw_path,
        sample_sheet_path=run.sample_sheet_path,
        status="archived",
        is_archived=True,
        archived_of=run.id,
        archived_at=dt.datetime.now(dt.timezone.utc),
        crosscheck=run.crosscheck,
        keep_results_days=run.keep_results_days, keep_reads_hours=run.keep_reads_hours,
        reads_deleted_at=run.reads_deleted_at,
    )
    db.add(archive)
    db.flush()

    for s in run.samples:
        a_s = models.Sample(
            run_id=archive.id, barcode=s.barcode, alias=s.alias,
            client_id=s.client_id, approx_size=s.approx_size,
            configuration_id=s.configuration_id, crosscheck=s.crosscheck,
        )
        db.add(a_s)
        db.flush()
        j = s.job
        if j is None:
            continue
        a_j = models.Job(
            sample_id=a_s.id, status=j.status, verdict=j.verdict, length=j.length,
            circular=j.circular, agreement=j.agreement, stage=j.stage, worker=j.worker,
            error=j.error, started_at=j.started_at, finished_at=j.finished_at,
            annotate_key=j.annotate_key,
        )
        src = _deliverables_src(run.owner_id, run.id, s.barcode)
        if src.is_dir():
            dst = _deliverables_src(run.owner_id, archive.id, s.barcode)
            try:
                shutil.copytree(src, dst, dirs_exist_ok=True)
                a_j.deliverables_path = str(dst)
            except OSError:
                a_j.deliverables_path = str(src)   # fall back to sharing the originals
        db.add(a_j)

    db.commit()
    return archive


def set_sample_alias(db: Session, sample_id: int, alias: str) -> models.Sample:
    """Rename a sample (label only). Blank is ignored - a sample always keeps a name."""
    s = db.get(models.Sample, sample_id)
    if s is None:
        raise ValueError("sample not found")
    alias = (alias or "").strip()
    if alias:
        s.alias = alias
    db.commit()
    return s


def set_sample_approx(db: Session, sample_id: int, approx_size: int | None) -> models.Sample:
    """Set/clear a single sample's expected size (blank → engine predicts it). A size
    outside APPROX_SIZE_MIN..APPROX_SIZE_MAX is a ValueError."""
    if approx_size is not None:
        check_approx_size(approx_size)
    s = db.get(models.Sample, sample_id)
    if s is None:
        raise ValueError("sample not found")
    s.approx_size = approx_size
    db.commit()
    return s


def force_kill_sample(db: Session, sample_id: int) -> str:
    """Force-stop ONE sample's pipeline run (per barcode). A RUNNING job has its Flye/
    Medaka process tree terminated (via the RQ work-horse) and becomes ``error`` (keeping
    its start time); a QUEUED job is cancelled and reset to ``pending``. Returns the
    outcome: ``killed`` | ``cancelled`` | ``noop``."""
    s = db.get(models.Sample, sample_id)
    if s is None:
        raise ValueError("sample not found")
    if s.run.is_archived:
        raise ValueError("this run is archived (read-only)")
    job = s.job
    if job is None:
        return "noop"
    if job.status == models.JOB_RUNNING:
        jobs._stop_rq_job(job.rq_id)
        job.status = models.JOB_ERROR
        job.error = "force-killed by operator"
        job.finished_at = dt.datetime.now(dt.timezone.utc)
        job.rq_id = None
        db.commit()
        usage.record_sample(db, s, job)
        # a killed job never reaches the worker's after-sample step: if it was the last one
        # running, the run-level labels are due now
        _recount_if_finished(db, s.run_id)
        return "killed"
    if job.status == models.JOB_QUEUED:
        jobs.cancel_job(job.rq_id)
        _reset_results(job)
        job.status = models.JOB_PENDING
        job.rq_id = None
        db.commit()
        return "cancelled"
    return "noop"


def _remove_output_dirs(owner_id: "int | None", run_id: int, barcode: str | None = None) -> None:
    """Best-effort delete of a run's (or one barcode's) scratch + deliverable dirs.

    Deliverables live under the OWNER's per-user tree; scratch is the global tmpfs root.
    Paths are built from our own roots + integer run id + barcode, so there's no traversal
    risk."""
    bases = [settings.scratch_dir]
    if owner_id is not None:
        bases.append(settings.user_deliverables_dir(owner_id))
    for base in bases:
        target = base / f"run{run_id}"
        if barcode:
            target = target / barcode
        try:
            if target.exists():
                shutil.rmtree(target, ignore_errors=True)
        except Exception:
            pass


def _upload_session_root(raw_path: str, owner_id: "int | None") -> Path | None:
    """The ``session-<token>`` dir under the owner's per-user uploads dir that a run's
    ``raw_path`` lives in, or None if the path is a server-side location registered in
    place (which we must never delete - it isn't ours)."""
    raw = (raw_path or "").strip()
    if not raw or owner_id is None:
        return None
    up = settings.user_uploads_dir(owner_id).resolve()
    try:
        rawr = Path(raw).resolve()
    except OSError:
        return None
    if rawr != up and up not in rawr.parents:
        return None                      # not under this user's uploads dir → not ours
    node = rawr
    while node.parent != up and node.parent != node:
        node = node.parent
    return node if (node.parent == up and node != up) else None


def _maybe_remove_uploads(db: Session, run: models.Run) -> None:
    """Delete a run's uploaded raw reads once NO run still references them.

    Only ever removes a ``session-*`` dir under the owner's per-user uploads dir - never a
    server path registered in place. Archives share their parent's ``raw_path``, so we skip
    while any OTHER run row still points at the same uploads (the last one out wins)."""
    root = _upload_session_root(run.raw_path, run.owner_id)
    if root is None:
        return
    still_used = db.scalars(
        select(models.Run.id)
        .where(models.Run.raw_path == run.raw_path, models.Run.id != run.id)
    ).first()
    if still_used is not None:
        return
    shutil.rmtree(root, ignore_errors=True)


def _tree_mtime(root: Path) -> float:
    """Newest mtime anywhere under *root* (so an upload still writing deep in the tree
    isn't mistaken for idle)."""
    import os
    newest = root.stat().st_mtime
    for dirpath, _dirs, files in os.walk(root):
        for name in files:
            try:
                m = (Path(dirpath) / name).stat().st_mtime
            except OSError:
                continue
            if m > newest:
                newest = m
    return newest


# A part file (app._UploadSink's ".upload-<id>.part") untouched for this long belongs to a
# request that died with its worker (a restart, a crash): nothing will finish or remove it.
STALE_PART_AGE = 3600
_PART_SWEEP_EVERY = 3600
_last_part_sweep = 0.0


def remove_parts(root: Path, min_age: float = 0, now: float | None = None) -> int:
    """Delete the upload part files under *root* at least *min_age* seconds old. They are
    hidden, so the pipeline never reads them, but they take space and count against the
    quota. Returns how many were removed."""
    now = time.time() if now is None else now
    removed = 0
    for part in Path(root).rglob(".upload-*.part"):
        try:
            if now - part.stat().st_mtime >= min_age:
                part.unlink()
                removed += 1
        except OSError:
            continue
    return removed


def sweep_stale_parts(min_age: float = STALE_PART_AGE, force: bool = False) -> int:
    """Remove part files left in any upload session (a run's inputs too) by requests that
    died with their worker. Hourly at most: the walk covers every kept input."""
    global _last_part_sweep
    now = time.time()
    if not force and now - _last_part_sweep < _PART_SWEEP_EVERY:
        return 0
    _last_part_sweep = now
    removed = 0
    try:
        for session in (settings.data_dir / "user").glob("*/uploads/session-*"):
            removed += remove_parts(session, min_age, now)
    except OSError:
        log.exception("part-file sweep failed")
    if removed:
        log.info("removed %d stale upload part file(s)", removed)
    return removed


# A no-login client's lock file (app._anon_client_lock) unused for this long is removed.
CLIENT_LOCK_MAX_AGE = 24 * 3600


def prune_annotate_cache() -> None:
    """Age out pLannotate cache entries and hold it under its cap even while no job is storing
    one (each store prunes too), and after the cache is switched off. Best-effort."""
    from validation_engine import annotate_cache

    annotate_cache.prune(annotate_cache.make(True, settings.annotate_cache_dir,
                                             settings.annotate_cache_gb,
                                             max_age_days=settings.annotate_cache_days))


# An upload registered but never submitted from its configure screen (a draft) is removed
# this long after it was registered; the console links back to it meanwhile.
DRAFT_KEEP_HOURS = 12

# An unfinished upload is kept this long after its last file arrived (the upload pages say
# "resume within 6 hours").
ORPHAN_UPLOAD_AGE = 6 * 3600


def purge_orphan_uploads(min_age_seconds: int = ORPHAN_UPLOAD_AGE) -> int:
    """Sweep upload sessions left behind by abandoned uploads (started, never finalised).

    Removes ``session-*`` dirs under ``uploads_dir`` that no run references and that
    haven't been written to for ``min_age_seconds`` (so an in-flight upload is never
    touched). Best-effort; runs off the watchdog. Returns how many were removed."""
    from .db import SessionLocal

    users_root = settings.data_dir / "user"
    if not users_root.is_dir():
        return 0
    db = SessionLocal()
    removed = 0
    try:
        referenced: set[str] = set()
        for (raw,) in db.execute(select(models.Run.raw_path)).all():
            if not raw:
                continue
            try:
                r = Path(raw).resolve()
            except OSError:
                continue
            referenced.add(str(r))
            referenced.update(str(a) for a in r.parents)
        now = time.time()
        # every user's uploads dir: data_dir/user/<uid>/uploads/session-*
        for user_dir in users_root.iterdir():
            up = user_dir / "uploads"
            if not up.is_dir():
                continue
            for child in up.iterdir():
                if child.name.startswith(".client-") and child.name.endswith(".lock"):
                    # a no-login client's lock, named from its address: gone once unused
                    try:
                        if now - child.stat().st_mtime > CLIENT_LOCK_MAX_AGE:
                            child.unlink()
                    except OSError:
                        pass
                    continue
                if not child.is_dir() or not child.name.startswith("session-"):
                    continue
                if str(child.resolve()) in referenced:
                    continue
                try:
                    # Cheap first: a directory's own mtime bumps whenever a direct child is
                    # created, so an upload in progress fails this immediately and never pays
                    # for the deep walk of its (growing) tree.
                    if now - child.stat().st_mtime < min_age_seconds:
                        continue
                    if now - _tree_mtime(child) < min_age_seconds:
                        continue
                except OSError:
                    continue
                shutil.rmtree(child, ignore_errors=True)
                removed += 1
        if removed:
            log.info("purged %d orphan upload session(s)", removed)
        return removed
    except Exception:
        log.exception("orphan-upload purge failed")
        return 0
    finally:
        db.close()


def _purge_refvalidations_for_sample(db: Session, sample: "models.Sample",
                                     owner_id: "int | None") -> None:
    """Delete a sample's reference-validation rows + their baked HTML reports, so a validation
    that scored a now-removed assembly doesn't orphan (DB row or file) when the sample's report
    is deleted or cleared. RefCandidate rows cascade with the RefValidation."""
    vals = db.scalars(
        select(models.RefValidation).where(models.RefValidation.sample_id == sample.id)).all()
    # A no-login design is uploaded for one validation and belongs to no library, so it goes
    # with it. A signed-in user's reference sets are their library and stay.
    anon_id = db.scalar(select(models.User.id).where(models.User.email == ANON_OWNER_EMAIL))
    designs = {v.set_id for v in vals
               if v.ref_set is not None and anon_id is not None and v.ref_set.owner_id == anon_id}
    # a no-login run's own references serve all its samples: they go with the run (delete_run)
    designs -= set(db.scalars(select(models.Run.ref_set_id)
                              .where(models.Run.ref_set_id.in_(designs))).all()) if designs else set()
    for v in vals:
        if v.rq_id and v.status in (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING):
            jobs.cancel_job(v.rq_id)
        from .refreport import VALIDATION_SUFFIXES
        candidates = [v.report_path]
        if owner_id is not None:
            # the report and every download written beside it (the CSV, VCF and the clone's
            # marked GenBank hold the plasmid's sequence)
            candidates += [str(settings.user_refval_dir(owner_id) / f"{v.id}{suffix}")
                           for suffix in VALIDATION_SUFFIXES]
        for p in candidates:
            if p:
                try:
                    Path(p).unlink(missing_ok=True)
                except OSError:
                    pass
        db.delete(v)          # cascades to RefCandidate rows
    if designs:
        db.flush()
        for set_id in designs:
            rs = db.get(models.ReferenceSet, set_id)
            if rs is not None:
                shutil.rmtree(settings.user_references_dir(rs.owner_id) / str(rs.id),
                              ignore_errors=True)
                db.delete(rs)     # cascades to its references
    return None


def _stop_sample_job(job) -> None:
    """Stop a sample's job before its scratch is torn down.

    A RUNNING job must have its work-horse actually terminated: ``cancel_job`` is a no-op
    once RQ has started the job, so without this the Flye/Medaka process keeps writing into
    the very subtree we are about to ``rmtree`` (ENOENT / corrupt intermediates) and can
    even commit JOB_DONE afterwards, resurrecting the 'cleared' sample. Only a QUEUED job
    is safely cancelled."""
    if job is None or not job.rq_id:
        return
    if job.status == models.JOB_RUNNING:
        jobs._stop_rq_job(job.rq_id)
    else:
        jobs.cancel_job(job.rq_id)


def delete_samples(db: Session, run_id: int, sample_ids: list[int], *, actor=None,
                   audited: bool = False) -> int:
    """Delete the SELECTED samples: stop their jobs, remove their outputs, their
    reference validations, and drop the rows (the Job cascades). With *audited* (a submitted
    run, from the run page) it is recorded as done by *actor*. Their annotation-cache entries
    go too, unless another sample still uses the same sequence."""
    if not sample_ids:
        return 0
    run = db.get(models.Run, run_id)
    owner_id = run.owner_id if run is not None else None
    chosen = _select_samples(db, run_id, sample_ids)
    keys = _annotate_keys(chosen)
    n = 0
    for s in chosen:
        _stop_sample_job(s.job)                      # kill a RUNNING horse before rmtree
        _purge_refvalidations_for_sample(db, s, owner_id)
        _remove_output_dirs(owner_id, run_id, s.barcode)
        db.delete(s)
        n += 1
    if audited and n and run is not None and run.submitted:
        audit.record(db, audit.SAMPLES_REMOVED, actor=actor, run=run, samples=n)
    db.commit()
    _drop_annotation_entries(db, keys)
    # If that removed the last sample, the run is now empty - drop it too.
    if run is not None:
        db.refresh(run)
        if not run.samples:
            delete_run(db, run_id)
        else:
            _forget_crosscheck(run)
            db.commit()
            _recount_if_finished(db, run_id)
    return n


def clear_samples(db: Session, run_id: int, sample_ids: list[int], *, actor=None,
                  audited: bool = False) -> int:
    """Clear the SELECTED samples' RESULTS but KEEP the samples (re-runnable from the retained
    raw): cancel any queued/running job, drop their output dirs, and reset the job to a clean
    pending state. The sample rows stay in the run; actual removal is left to the 24h raw
    expiry + the empty/spent-run reaper (``purge_expired_runs``)."""
    if not sample_ids:
        return 0
    run = db.get(models.Run, run_id)
    owner_id = run.owner_id if run is not None else None
    chosen = _select_samples(db, run_id, sample_ids)
    keys = _annotate_keys(chosen)
    n = 0
    for s in chosen:
        job = s.job
        if job is not None:
            _stop_sample_job(job)                    # kill a RUNNING horse before rmtree
            _reset_results(job)
            job.status = models.JOB_PENDING
            job.rq_id = None
        # Clearing removes the report, so its reference validations go too (they scored the
        # assembly that's being cleared).
        _purge_refvalidations_for_sample(db, s, owner_id)
        _remove_output_dirs(owner_id, run_id, s.barcode)
        n += 1
    _forget_crosscheck(run)
    if audited and n and run is not None and run.submitted:
        audit.record(db, audit.RESULTS_CLEARED, actor=actor, run=run, samples=n)
    db.commit()
    _drop_annotation_entries(db, keys)
    return n


def _older_than(a, b, seconds: float) -> bool:
    """True when timestamp *a* is more than *seconds* before *b* (naive ones are UTC)."""
    if a is None or b is None:
        return False
    if a.tzinfo is None:
        a = a.replace(tzinfo=dt.timezone.utc)
    if b.tzinfo is None:
        b = b.replace(tzinfo=dt.timezone.utc)
    return (b - a).total_seconds() > seconds


def delete_user(db: Session, user_id: int, *, actor=None) -> dict:
    """Delete an account and everything it holds: each run (its samples, reports, uploads and
    validation reports, as delete_run removes them), each reference set and configuration,
    the account's whole data folder, its audit trail, then the account. Returns the counts
    removed. Raises ValueError for the portal's own no-login owner, which holds every
    visitor's runs. *actor* is the administrator who deleted it, None for the account itself:
    one "Account deleted" event is kept, naming no account. (Each run's annotation-cache
    entries go as delete_run removes them.)"""
    from .config import is_internal_email
    user = db.get(models.User, user_id)
    if user is None:
        raise ValueError("no such account")
    if is_internal_email(user.email):
        raise ValueError("the portal's own no-login account can't be deleted")
    counts = {"runs": 0, "reference_sets": 0, "configurations": 0}
    for (rid,) in db.execute(select(models.Run.id).where(models.Run.owner_id == user_id)).all():
        if delete_run(db, rid):
            counts["runs"] += 1
    for (sid,) in db.execute(select(models.ReferenceSet.id)
                             .where(models.ReferenceSet.owner_id == user_id)).all():
        references_mod.delete_set(db, sid)
        counts["reference_sets"] += 1
    for (cid,) in db.execute(select(models.Configuration.id)
                             .where(models.Configuration.owner_id == user_id)).all():
        configs_mod.delete_config(db, cid)
        counts["configurations"] += 1
    from . import labs
    labs.forget_user(db, user_id)
    shutil.rmtree(settings.user_root(user_id), ignore_errors=True)
    audit.forget_user(db, user_id)
    from . import api_tokens
    api_tokens.forget_user(db, user_id)
    audit.record(db, audit.ACCOUNT_DELETED, actor=actor,
                 actor_kind=None if actor is not None else "user", owner_id=None,
                 detail={"runs": counts["runs"]})
    db.delete(db.get(models.User, user_id))
    db.commit()
    log.info("deleted account %s: %d run(s), %d reference set(s), %d configuration(s)",
             user_id, counts["runs"], counts["reference_sets"], counts["configurations"])
    return counts


def transfer_run(db: Session, run: models.Run, new_owner: models.User, *, actor=None) -> None:
    """Give *run* (and its archived copies) to *new_owner*, as a core facility hands a run to
    the scientist whose clones it holds. Its files (reads, sample sheet, reports, validation
    reports) move into the new owner's folder and count against their quota from now on. The
    run stays in its lab only if the new owner is a member. Its reference set stays its
    owner's. Refused (ValueError) while a sample is queued or running, for the no-login
    account, and to the same owner."""
    from . import labs
    from .config import is_internal_email
    from .refreport import VALIDATION_SUFFIXES
    if new_owner.id == run.owner_id:
        raise ValueError("it is already theirs")
    if is_internal_email(new_owner.email) or (run.owner is not None
                                              and is_internal_email(run.owner.email)):
        raise ValueError("runs without an account can't be transferred")
    if run.is_archived:
        raise ValueError("transfer the live run; its archived copies go with it")
    group = [run] + db.scalars(select(models.Run).where(models.Run.archived_of == run.id)).all()
    if any(s.job is not None and s.job.status in (models.JOB_QUEUED, models.JOB_RUNNING)
           for r in group for s in r.samples):
        raise ValueError("wait until its samples have finished")
    old_root, new_root = settings.user_root(run.owner_id), settings.user_root(new_owner.id)
    validations = db.scalars(select(models.RefValidation).join(models.Sample)
                             .where(models.Sample.run_id.in_([r.id for r in group]))).all()

    def move(path) -> None:
        """Move the item *path* is in (uploads/session-x, deliverables/run5, ...), whole."""
        try:
            rel = Path(path).relative_to(old_root)
        except ValueError:
            return                                  # not in the old owner's folder
        if len(rel.parts) < 2:
            return
        item = Path(*rel.parts[:2])
        if (old_root / item).exists() and not (new_root / item).exists():
            (new_root / item).parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(old_root / item), str(new_root / item))

    for r in group:
        for p in (r.raw_path, r.sample_sheet_path, r.primers_path,
                  settings.user_deliverables_dir(run.owner_id) / f"run{r.id}"):
            if p:
                move(p)
    for v in validations:
        for x in VALIDATION_SUFFIXES:
            move(settings.user_refval_dir(run.owner_id) / f"{v.id}{x}")

    old, new = str(old_root) + "/", str(new_root) + "/"

    def swap(text):
        return text.replace(old, new, 1) if text and text.startswith(old) else text

    lab = run.lab_id if labs.role(db, new_owner.id, run.lab_id) is not None else None
    old_owner = run.owner_id
    n = len(run.samples)
    # one event for each account, so both see it on their Activity page
    audit.record(db, audit.RUN_TRANSFERRED, actor=actor, run=run, samples=n,
                 detail={"from_owner": old_owner, "to_owner": new_owner.id})
    audit.record(db, audit.RUN_TRANSFERRED, actor=actor, run=run, owner_id=new_owner.id,
                 actor_kind=audit.kind_for(actor, old_owner), samples=n,
                 detail={"from_owner": old_owner, "to_owner": new_owner.id})
    for r in group:
        r.raw_path, r.sample_sheet_path = swap(r.raw_path), swap(r.sample_sheet_path)
        r.primers_path = swap(r.primers_path)
        r.owner_id, r.lab_id = new_owner.id, lab
        for s in r.samples:
            if s.job is not None:
                s.job.deliverables_path = swap(s.job.deliverables_path)
    for v in validations:
        v.report_path = swap(v.report_path)
    db.commit()
    log.info("run %s transferred to account %s", run.id, new_owner.id)


def delete_run(db: Session, run_id: int, *, actor=None, audited: bool = False,
               action: str = audit.RUN_DELETED) -> bool:
    """Delete a whole run: stop its jobs (killing a RUNNING work-horse, cancelling a queued
    one), remove its outputs, drop it (its samples + jobs cascade). With *audited*, a
    submitted run's deletion is recorded as *action* by *actor* (None: the clean-up); a draft
    never is. Its annotation-cache entries go too, unless another sample still uses them."""
    run = db.get(models.Run, run_id)
    if run is None:
        return False
    keys = _annotate_keys(run.samples)
    if audited and (run.submitted or run.is_archived):
        audit.record(db, action, actor=actor, run=run, samples=len(run.samples))
    for s in run.samples:
        _stop_sample_job(s.job)                                 # kill a RUNNING horse before rmtree
        _purge_refvalidations_for_sample(db, s, run.owner_id)   # rows don't cascade from Sample
    _remove_output_dirs(run.owner_id, run_id)
    _maybe_remove_uploads(db, run)          # drop the raw uploads if no run still needs them
    # A no-login run's references were uploaded with it and belong to no library: they go
    # with it. A signed-in user's set is their library and stays.
    # So does the set a signed-in draft made from its own upload when the draft is discarded
    # before submitting (it would otherwise fill the account's 100-set limit).
    # (Not a set it reused: identical designs reuse a set the account already kept, made
    # before this run was; one made by this draft's own upload dates from its registration.)
    own_set = run.ref_set if (is_anonymous_run(run) or (
        not run.submitted and run.ref_set is not None
        and (run.ref_set.notes or "") == "uploaded with a run"
        and not _older_than(run.ref_set.created_at, run.created_at, 60))) else None
    db.delete(run)
    db.flush()
    if own_set is not None and not db.scalar(
            select(models.Run.id).where(models.Run.ref_set_id == own_set.id).limit(1)):
        shutil.rmtree(settings.user_references_dir(own_set.owner_id) / str(own_set.id),
                      ignore_errors=True)
        db.delete(own_set)
    db.commit()
    _drop_annotation_entries(db, keys)
    return True


def submit_run(db: Session, run_id: int, *, low_priority: bool = False) -> int:
    """Submit a DRAFT run from the configure screen: mark it submitted (so it appears on the
    console) and queue all its samples. Returns the number queued. ``low_priority`` routes
    the samples to the low-priority lane (anonymous demo runs)."""
    run = db.get(models.Run, run_id)
    if run is None:
        raise ValueError("run not found")
    run.submitted = True
    db.commit()
    n = run_samples(db, run_id, None, low_priority=low_priority)   # queue every sample
    usage.record_run(db, run, n)
    return n


def is_anonymous_run(run: models.Run) -> bool:
    """True for a no-login run (owned by the internal anonymous account)."""
    return run.owner is not None and run.owner.email == ANON_OWNER_EMAIL


def input_retention_hours(run: models.Run, pol=None) -> int:
    """How long a finished run's raw reads are kept for re-runs, in hours: the owner's choice
    (0: deleted as soon as every sample has finished), never longer than the server's limit;
    a no-login run always has the no-login limit."""
    pol = pol if pol is not None else portal_settings.current()
    if is_anonymous_run(run):
        return pol.anon_input_hours
    keep = run.keep_reads_hours
    if keep is None:
        return pol.input_hours
    return max(0, min(int(keep), pol.input_hours))


def result_retention_days(run: models.Run, pol=None) -> int | None:
    """How long a finished run's results (reports, deliverables) are kept, in days, or None
    when they are kept until the owner deletes them. The owner's choice is held to what the
    server offers now: a choice no longer offered, or "until I delete them" once it is
    withdrawn, falls to the longest choice offered. A no-login run always has the no-login
    limit."""
    pol = pol if pol is not None else portal_settings.current()
    if is_anonymous_run(run):
        return pol.anon_results_days
    keep = run.keep_results_days
    if keep is None:
        return pol.results_days
    if keep == 0:
        return None if pol.keep_until_deleted else max(pol.choices)
    return keep if keep in pol.choices else max(pol.choices)


def results_choices(pol=None) -> list[tuple[int, str]]:
    """``[(value, label)]`` an owner may choose for a run's results: the days offered, the
    default marked, and "Until I delete them" (0) when the server allows it."""
    pol = pol if pol is not None else portal_settings.current()
    out = [(d, f"{d} day{'' if d == 1 else 's'}" + (" (the default)" if d == pol.results_days
                                                    else "")) for d in pol.choices]
    if pol.keep_until_deleted:
        out.append((0, "Until I delete them"))
    return out


def _as_utc(t):
    if t is not None and t.tzinfo is None:
        return t.replace(tzinfo=dt.timezone.utc)
    return t


def _last_finished(run: models.Run):
    fins = [s.job.finished_at for s in run.samples if s.job and s.job.finished_at]
    return _as_utc(max(fins)) if fins else None


_ACTIVE = (models.JOB_PENDING, models.JOB_QUEUED, models.JOB_RUNNING)


def results_due(run: models.Run, pol, now) -> bool:
    """A submitted run whose results period has ended (counted from its last finished sample,
    or from when it was made if none has), under the limits *pol*."""
    if not run.submitted or not run.samples:
        return False
    days = result_retention_days(run, pol)
    if days is None:
        return False
    last = _last_finished(run) or _as_utc(run.created_at)
    return last is not None and last < now - dt.timedelta(days=days)


def reads_due(run: models.Run, pol, now) -> bool:
    """A finished run whose raw reads have outlived their time under *pol*, and are still an
    upload this server holds."""
    if not run.submitted or any((s.job.status if s.job else models.JOB_PENDING) in _ACTIVE
                                for s in run.samples):
        return False
    last = _last_finished(run)
    if last is None or last >= now - dt.timedelta(hours=input_retention_hours(run, pol)):
        return False
    root = _upload_session_root(run.raw_path, run.owner_id)
    return root is not None and root.exists()


def retention_candidates(db: Session):
    """Every submitted run, its samples and jobs loaded (the Settings page's preview)."""
    return db.scalars(select(models.Run).where(models.Run.submitted.is_(True))
                      .options(selectinload(models.Run.samples).selectinload(models.Sample.job))
                      ).all()


def crosscheck_pending(run: models.Run) -> bool:
    """Every sample has finished but the run-level source check hasn't stored its labels yet
    (it runs just after the last sample, for up to about a minute, and reads the raw reads)."""
    jobs_ = [s.job for s in run.samples]
    if not run.crosscheck or not jobs_ or any(
            j is None or j.status not in (models.JOB_DONE, models.JOB_ERROR) for j in jobs_):
        return False
    if not any(s.job.status == models.JOB_DONE and not s.crosscheck for s in run.samples):
        return False
    last = max((j.finished_at for j in jobs_ if j.finished_at), default=None)
    if last is None:
        return False
    return (dt.datetime.now(dt.timezone.utc) - _as_utc(last)).total_seconds() < 300


def validations_pending(db: Session, run: models.Run) -> bool:
    """A validation report of one of the run's samples is queued or running."""
    return db.scalar(
        select(models.RefValidation.id).join(models.Sample)
        .where(models.Sample.run_id == run.id,
               models.RefValidation.status.in_(_ACTIVE)).limit(1)) is not None


READS_BUSY = "Wait until its samples have finished."
READS_ON_SERVER = ("These reads are a folder on the server, not an upload. PlasValidate never "
                   "deletes them.")
READS_GONE = "The raw reads for this run have already been deleted."


def reads_busy(db: Session, run: models.Run) -> bool:
    """Something still needs the run's raw reads: a sample not finished, the run-level
    cross-check about to run, or a validation report on its way."""
    return (any((s.job.status if s.job else models.JOB_PENDING) in _ACTIVE for s in run.samples)
            or crosscheck_pending(run) or validations_pending(db, run))


def _dir_bytes(root: Path) -> int:
    total = 0
    for p in root.rglob("*"):
        try:
            if p.is_file() and not p.is_symlink():
                total += p.stat().st_size
        except OSError:
            continue
    return total


def raw_reads_bytes(run: models.Run) -> int | None:
    """The size of a run's uploaded raw reads, or None when they are gone or aren't an upload."""
    root = _upload_session_root(run.raw_path, run.owner_id)
    if root is None or not root.exists() or not run_has_raw(run):
        return None
    return _dir_bytes(root)


def delete_raw_reads(db: Session, run: models.Run, *, actor=None) -> int:
    """Delete a run's uploaded raw reads now ("Delete raw reads now"), for it and its archived
    copies, which share them. Its results stay. Refused (ValueError) while something still
    needs them, for a server folder registered in place, and once they are gone. Recorded in
    the audit trail; returns the bytes freed."""
    root = _upload_session_root(run.raw_path, run.owner_id)
    if root is None:
        raise ValueError(READS_ON_SERVER)
    if not root.exists() or not run_has_raw(run):
        raise ValueError(READS_GONE)
    if reads_busy(db, run):
        raise ValueError(READS_BUSY)
    n_bytes = _dir_bytes(root)
    shutil.rmtree(root, ignore_errors=True)
    now = dt.datetime.now(dt.timezone.utc)
    for r in db.scalars(select(models.Run).where(models.Run.raw_path == run.raw_path)).all():
        r.reads_deleted_at = now
    audit.record(db, audit.READS_DELETED, actor=actor, run=run, samples=len(run.samples),
                 n_bytes=n_bytes)
    db.commit()
    log.info("run %s: raw reads deleted on request (%d bytes)", run.id, n_bytes)
    return n_bytes


def set_retention(db: Session, run: models.Run, *, results_days: int | None,
                  reads_asap: bool | None = None, actor=None) -> None:
    """The owner's choice for *run*: *results_days* one of the choices offered (0 until they
    delete them); *reads_asap* True deletes its raw reads as soon as every sample has finished
    (None leaves that as it is). ValueError for a choice not offered, or one that would delete
    the results within a day. Recorded when it changes something."""
    pol = portal_settings.current()
    offered = {v for v, _label in results_choices(pol)}
    if results_days is not None and results_days not in offered:
        raise ValueError("Choose one of the times offered.")
    before = (run.keep_results_days, run.keep_reads_hours)
    old_days = result_retention_days(run, pol)
    keep = results_days if results_days != pol.results_days else None
    new_reads = run.keep_reads_hours if reads_asap is None else (0 if reads_asap else None)
    if results_days is not None:
        last = _last_finished(run)
        if (results_days and last is not None and run.submitted
                and last + dt.timedelta(days=results_days)
                < dt.datetime.now(dt.timezone.utc) + dt.timedelta(days=1)):
            raise ValueError("That would delete the results now. Delete the run instead.")
        run.keep_results_days = keep
    run.keep_reads_hours = new_reads
    if (run.keep_results_days, run.keep_reads_hours) == before:
        return
    new_days = result_retention_days(run, pol)
    if old_days is not None and (new_days is None or new_days > old_days):
        run.reminded_at = None               # a later expiry: remind again before it (mail.py)
    detail = {}
    if before[0] != run.keep_results_days:
        detail.update(results_from=old_days or 0, results_to=new_days or 0)
    if before[1] != run.keep_reads_hours:
        detail.update(reads_from=input_retention_hours(run, pol) if before[1] is None
                      else before[1], reads_to=input_retention_hours(run, pol))
    if run.submitted:
        audit.record(db, audit.RETENTION_CHANGED, actor=actor, run=run, detail=detail)
    db.commit()


# The annotation-cache keys a job records (validation_engine.annotate_cache): sha256 hex.
_CACHE_KEY = re.compile(r"[0-9a-f]{64}")


def _annotate_keys(samples) -> set[str]:
    return {k for s in samples if s.job is not None and s.job.annotate_key
            for k in s.job.annotate_key.split() if _CACHE_KEY.fullmatch(k)}


def _drop_annotation_entries(db: Session, keys) -> int:
    """Remove the annotation-cache entries *keys* (made from samples just deleted or cleared)
    unless a sample still in the database, of any run or owner, records the same one.
    Best-effort; returns how many went."""
    if not keys:
        return 0
    try:
        from validation_engine import annotate_cache
        cache = annotate_cache.make(True, settings.annotate_cache_dir, settings.annotate_cache_gb)
        n = 0
        for key in sorted(keys):
            if db.scalar(select(models.Job.id).where(models.Job.annotate_key.contains(key))
                         .limit(1)) is not None:
                continue                      # another sample uses the same sequence
            n += bool(annotate_cache.remove(cache, key))
        if n:
            log.info("annotation cache: removed %d entr%s of deleted samples", n,
                     "y" if n == 1 else "ies")
        return n
    except Exception:                         # noqa: BLE001 - never fail a delete on the cache
        log.warning("annotation cache entries of deleted samples not removed", exc_info=True)
        return 0


def purge_expired_runs(retention_days: int | None = None) -> int:
    """Delete runs whose results are older than the retention window - we keep deliverables
    for the run's retention (``result_retention_days``: the owner's choice, longer for
    signed-in users) after the run finishes, then remove the run + its deliverables + any
    leftover uploads, recording it in the audit trail. Also sweeps abandoned DRAFT runs (never
    submitted, not recorded). ``retention_days`` overrides the per-run policy for every run.
    Best-effort."""
    from .db import SessionLocal

    db = SessionLocal()
    removed = 0
    try:
        pol = portal_settings.current(db)
        now = dt.datetime.now(dt.timezone.utc)
        draft_cutoff = now - dt.timedelta(hours=DRAFT_KEEP_HOURS)   # abandoned, unsubmitted
        # Only runs that COULD be due are worth loading. A run is a candidate once it is
        # older than the SHORTEST window that could apply to it (the per-run policy is
        # applied below, as before) - or if it is a draft, or has no samples at all. Without
        # this the sweep walked every run and every sample of every run on each tick, to
        # delete nothing.
        soonest = retention_days if retention_days is not None else min(
            pol.results_days, pol.anon_results_days, *pol.choices)
        candidates = (
            select(models.Run)
            .outerjoin(models.Sample, models.Sample.run_id == models.Run.id)
            .outerjoin(models.Job, models.Job.sample_id == models.Sample.id)
            .where(or_(models.Run.submitted.is_(False),
                       models.Run.created_at < now - dt.timedelta(days=soonest),
                       models.Job.finished_at < now - dt.timedelta(days=soonest),
                       models.Sample.id.is_(None)))
            .options(selectinload(models.Run.samples).selectinload(models.Sample.job))
            .distinct()
        )
        for run in db.scalars(candidates).unique().all():
            if not run.samples:                 # empty run (no samples) - nothing to keep
                delete_run(db, run.id)
                removed += 1
                continue
            # Spent shell: submitted, nothing running/queued, NO sample with a report to keep,
            # and the raw input is gone (the 24h reaper took it) - it can neither run nor be
            # viewed, so drop it. Covers a run whose samples were all cleared then expired.
            # A run with ANY report (done OR errored - both are viewable) is KEPT until the 7-day
            # deliverable retention; losing its raw only removes the ability to re-run it.
            active = any(
                (s.job.status if s.job else models.JOB_PENDING) in
                (models.JOB_QUEUED, models.JOB_RUNNING) for s in run.samples)
            has_report = any(s.job and s.job.is_viewable for s in run.samples)
            if run.submitted and not active and not has_report and not run_has_raw(run):
                delete_run(db, run.id, audited=True, action=audit.RUN_EXPIRED)
                removed += 1
                continue
            last = _last_finished(run) or _as_utc(run.created_at)
            created = _as_utc(run.created_at)
            days = retention_days if retention_days is not None else result_retention_days(run, pol)
            expired = days is not None and last is not None and last < now - dt.timedelta(days=days)
            abandoned = (not run.submitted) and created is not None and created < draft_cutoff
            if expired or abandoned:
                delete_run(db, run.id, audited=True, action=audit.RUN_EXPIRED)
                removed += 1
        if removed:
            log.info("retention: purged %d run(s) (past retention or abandoned draft)", removed)
        return removed
    except Exception:
        log.exception("retention purge failed")
        return 0
    finally:
        db.close()


def purge_expired_inputs(retention_hours: int | None = None) -> int:
    """Delete raw uploads for finished runs past the input-retention window. Raw is kept for
    the run's ``input_retention_hours`` (longer for signed-in users, 0 when the owner asked
    for them to go as soon as every sample has finished; ``retention_hours`` overrides it for
    every run) after a run finishes so a sample can be requeued / re-run (new size or config)
    without re-uploading; after that its reads go (deliverables are kept longer, see
    purge_expired_runs), recorded in the audit trail. Runs with any active sample, or the
    run-level cross-check or a validation report still to come, are skipped. Best-effort."""
    from .db import SessionLocal

    db = SessionLocal()
    removed = 0
    try:
        pol = portal_settings.current(db)
        now = dt.datetime.now(dt.timezone.utc)
        # Only submitted runs with a sample that finished before the SHORTEST input window
        # can be due, or runs whose owner asked for the reads to go at once; the per-run
        # policy is applied below. Everything else is skipped without loading its samples.
        soonest_hours = retention_hours if retention_hours is not None else min(
            pol.input_hours, pol.anon_input_hours)
        due = (
            select(models.Run)
            .join(models.Sample, models.Sample.run_id == models.Run.id)
            .join(models.Job, models.Job.sample_id == models.Sample.id)
            .where(models.Run.submitted.is_(True),
                   or_(models.Job.finished_at < now - dt.timedelta(hours=soonest_hours),
                       models.Run.keep_reads_hours == 0))
            .options(selectinload(models.Run.samples).selectinload(models.Sample.job))
            .distinct()
        )
        for run in db.scalars(due).unique().all():
            if any((s.job.status if s.job else models.JOB_PENDING) in _ACTIVE for s in run.samples):
                continue                       # being run / requeued - keep its reads
            last = _last_finished(run)
            if last is None:
                continue                       # nothing finished yet - keep
            hours = retention_hours if retention_hours is not None else input_retention_hours(run, pol)
            if last >= now - dt.timedelta(hours=hours):
                continue                       # still within the window - keep
            root = _upload_session_root(run.raw_path, run.owner_id)   # None = server path
            if root is None or not root.exists():
                continue
            if crosscheck_pending(run) or validations_pending(db, run):
                continue                       # the cross-check or a validation still reads them
            n_bytes = _dir_bytes(root)
            shutil.rmtree(root, ignore_errors=True)
            removed += 1
            try:
                audit.record(db, audit.READS_EXPIRED, run=run, samples=len(run.samples),
                             n_bytes=n_bytes)
                db.commit()
            except Exception:
                db.rollback()
                log.warning("audit record for run %s's expired reads not kept", run.id,
                            exc_info=True)
        if removed:
            log.info("removed raw input for %d run(s) past their retention window", removed)
        return removed
    except Exception:
        log.exception("input-retention purge failed")
        return 0
    finally:
        db.close()


def run_has_raw(run: "models.Run") -> bool:
    """True if a run's raw reads are still present (so it can be requeued). False once the
    input-retention window has passed and the reads were reaped. Never raises."""
    try:
        fp = Path(run.raw_path)
        if not fp.is_dir():
            return False
        for bc in fp.iterdir():                # any barcode dir with a fastq(.gz)?
            if bc.is_dir() and any(bc.iterdir()):
                return True
    except (OSError, TypeError, ValueError):
        return False
    return False


def bulk_assign(db: Session, sample_ids: list[int], client_name: str) -> int:
    """Tag (or, with an empty name, clear) the originating-lab ``Client`` label on many
    samples at once."""
    client_id = get_or_create_client(db, client_name).id if client_name.strip() else None
    n = 0
    for sid in sample_ids:
        s = db.get(models.Sample, sid)
        if s is not None:
            s.client_id = client_id
            n += 1
    db.commit()
    return n


def bulk_set_size(db: Session, sample_ids: list[int], approx_size: int | None) -> int:
    """Set the expected (approx) plasmid size for many samples at once (a ValueError when
    it is outside APPROX_SIZE_MIN..APPROX_SIZE_MAX)."""
    if approx_size is not None:
        check_approx_size(approx_size)
    n = 0
    for sid in sample_ids:
        s = db.get(models.Sample, sid)
        if s is not None:
            s.approx_size = approx_size
            n += 1
    db.commit()
    return n


def assign_client(db: Session, sample_id: int, client_name: str) -> models.Sample:
    """Tag a sample with an originating-lab ``Client`` label. Descriptive grouping only -
    it grants no access; visibility is decided by the run's ``owner_id``."""
    sample = db.get(models.Sample, sample_id)
    if sample is None:
        raise ValueError("sample not found")
    sample.client_id = get_or_create_client(db, client_name).id if client_name.strip() else None
    db.commit()
    return sample

#!/usr/bin/env python3
"""Standalone per-sample HTML validation report generator.

NOT part of the pipeline. Reads the stage summaries a ``validation_engine auto`` run has
written to disk (complete or in-progress) and renders a self-contained HTML report
for one sample. Sections whose stage hasn't produced output yet render as
"pending", so the same extractor can render a report while a run is still in progress.

    python -m plasvalidate.report.generate_report --run data/test_full --barcode barcode33 \
        --sample-sheet <sheet.csv> -o report.html

Emit just the report data as JSON with ``--json``.
"""

from __future__ import annotations

import argparse
import csv
import json
import time
from collections import defaultdict
from pathlib import Path

from validation_engine import qc as qc_mod
from validation_engine.samplesheet import load_sample_sheet, sanitize_alias
from validation_engine.tsv import read_tsv


# --------------------------------------------------------------------------- #
# Data extraction from the run directory
# --------------------------------------------------------------------------- #
def _tsv_row(path: Path, key: str) -> dict | None:
    if not path.exists():
        return None
    header, rows = read_tsv(path)
    for parts in rows:
        if parts and parts[0] == key:
            return dict(zip(header, parts))
    return None


def _to_int(v):
    try:
        return int(v) if v not in (None, "") else None
    except (ValueError, TypeError):
        return None


def _to_float(v):
    try:
        return float(v) if v not in (None, "") else None
    except (ValueError, TypeError):
        return None


def _read_hist(run_dir: Path, barcode: str, bin_size: int = 100, cap: int = 20000):
    path = run_dir / "03_trim" / "length_hist.tsv"
    if not path.exists():
        return []
    agg: dict[int, int] = defaultdict(int)
    with open(path, encoding="utf-8") as fh:
        next(fh, None)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) == 3 and p[0] == barcode:
                b = (int(p[1]) // bin_size) * bin_size
                if b <= cap:
                    agg[b] += int(p[2])
    return [[b, agg[b]] for b in sorted(agg)]


def _copy_number_bands(hist, predicted, tol: float = 0.15):
    """Feature 12: estimate monomer/dimer/trimer read-length populations from the
    read-length histogram — the fraction of reads near 1x / 2x / 3x (>=4x lumped) the
    predicted monomer size. This is a read-LENGTH estimate (free — no extra pass over the
    reads); a true tandem test (readdeconcat._is_tandem) would be stricter but costs a full
    read scan. Returns counts + a "total", or None when there is no size prior/histogram."""
    if not predicted or predicted <= 0 or not hist:
        return None
    bands = {1: 0, 2: 0, 3: 0, "higher": 0}
    total = 0
    for b, count in hist:
        total += count
        if b <= 0:
            continue
        k = round(b / predicted)
        if k >= 1 and abs(b - k * predicted) <= tol * predicted:
            bands["higher" if k >= 4 else k] += count
    if not total:
        return None
    return {"monomer": bands[1], "dimer": bands[2], "trimer": bands[3],
            "higher": bands["higher"], "total": total}


def _orientation_label(reorient_status: str, anchor: str = "") -> str:
    """Feature 15: the BASIS the emitted start/strand was fixed by (for the headline), from
    the reorient stage status. "canonical" is an older run's dnaapler start gene; anything
    unrecognised is honestly labelled 'as assembled'."""
    return {
        "ok": "matched to reference",
        "origin": f"origin of replication ({anchor})" if anchor else "origin of replication",
        "sequence_canonical": "fixed sequence-based start",
        "sequence_unsearched": "fixed sequence-based start",
        "canonical": "canonical start gene",
    }.get(reorient_status or "", "as assembled")


def _features(run_dir: Path, barcode: str):
    path = run_dir / "11_annotate" / f"{barcode}_pLann.csv"
    if not path.exists():
        return None
    feats = []
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            feats.append({
                "n": r.get("Feature", ""),
                "t": r.get("Type", ""),
                "s": _to_int(r.get("start location")),
                "e": _to_int(r.get("end location")),
                "str": _to_int(r.get("strand")) or 1,
                "id": r.get("percent identity", ""),
                "desc": (r.get("Description") or "").strip(),
                "bp": _to_int(r.get("length of found feature")),      # matched feature length
                "ml": r.get("percent match length", ""),              # % of the db feature matched
            })
    return feats


# Ordered pipeline stages -> (dir, friendly label, timing-key) for the stepper.
_STAGES = [
    ("01_concat", "Concatenate", "concat"), ("03_trim", "Read QC", "trim"),
    ("04_predict", "Size", "predict"), ("05_subsample", "Subsample", "subsample"),
    ("06_assemble", "Assemble", "assemble"), ("08_reconcile", "Reconcile", "reconcile"),
    ("08b_refine", "Read consensus", "refine"), ("09_polish", "Polish", "polish"),
    ("11_annotate", "Annotate", "annotate"),
]
# Variants is no longer a pipeline stage in the stepper - base-level comparison to a
# reference is now the on-demand Reference-validation report, not part of the main run.

# File whose mtime marks each stage's completion (for per-stage timing AND for the
# stepper's done/active state - so the stepper never runs ahead of the section data,
# which both key off these same summary files).
_STAGE_MARKERS = [
    ("concat", "01_concat"), ("trim", "03_trim/stats.tsv"),
    ("predict", "04_predict/predicted_sizes.tsv"),
    ("subsample", "05_subsample/subsample_summary.tsv"),
    ("assemble", "06_assemble/assembly_summary.tsv"),
    ("reconcile", "08_reconcile/reconcile_summary.tsv"),
    ("refine", "08b_refine/refine_summary.tsv"),
    ("polish", "09_polish/polish_summary.tsv"),
    ("annotate", "11_annotate/annotation_summary.tsv"),
    ("variants", "12_variants/variant_summary.tsv"),
]

# Rough relative cost of each stage - used only to estimate a completion ETA from
# the fraction of (weighted) stages finished. Assembly/polish/annotate dominate.
_STAGE_WEIGHTS = {
    "concat": 0.03, "trim": 0.05, "predict": 0.02, "subsample": 0.06,
    "assemble": 0.45, "reconcile": 0.03, "polish": 0.20, "refine": 0.10, "annotate": 0.13,
    "variants": 0.03,
}


def _read_size_candidates(run_dir: Path):
    """Candidate-size runs (portal multi-size fan-out): size, produced, circular, length,
    agreement, features, chosen. Empty unless the sample had multiple size peaks."""
    path = run_dir / "size_candidates.tsv"
    if not path.exists():
        return []
    out = []
    header, rows = read_tsv(path)
    for parts in rows:
        if len(parts) == len(header):
            r = dict(zip(header, parts))
            out.append({
                "size": _to_int(r.get("size")), "produced": r.get("produced") == "yes",
                "circular": r.get("circular") == "yes", "length": _to_int(r.get("length")),
                "agreement": _to_float(r.get("agreement")), "features": _to_int(r.get("features")),
                "chosen": r.get("chosen") == "yes", "tandem": _to_int(r.get("tandem")) or 1,
                # read-anchored consensus base changes for this size (0 if pre-column runs)
                "subs": _to_int(r.get("subs")) or 0, "ins": _to_int(r.get("ins")) or 0,
                "dels": _to_int(r.get("del")) or 0,
            })
    return out


def _read_agreement_track(run_dir: Path, barcode: str):
    """Per-base consensus-agreement track (downsampled) written by the refine step:
    rows of [pos, depth, agreement|None]."""
    path = run_dir / "08b_refine" / f"{barcode}.agreement_track.tsv"
    if not path.exists():
        return []
    out = []
    with open(path, encoding="utf-8") as fh:
        next(fh, None)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) == 3:
                ag = _to_float(p[2]) if p[2] != "" else None
                out.append([_to_int(p[0]), _to_float(p[1]), ag])
    return out


def _read_linearisation(run_dir: Path, barcode: str) -> dict | None:
    """How much of the sample was cut at its cut site (validation_engine.linearisation,
    information only), for the report's Linearisation section: the record, the read ends in
    each bin around the plasmid for its plot, and the words for its status. None without a
    cut site, so the section isn't drawn."""
    from validation_engine import linearisation as lin
    row = lin.read(lin.path_for(Path(run_dir) / "13_support", barcode))
    rec = lin.record(row)
    if rec is None:
        return None
    rec["bins"] = [_to_int(x) or 0 for x in (row.get("read_ends_by_bin") or "").split(",") if x]
    rec.update(where=lin.where(rec), note=lin.status_note(rec), percent=lin.percent(rec))
    return rec


def _read_base_support(run_dir: Path, barcode: str):
    """Full-resolution per-base read support against the FINAL sequence (from the support
    step): the consensus letters plus, at every position, the depth and the A/C/G/T read
    counts. Returned as compact parallel arrays so the report's base-support viewer can draw
    the sequence, the per-column support/peaks, and the depth in one coordinate system -
    baked into the report so it works offline. Empty when the step hasn't run."""
    path = run_dir / "13_support" / f"{barcode}.{_SUPPORT_SUFFIX}"
    if not path.exists():
        return None
    seq, dep, a, c, g, t, md = [], [], [], [], [], [], []
    for line in path.read_text(encoding="utf-8").splitlines()[1:]:   # skip header
        p = line.split("\t")
        if len(p) < 7:                          # 7 cols (legacy) or 8 (with the md flag)
            continue
        seq.append(p[1])
        dep.append(_to_int(p[2]) or 0)
        a.append(_to_int(p[3]) or 0)
        c.append(_to_int(p[4]) or 0)
        g.append(_to_int(p[5]) or 0)
        t.append(_to_int(p[6]) or 0)
        md.append((_to_int(p[7]) or 0) if len(p) >= 8 else 0)
    if not seq:
        return None
    summ = _tsv_row(run_dir / "13_support" / "support_summary.tsv", barcode)
    return {"length": len(seq), "seq": "".join(seq),
            "dep": dep, "a": a, "c": c, "g": g, "t": t,
            "md": md,               # 1 where Medaka changed the base from the pre-polish draft
            "reads_used": _to_int(summ.get("reads_used")) if summ else None,
            "reads_total": _to_int(summ.get("reads_total")) if summ else None,
            # reads actually piled up (an even sample when a depth limit applied) + the limit
            "reads_sampled": _to_int(summ.get("reads_sampled")) if summ else None,
            "max_depth": _to_float(summ.get("max_depth")) if summ else None,
            "mean_depth": _to_float(summ.get("mean_depth")) if summ else None}


def _read_support_quality(run_dir: Path, barcode: str) -> float | None:
    """The delivered sequence's mean read-support quality (validation_engine.support_quality),
    or None when export writes no FASTQ for it."""
    from validation_engine import support_quality
    from validation_engine.export import _final_fasta
    from validation_engine.steps.reorient import _longest_seq
    try:
        fasta = _final_fasta(run_dir, barcode)
        got = support_quality.for_sequence(run_dir, barcode, _longest_seq(fasta) or "") \
            if fasta else None
    except Exception:                   # a header stat; never lose the report to it
        return None
    return got[1] if got else None


def _marker_done(run_dir: Path, rel: str) -> bool:
    """A stage is done once its completion marker exists (non-empty dir / any file)."""
    p = run_dir / rel
    if not p.exists():
        return False
    return any(p.iterdir()) if p.is_dir() else True


def _read_timeline(run_dir: Path):
    """Fine-grained step timings for the profiling waterfall (``_timings.json`` written
    by the engine), or None. Returns spans as {name, off (s from t0), dur (s), depth}."""
    path = run_dir / "_timings.json"
    if not path.exists():
        return None
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None
    spans = [s for s in raw.get("spans", [])
             if s.get("start") is not None and s.get("end") is not None]
    if not spans:
        return None
    t0 = min(s["start"] for s in spans)
    end = max(s["end"] for s in spans)
    out = [{"name": s["name"], "off": round(s["start"] - t0, 3),
            "dur": round(s["end"] - s["start"], 3), "depth": s.get("depth", 0)}
           for s in spans]
    return {"spans": out, "total": round(end - t0, 3)}


def _stage_times(run_dir: Path):
    """Per-stage durations (s) + total elapsed, from a start marker + stage mtimes."""
    start = None
    marker = run_dir / "_start.json"
    if marker.exists():
        try:
            start = json.loads(marker.read_text(encoding="utf-8")).get("t")
        except Exception:
            start = None
    found = [(name, (run_dir / rel).stat().st_mtime) for name, rel in _STAGE_MARKERS
             if (run_dir / rel).exists()]
    # A stage ends no later than the next one: 01_concat is a folder, and deleting its reads
    # after the run (the benchmark's prune, the portal's candidate scratch) moves its mtime
    # past every later stage, which zeroed their times and made the total negative.
    for i in range(len(found) - 2, -1, -1):
        found[i] = (found[i][0], min(found[i][1], found[i + 1][1]))
    times: dict[str, float] = {}
    prev, first, last = start, None, None
    for name, mt in found:
        if first is None:
            first = mt
        if prev is not None:
            times[name] = max(0.0, mt - prev)
        prev, last = mt, mt
    if start is not None and last is not None:
        total = last - start
    elif first is not None and last is not None:
        total = last - first          # no start marker: concat's own time is unknown
    else:
        total = None
    return times, total, start


class _Shown(str):
    """A QC reason that remembers whether a check row's test matched it (``in`` or
    ``startswith``), so the safety net can list the reasons no row shows."""
    shown = False

    def __contains__(self, key):
        hit = str.__contains__(self, key)
        self.shown = self.shown or hit
        return hit

    def startswith(self, *args):
        hit = str.startswith(self, *args)
        self.shown = self.shown or hit
        return hit


_SUPPORT_SUFFIX = "base_support.tsv"


# Stages that run only when a section needs them (pipeline.run_barcode): the assembly chain
# when any sequence-dependent section is selected, annotation only for its own section.
_ASSEMBLY_STAGES = {"subsample", "assemble", "reconcile", "refine", "polish"}


def _stage_expected(tkey: str, sections: dict) -> bool:
    """Will this stage run for a report with *sections* selected? Stages that won't must not
    hold the report open (with annotation off it used to wait for Annotate for ever)."""
    assembly_needed = sections["assembly"] or sections["annotation"] or sections["base_support"]
    if tkey in _ASSEMBLY_STAGES:
        return assembly_needed
    if tkey == "annotate":
        return sections["annotation"]
    return True


# Assembler names as a reader should see them (the reconcile summary stores internal keys).
_ASM_NAMES = {"flye": "Flye (nano-hq)", "miniasm": "miniasm + minipolish", "canu": "Canu",
              "read-poa": "read-guided consensus from full-length reads"}
_ASM_SHORT = {"flye": "Flye", "miniasm": "miniasm", "canu": "Canu"}


def _finished_date(run_dir: Path, barcode: str) -> str | None:
    """When the barcode's run finished ("26 Oct 2026"): the time of the file it writes last."""
    import datetime as _dt
    for p in (run_dir / "_timings.json", run_dir / "barcodes" / barcode / "_timings.json",
              run_dir / "qc_summary.tsv"):
        if p.exists():
            return _dt.datetime.fromtimestamp(p.stat().st_mtime).strftime("%d %b %Y")
    return None


def _read_provenance(run_dir: Path, barcode: str) -> dict | None:
    """The versions (and, when recorded, the configured assemblers) the engine wrote to
    ``provenance.json`` in the barcode's subtree, or None for runs from before it did."""
    for path in (run_dir / "provenance.json", run_dir / "barcodes" / barcode / "provenance.json"):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(data, dict):
            return data
    return None


def _assembler_label(recon: dict | None, provenance: dict | None) -> tuple[str, str]:
    """``(key, label)`` for the assembler behind the emitted draft. A primary assembly is
    named plainly; "(fallback)" is added only when the run recorded a different primary."""
    if not recon:
        return "", ""
    key = (recon.get("assembler") or "flye").strip().lower()   # pre-column runs were Flye
    label = _ASM_NAMES.get(key, key)
    prov = provenance or {}
    primary = ((prov.get("config") or {}).get("assembler") or prov.get("assembler") or "")
    if primary and key != "read-poa" and key != str(primary).strip().lower():
        label += " (fallback)"
    return key, label


def _replicates(recon: dict | None) -> dict:
    """Every draft reconcile weighed, including assemblies that produced no contig (their
    length is "-") and the read-guided consensus, which is not an assembly attempt."""
    if not recon:
        return {"lengths": [], "names": [], "failed_flags": [], "is_rc": [], "attempted": 0,
                "failed": 0, "read_consensus": False, "agreed": None, "text": ""}
    lengths = [x.strip() for x in (recon.get("subsample_lengths") or "").split(",") if x.strip()]
    names = [x.strip() for x in (recon.get("subsample_names") or "").split(",")]
    names += [""] * (len(lengths) - len(names))
    is_rc = [n.endswith(".readpoa") for n in names[:len(lengths)]]
    failed = [l in ("-", "") for l in lengths]
    attempted = sum(1 for rc in is_rc if not rc)
    n_failed = sum(1 for f, rc in zip(failed, is_rc) if f and not rc)
    read_consensus = any(rc and not f for f, rc in zip(failed, is_rc))
    try:
        agreed = int((recon.get("agreement") or "").split("/")[0])
    except ValueError:
        agreed = None
    noun = "assembly" if attempted == 1 else "assemblies"
    if agreed is None:
        text = ""
    elif read_consensus:
        text = (f"{agreed} of {attempted + 1} drafts agree on the length ({attempted} {noun} "
                f"and the read-guided consensus"
                + (f"; {n_failed} of the assemblies produced no contig" if n_failed else "")
                + ")")
    else:
        text = (f"{agreed} of {attempted} {noun} agree on the length"
                + (f" ({n_failed} produced no contig)" if n_failed else ""))
    return {"lengths": lengths, "names": names[:len(lengths)], "failed_flags": failed,
            "is_rc": is_rc, "attempted": attempted, "failed": n_failed,
            "read_consensus": read_consensus, "agreed": agreed, "text": text}


def _methods(*, cfg: dict, asm_key: str, asm_label: str, n_attempted: int, assembly_ran: bool,
             polish: dict | None, reorient_status: str, repolished: bool, annotated: bool,
             has_reference: bool, provenance: dict | None, reorient_anchor: str = "",
             attempted: bool = False, reference_note: str = "") -> dict:
    """The methods paragraph and provenance rows, from what the run recorded. Built here, not
    in the page script, so the wording is tested against real summaries."""
    q = cfg.get("min_quality")
    parts = [f"Reads were concatenated, quality-filtered ({f'min Q{float(q):.0f}' if q is not None else 'a read-quality floor'}) "
             "and the plasmid size was predicted from the read-length distribution."]
    if assembly_ran:
        cov = cfg.get("target_coverage")
        draw = (f"subsampled to {float(cov):.0f}× coverage" if cov else "drawn")
        asm_name = _ASM_SHORT.get(asm_key, asm_label) if asm_key != "read-poa" else "the configured assembler"
        reps = (f"{n_attempted} independent replicate{'' if n_attempted == 1 else 's'}"
                if n_attempted else "independent replicates")
        parts.append(f"Full-length reads were {draw} and assembled with {asm_name} in {reps}, "
                     "de-concatenated and reconciled to one draft by length agreement.")
        if asm_key == "read-poa":
            parts.append("The draft carried forward was a read-guided consensus built directly "
                         "from the full-length reads.")
        parts.append("Every read was then realigned to the draft to call a read-anchored "
                     "consensus, which adds or removes bases where the reads disagree with it.")
        pstatus = (polish or {}).get("status")
        model = (polish or {}).get("model") or "Medaka"
        sampled = _to_int((polish or {}).get("reads_sampled"))
        if pstatus == "polish_failed":
            parts.append("Medaka polishing failed, so the read-anchored consensus was delivered "
                         "unpolished.")
        elif pstatus:
            if model.lower().startswith("hac model"):
                with_model = "Medaka's hac model, matched to the reads' basecaller"
            elif "bacterial" in model.lower():
                with_model = "Medaka's bacterial methylation model"
            elif model.lower() in ("auto", "medaka"):
                with_model = "Medaka, with the model chosen automatically"
            else:
                with_model = f"Medaka (model {model})"
            parts.append(f"The read-anchored consensus was polished with {with_model}"
                         + (f", using an even sample of {sampled:,} reads" if sampled else "")
                         + ".")
        start = {"ok": "The sequence was rotated to start where the supplied reference starts",
                 "origin": ("The sequence was rotated so its origin of replication"
                            + (f" ({reorient_anchor})" if reorient_anchor else "")
                            + " starts at base 1 on the forward strand, so the same plasmid "
                              "always starts in the same place"),
                 "sequence_canonical": ("No origin of replication was recognised, so the "
                                        "sequence was put in a fixed frame worked out from the "
                                        "sequence itself, the same for the same plasmid every "
                                        "time"),
                 "sequence_unsearched": ("The search for an origin of replication could not run "
                                         "(pLannotate or its blastn is not installed), so the "
                                         "sequence was put in a fixed frame worked out from the "
                                         "sequence itself, the same for the same plasmid every "
                                         "time"),
                 "canonical": "The sequence was rotated to start at a canonical start gene "
                              "(dnaapler)"}.get(reorient_status,
                                                "The sequence starts where the assembly placed "
                                                "its start; it was not rotated")
        parts.append(start + (" and polished again after the rotation." if repolished else "."))
        if annotated:
            _set = (provenance or {}).get("settings") or {}
            # annotate_rfam is absent before 1.3.2, when the full search always ran Rfam
            parts.append("Features were annotated with pLannotate"
                         + (" in its fast mode (no SwissProt or Rfam search)."
                            if _set.get("annotate_fast")
                            else " without its Rfam RNA search."
                            if _set.get("annotate_rfam") is False else "."))
    elif attempted:
        parts.append("Assembly was attempted, but no sequence came out of it (the QC reasons "
                     "above say why).")
    if has_reference:
        parts.append("The sequence was compared with the supplied reference.")
    elif reference_note == "not_matched":
        parts.append("A reference was supplied, but none matched this barcode's name or alias, "
                     "so the sequence was not compared with a design.")
    elif reference_note == "unusable":
        parts.append("A reference was supplied but could not be used, so the sequence was not "
                     "compared with a design.")
    else:
        parts.append("No reference sequence was supplied with the run, so the sequence was "
                     "made and checked without a design. To compare it base by base, pass one "
                     "with --references on the command line, or, in the portal, compare it with "
                     "a design from the sample's run page.")
    if assembly_ran:                      # the measured floor for minorities (K2)
        from validation_engine.limits import lod_sentence
        parts.append(lod_sentence(
            mixture_checks=(cfg.get("qc_settings") or {}).get("het_enabled", True)))

    prov = provenance or {}
    version = prov.get("plasvalidate")
    rows = [["Pipeline", "PlasValidate" + (f" {version}" if version else "")]]
    _pre = prov.get("preset")
    if _pre and _pre != "default":
        from validation_engine.config import PRESET_LABELS
        rows.append(["Preset", PRESET_LABELS.get(_pre, _pre)])
    if assembly_ran:
        rows.append(["Assembler", asm_label or "-"])
        pstatus = (polish or {}).get("status")
        rows.append(["Polisher", "none (polishing failed)" if pstatus == "polish_failed"
                     else f"Medaka · {(polish or {}).get('model') or 'Medaka'}"])
    if annotated:
        rows.append(["Annotation", "pLannotate"])
    rows.append(["Verification", "reference supplied" if has_reference
                 else {"not_matched": "reference supplied; none matched this barcode",
                       "unusable": "reference supplied; could not be used"}.get(
                           reference_note, "no reference supplied")])
    tools = prov.get("tools") or {}
    versions = [f"{name} {ver}" for name, ver in sorted(tools.items()) if ver]
    if prov.get("python"):
        versions.append(f"Python {prov['python']}")
    if versions:
        rows.append(["Tool versions", " · ".join(versions)])
    return {"text": " ".join(parts), "rows": rows}


def _report_sections(run_dir: Path) -> dict:
    """Which report sections to SHOW, read from qc_config.json (written by the pipeline).
    Defaults all-on so older runs without the keys render in full."""
    import json
    src = {"report_read_qc": True, "report_assembly": True,
           "report_annotation": True, "report_base_support": True}
    try:
        cfg = json.loads((run_dir / "qc_config.json").read_text(encoding="utf-8"))
        for k in src:
            if k in cfg:
                src[k] = bool(cfg[k])
    except (OSError, ValueError):
        pass
    return {"read_qc": src["report_read_qc"], "assembly": src["report_assembly"],
            "annotation": src["report_annotation"], "base_support": src["report_base_support"]}


def _qc_config(run_dir: Path, barcode: str) -> dict | None:
    """This barcode's qc_config.json (its own folder's in a batch run), or None."""
    for path in (run_dir / "barcodes" / barcode / "qc_config.json", run_dir / "qc_config.json"):
        if path.is_file():
            try:
                return json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                return {}
    return None


def _preset(run_dir: Path, barcode: str) -> dict | None:
    """``data["preset"]`` for a run with a preset other than the default (1.3.1): its key,
    name, the checks it did not run and what it gives up; None for the default."""
    from validation_engine.config import PRESET_GIVES_UP, PRESET_LABELS
    cfg = _qc_config(run_dir, barcode) or {}
    key = str(cfg.get("preset") or "default")
    if key == "default":
        return None
    return {"key": key, "label": PRESET_LABELS.get(key, key),
            "not_run": [str(x) for x in (cfg.get("not_run") or [])],
            "gives_up": PRESET_GIVES_UP.get(key, "")}


# QC settings the portal's configuration page doesn't offer one by one, by name
_QC_LABELS = {"het_coseg": "Minority-clone test", "support_check_depth": "Read-check depth (×)"}


def _settings_note(run_dir: Path, barcode: str) -> str:
    """"Verdict computed with non-default QC settings: ..." naming each setting that changes
    what QC decides (config.QC_SETTINGS) and isn't at its default, or "" (defaults, or a run
    from before the settings were recorded). Reports are shared by link, and whoever reads
    one never saw the settings page. A run with a preset (Fast) says so first, with the checks
    it did not run, and names only the settings that differ from the preset's."""
    from validation_engine.config import QC_SETTINGS, PRESET_LABELS, preset_config
    from plasvalidate.configs import FIELDS_BY_KEY
    cfg = _qc_config(run_dir, barcode)
    if cfg is None:
        return ""
    used = cfg.get("qc_settings") or {}
    preset = _preset(run_dir, barcode)
    try:
        default = preset_config(preset["key"] if preset else "default")
    except ValueError:                          # a preset this version doesn't know
        default = preset_config("default")

    def shown(v, field):
        if field is not None and field.kind == "choice":
            return field.label_of(v)           # a choice in words, not its stored value
        return ("on" if v else "off") if isinstance(v, bool) else f"{v:g}" if isinstance(
            v, (int, float)) else str(v)

    base = PRESET_LABELS.get(preset["key"], preset["key"]) if preset else "default"
    parts = []
    for key in QC_SETTINGS:
        if key not in used or used[key] == getattr(default, key):
            continue
        field = FIELDS_BY_KEY.get(key)
        label = field.label if field is not None else _QC_LABELS.get(key, key)
        parts.append(f"{label} {shown(used[key], field)} "
                     f"({base} {shown(getattr(default, key), field)})")
    if preset:
        name = PRESET_LABELS.get(preset["key"], preset["key"])
        note = (f"Verdict computed with the {name} preset, which is quicker and less thorough "
                f"than Default.")
        if preset["not_run"]:
            note += f" Not run ({name}): " + "; ".join(preset["not_run"]) + "."
        if parts:
            note += f" Settings changed from {name}'s: " + "; ".join(parts) + "."
        return note
    return ("Verdict computed with non-default QC settings: " + "; ".join(parts)) if parts else ""


def _inserts(run_dir: Path, barcode: str, provenance: dict | None) -> dict | None:
    """``data["inserts"]``: each primer pair's insert (12b_inserts, with --primers), or None
    when the run had no primers."""
    from validation_engine.steps import inserts as inserts_step
    rows = inserts_step.read_summary(run_dir / "12b_inserts" / inserts_step.SUMMARY, barcode)
    if not rows:
        return None
    sets: dict[str, dict] = {}
    for r in rows:
        s = sets.setdefault(r.get("primers", ""), {"name": r.get("primers", ""),
                                                   "status": r.get("status", ""),
                                                   "candidates": [], "site": None,
                                                   "reference": None})
        if r.get("candidate"):
            s["candidates"].append({
                "start": _to_int(r.get("start")), "end": _to_int(r.get("end")),
                "length": _to_int(r.get("length")), "strand": r.get("strand", ""),
                "mm5": _to_int(r.get("mismatches_5")), "mm3": _to_int(r.get("mismatches_3")),
                "crosses_origin": r.get("crosses_origin") == "yes"})
        elif r.get("start"):
            s["site"] = {"start": _to_int(r.get("start")), "end": _to_int(r.get("end")),
                         "strand": r.get("strand", "")}
        span = (r.get("reference_span") or "").split("-")
        if r.get("insert_reference"):
            s["reference"] = {"name": r["insert_reference"],
                              "span": ([int(span[0]), int(span[1])]
                                       if len(span) == 2 and all(x.isdigit() for x in span)
                                       else None),
                              "differences": _to_int(r.get("reference_differences"))}
    mm = ((provenance or {}).get("primers") or {}).get("max_mismatches")
    return {"sets": list(sets.values()), "max_mismatches": mm if mm is not None else 2}


def _details(run_dir: Path, barcode: str, data: dict, *, stem: str, ready: bool) -> None:
    """The report's extras: the inserts found by --primers (their own section and download)
    and the dot plot (the Details section). Best-effort: never lose the report to them."""
    try:
        ins = _inserts(run_dir, barcode, data.get("provenance"))
    except Exception:
        ins = None
    if ins:
        data["inserts"] = ins
        fa = run_dir / "12b_inserts" / f"{barcode}.insert.fasta"
        d = data.get("deliverables") or {}
        if d.get("ready") and fa.is_file():
            n = sum(len(s["candidates"]) for s in ins["sets"])
            d["files"].append({"ext": "FASTA", "key": "insert", "name": f"{stem}.insert.fasta",
                               "desc": (f"the insert between the primers"
                                        + (f" · {n} records" if n > 1 else ""))})
        names = ", ".join(s["name"] for s in ins["sets"])
        sentence = (f"The insert was found by its primers ({names}) on both strands of the "
                    f"circular sequence, allowing up to {ins['max_mismatches']} mismatches in "
                    "each primer, and written from the 5′ primer to the 3′ primer, primers "
                    "included.")
        data["_insert_methods"] = sentence
    if not ready:
        return
    try:
        from validation_engine import dotplot
        from validation_engine.export import _final_fasta
        from validation_engine.steps.reorient import _longest_seq
        fa = _final_fasta(run_dir, barcode)
        seq = (_longest_seq(fa) or "") if fa else ""
        if seq:
            arrays = []
            for p in (run_dir / "13_support" / f"{barcode}.repeats.tsv",
                      run_dir / "barcodes" / barcode / "13_support" / f"{barcode}.repeats.tsv"):
                if p.is_file():
                    arrays = dotplot.read_arrays(p)
                    break
            data["dotplot"] = dotplot.for_report(seq, arrays)
    except Exception:
        data.pop("dotplot", None)
    # export writes it as a file too (export.write_dotplot) whenever there is one to draw
    d = data.get("deliverables") or {}
    if d.get("ready") and (data.get("dotplot") or {}).get("ready"):
        d["files"].append({"ext": "SVG", "key": "dotplot", "name": f"{stem}.dotplot.svg",
                           "desc": "dot plot: the sequence against itself"})


def _version_change(d: dict) -> dict:
    """One difference between the delivered sequence and the second version, as the
    design-differences table words one: where on the delivered sequence, what changes, and the
    feature and protein effect."""
    from validation_engine.reference_support import _bases
    kind, ref, alt = d.get("kind", ""), d.get("ref", ""), d.get("alt", "")
    if kind == "SNP":
        change = f"{ref} here, {alt} in the second version"
    elif kind == "DEL":
        change = (f"{len(ref):,} base{'s' if len(ref) != 1 else ''}{_bases(ref)} here that the "
                  f"second version lacks")
    else:
        change = (f"{len(alt):,} extra base{'s' if len(alt) != 1 else ''}{_bases(alt)} after "
                  f"this one in the second version")
    return {"pos": _to_int(d.get("pos")), "kind": kind, "change": change,
            "length": max(1, len(ref)), "feature": d.get("feature", ""),
            "frame": d.get("frame", ""), "context": d.get("context", "")}


def _second_version(run_dir: Path, barcode: str, stem: str) -> dict | None:
    """The second version of a sample holding two (1.3.4, steps/second_version): its status,
    the sites that flagged it, each version's share of the reads, the file and where the two
    differ; None when no check flagged a second version."""
    from validation_engine.steps import second_version as V
    folder = run_dir / "16_second"
    row = V.read_summary(folder / V.SUMMARY_FILENAME).get(barcode)
    if row is None:
        return None
    built = row.get("status") == "built" and (folder / f"{barcode}{V.FASTA_SUFFIX}").is_file()
    diffs = V.read_differences(folder / f"{barcode}{V.DIFFERENCES_SUFFIX}") if built else []
    return {"status": row.get("status", ""), "built": built,
            "sites": [s for s in (row.get("sites") or "").split("; ") if s],
            "share": _to_float(row.get("share")), "length": _to_int(row.get("length")),
            "reads_second": _to_int(row.get("reads_second")),
            "reads_delivered": _to_int(row.get("reads_delivered")),
            "note": row.get("note", ""),
            "file": f"{stem}.second_version.fasta" if built else None,
            "differences": [_version_change(d) for d in diffs]}


def extract(run_dir: Path, barcode: str, sample_sheet: Path | None = None) -> dict:
    run_dir = Path(run_dir)
    # The command line's run folder (auto -o) holds the run's merged summaries, but a
    # barcode's own files (its support track, settings, timings) only in barcodes/<bc>/, a
    # complete run of that barcode alone: a report on the run folder drew no base support,
    # no settings and no timeline. Such a barcode is read from its own folder; the verdict
    # still comes from QC over the whole run, and the run's name from its folder. A
    # barcodes/<bc>/ that isn't a whole run (a portal sample's salvaged read chunks) is not.
    whole_run = run_dir
    if (run_dir / "barcodes" / barcode / "qc_config.json").is_file():
        run_dir = run_dir / "barcodes" / barcode
    # matched to the folder name as QC matches it ('Barcode1' is barcode01), so the report
    # and the QC verdict read the same row
    entries = load_sample_sheet(sample_sheet, [barcode]) if sample_sheet else []
    alias = next((e.alias for e in entries if e.barcode == barcode), "") or barcode
    approx = next((e.approx_size for e in entries if e.barcode == barcode), None)
    stem = sanitize_alias(alias)

    trim = _tsv_row(run_dir / "03_trim" / "stats.tsv", barcode)
    predict = _tsv_row(run_dir / "04_predict" / "predicted_sizes.tsv", barcode)
    sub = _tsv_row(run_dir / "05_subsample" / "subsample_summary.tsv", barcode)
    recon = _tsv_row(run_dir / "08_reconcile" / "reconcile_summary.tsv", barcode)
    polish = _tsv_row(run_dir / "09_polish" / "polish_summary.tsv", barcode)
    refine = _tsv_row(run_dir / "08b_refine" / "refine_summary.tsv", barcode)
    variants = _tsv_row(run_dir / "12_variants" / "variant_summary.tsv", barcode)
    feats = _features(run_dir, barcode)

    predicted = _to_int(predict["predicted_size"]) if predict else None
    read_est = _to_int(predict.get("read_estimate")) if predict else None
    # ``approx`` is the OPERATOR's expected size (None when they chose "predict") - the only
    # thing shown as "Expected size". ``expected`` (approx or predicted) is an INTERNAL
    # value used only to centre the full-length window; it must never be displayed as the
    # expected size, or "predict" would look like a set size.
    expected = approx or predicted
    length = _to_int(polish["polished_length"]) if polish else None
    # "polish_failed" = Medaka failed but the un-polished draft was delivered, so a sequence
    # WAS produced - treat it as assembled (matches qc.py) or the report contradicts itself
    # (checklist says assembled, body shows nothing). The un-polished caveat is surfaced
    # separately as a banner + checklist row below.
    assembled = bool(polish and polish.get("status") in ("ok", "polish_failed") and length)

    # QC verdict + checklist (reuse the pipeline's qc module).
    rec = next((r for r in qc_mod.run(whole_run, sample_sheet) if r.barcode == barcode), None)
    # Topology as QC judged it, so the headline and the checklist can't disagree with the
    # verdict (QC reads the same reconcile summary for runs that predate its own source).
    circular = (bool(rec.circular) if rec is not None
                else bool(recon and recon.get("circular", "").lower() == "yes"))
    sections = _report_sections(run_dir)

    # progress + per-stage timing. Done/active keys off the same summary-file markers
    # the sections read, so the stepper can't say "Annotate" while assembly is blank.
    # Only the stages this run will actually execute are listed: a stage switched off with
    # its report section (annotation) never writes its marker and must not hold the report.
    times, total_elapsed, start_epoch = _stage_times(run_dir)
    marker_by_key = dict(_STAGE_MARKERS)
    progress, done_keys, expected_keys = [], set(), set()
    for d, label, tkey in _STAGES:
        if not _stage_expected(tkey, sections):
            continue
        expected_keys.add(tkey)
        done = _marker_done(run_dir, marker_by_key[tkey])
        if done:
            done_keys.add(tkey)
        progress.append({"label": label, "done": done, "seconds": times.get(tkey)})
    # "done done" = every required stage finished (Variants is optional - only runs
    # with a reference). Gates deliverables so they don't appear before annotation.
    # Variants is optional; Read consensus (refine) is implied by Annotate finishing after
    # it, so excluding it here keeps older runs (no refine stage) from stalling the report.
    all_done = all(s["done"] for s in progress if s["label"] not in ("Variants", "Read consensus"))
    # Base support (stage 13) runs AFTER annotate but has no stepper entry, so a report that
    # called itself done at annotate stopped polling before the viewer's data existed: the
    # live view finished without the base-support panel until the user reloaded. Wait for the
    # track when the run is producing one.
    if all_done and sections["base_support"]:
        all_done = (run_dir / "13_support" / f"{barcode}.{_SUPPORT_SUFFIX}").exists()
    # The stage markers can't say the run is over: a barcode too thin to assemble never
    # writes the later ones (its report said "Processing" for good), and the support track
    # appears seconds before the mixed-clone and structural checks finish (the live view
    # stopped polling on a PASS they then turned into a FAIL). The pipeline writes
    # _timings.json when a barcode finishes, however it ends, and a finished CLI run has its
    # qc_summary.tsv; either one says the run is over.
    finished = any(p.exists() for p in (run_dir / "_timings.json",
                                         run_dir / "barcodes" / barcode / "_timings.json",
                                         run_dir / "qc_summary.tsv"))
    all_done = finished
    annotated = "annotate" in done_keys

    data: dict = {
        "sample": {
            "alias": alias, "barcode": barcode,
            "expected_size": approx,
            "client": next((getattr(e, "client", "") for e in entries if e.barcode == barcode), ""),
            "run": whole_run.name,
            "finished": _finished_date(run_dir, barcode) if finished else None,
        },
        "progress": progress,
        "elapsed": total_elapsed,
        "timeline": _read_timeline(run_dir),   # fine-grained step waterfall (if captured)
        "sections": sections,                  # which report panels to render
    }

    # ---- provenance ---- the assembler behind the CHOSEN draft + the Medaka model actually
    # used + the versions the engine recorded, so the report states what ran instead of
    # hardcoded strings. A primary miniasm assembly is not a "fallback".
    provenance = _read_provenance(run_dir, barcode)
    data["provenance"] = provenance
    asm_key, asm_label = _assembler_label(recon, provenance)
    data["assembler"] = asm_label
    reps = _replicates(recon)

    # ---- heterogeneity / mixed-clone verdict (Feature 04) ----
    het = _tsv_row(run_dir / "14_heterogeneity" / "heterogeneity_summary.tsv", barcode)
    _het_mixed = bool(het and het.get("verdict") == "mixed")
    _het_frac = _to_float(het.get("minority_fraction")) if het else None
    data["heterogeneity"] = {
        "mixed": _het_mixed,
        "fraction": _het_frac,
        "n_variable": _to_int(het.get("n_variable")) if het else None,
        "n_peaks": _to_int(het.get("n_peaks")) if het else None,
        "label": (f"mixed (~{(1 - _het_frac) * 100:.0f}% : {_het_frac * 100:.0f}%)"
                  if (_het_mixed and _het_frac is not None) else ""),
    }

    # ---- structural-variant verdict (Feature 10) ----
    # A large deletion/insertion carried by a read subpopulation (a recombinant) that the
    # single consensus averaged away, with an approximate breakpoint + supporting fraction.
    sv = _tsv_row(run_dir / "15_structural" / "structural_summary.tsv", barcode)
    _sv_detected = bool(sv and sv.get("verdict") == "structural_variant")
    _sv_frac = _to_float(sv.get("top_fraction")) if sv else None
    _sv_kind = ((sv.get("top_kind") if sv else "") or "").lower()
    _sv_len = _to_int(sv.get("top_len")) if sv else None
    _sv_pos = _to_int(sv.get("top_pos")) if sv else None
    # clear enough to fail on: 20%+ of spanning reads, 10+ reads, both strands (structural.py)
    _sv_confident = _sv_detected and sv.get("top_confident") == "yes"
    data["structural"] = {
        "detected": _sv_detected,
        "confident": _sv_confident,
        "kind": _sv_kind, "length": _sv_len, "pos": _sv_pos,
        "fraction": _sv_frac,
        "n_events": _to_int(sv.get("n_events")) if sv else None,
        "label": ((f"{'deletion' if _sv_kind == 'del' else 'insertion'} of ~{_sv_len:,} bp "
                   f"near position {_sv_pos:,}") if (_sv_detected and _sv_len and _sv_pos is not None)
                  else ""),
    }
    # ---- the second version (1.3.4) ---- a sample holding two versions of its plasmid: the
    # other one, built from the reads that carry it (None when no check flagged one)
    data["second_version"] = _second_version(run_dir, barcode, stem)

    # ---- polish status ---- Medaka fail-loud: when polishing failed we still deliver the
    # un-polished read-anchored draft, but must say so (it isn't final-polished quality).
    _pstatus = polish.get("status") if polish else None
    data["polish"] = {
        "failed": _pstatus == "polish_failed",
        "note": (polish.get("note") if polish else "") or "",
        "model": (polish.get("model") if polish else "") or "Medaka",
        # Reads handed to Medaka when the depth cap sampled them (0/None = every read). Shown
        # so the report never implies a deeper pileup than the one that made the sequence.
        "reads_sampled": _to_int(polish.get("reads_sampled")) if polish else None,
    }

    data["homopolymers"] = [r.label() for r in
                            (getattr(rec, "uncertain_homopolymers", None) or [])]

    # the preset the run used, when it isn't the default (the header and the checklist name it)
    data["preset"] = _preset(run_dir, barcode)

    # ---- verdict ----
    # Show the verdict once the run has finished its required stages (all_done) - not only
    # when it assembled, so a FAIL (e.g. reads don't support the expected size, or no
    # assembly) still surfaces its verdict + reasons instead of reading "in progress".
    if rec is not None and (assembled or all_done):
        data["verdict"] = {"ready": True, "status": rec.verdict,
                           "reasons": rec.reasons,
                           "settings_note": _settings_note(run_dir, barcode)}
        if getattr(rec, "control", False):          # a blank well: what its reads hold
            data["verdict"].update(control=True, note=rec.control_note)
    else:
        data["verdict"] = {"ready": False}

    # ---- tandem duplication (concatemer) ----  a k-copy repeat of one unit
    _tc = (getattr(rec, "tandem_copies", 1) or 1) if rec is not None else 1
    # Only banner a tandem that QC actually flagged: with qc_disable_tandem_fail the verdict
    # is PASS, so a red tandem banner would contradict it. rec.failures already honours the
    # disable flag (the report re-runs evaluate).
    _tandem_flagged = any(("tandem repeat" in f or "concatemer" in f)
                          for f in (getattr(rec, "failures", None) or []))
    data["tandem"] = ({"copies": _tc, "unit": getattr(rec, "tandem_unit", None), "length": rec.length}
                      if (rec is not None and _tc >= 2 and _tandem_flagged) else None)

    # ---- concatemer read-population distribution (Feature 12) ----
    # Monomer/dimer/trimer % of the reads, estimated from the read-length histogram, with
    # the predict-stage 2x-peak flag as corroboration. First-class report output; a prep
    # that is mostly dimer reads is a self-ligation / concatemer signal a biologist reads.
    # Uncapped histogram: the default 20 kb cap (kept for the display chart below) drops
    # large multimer reads, so a trimer of a >6.7 kb monomer would be missing from both
    # the total and the higher band, mis-reporting a self-ligation prep as ~100% monomer.
    _bands = _copy_number_bands(_read_hist(run_dir, barcode, cap=10**9), predicted)
    if _bands and _bands["total"]:
        _tot = _bands["total"]
        data["concatemers"] = {
            "ready": True, "total": _tot,
            "monomer": _bands["monomer"], "dimer": _bands["dimer"],
            "trimer": _bands["trimer"], "higher": _bands["higher"],
            "pct": {"monomer": 100.0 * _bands["monomer"] / _tot,
                    "dimer": 100.0 * _bands["dimer"] / _tot,
                    "trimer": 100.0 * _bands["trimer"] / _tot,
                    "higher": 100.0 * _bands["higher"] / _tot},
            "multimer_flag": bool(predict and predict.get("multimer") == "yes"),
        }
    else:
        data["concatemers"] = {"ready": False}

    # ---- host contamination % (Feature 12) ---- only present when a host reference ran.
    host = _tsv_row(run_dir / "02_filter" / "hostfilter_summary.tsv", barcode)
    if host:
        _rin = _to_int(host.get("reads_in"))
        data["contamination"] = {
            "ready": True,
            "reads_in": _rin,
            "removed": _to_int(host.get("reads_removed")),
            "kept": _to_int(host.get("reads_kept")),
            "frac_host": _to_float(host.get("frac_removed")),
        }
    else:
        data["contamination"] = {"ready": False}

    # ---- glance / reads / assembly / map / verification / checks ----
    if trim:
        data["reads"] = {
            "ready": True,
            "reads_in": _to_int(trim["reads_in"]), "reads_out": _to_int(trim["reads_out"]),
            "frac_kept": _to_float(trim["frac_kept"]),
            "mean_q": _to_float(trim["mean_q_out"]),
            "mean_len": _to_float(trim["mean_len_out"]),
            "yield_mb": round((_to_int(trim["bases_out"]) or 0) / 1e6, 1),
            "predicted": predicted,
            # The histogram's "expected size" marker must be the OPERATOR's approx size
            # (None in predict mode), not the `approx or predicted` fallback -- otherwise a
            # predict-mode run fabricates an amber expected-size marker from its own
            # prediction. (The subsampling-window centre below still uses `expected`.)
            "expected": approx,
            "hist": _read_hist(run_dir, barcode),
        }
        # What the reads are made of, from the mixed-clone pass (informative, no verdict).
        _mk = _tsv_row(run_dir / "14_heterogeneity" / "heterogeneity_summary.tsv", barcode)
        if _mk:
            _inf, _exp = _to_int(_mk.get("reads_informative")), _to_int(_mk.get("reads_explained"))
            _seen, _non = _to_int(_mk.get("reads_seen")), _to_int(_mk.get("reads_nonplasmid"))
            data["reads"]["purity"] = round(_exp / _inf, 4) if _inf and _exp is not None else None
            data["reads"]["purity_n"] = _inf
            data["reads"]["nonplasmid"] = (round(_non / _seen, 4)
                                           if _seen and _non is not None else None)
            data["reads"]["nonplasmid_n"] = _seen
            _eco = _to_int(_mk.get("reads_ecoli"))
            data["reads"]["ecoli"] = round(_eco / _seen, 4) if _seen and _eco is not None else None
    else:
        data["reads"] = {"ready": False}

    # subsampling: the full-length window, centred on the MIDPOINT of the predicted and
    # expected (operator approx) sizes - or just predicted when no approx - and spanning
    # -20% to +50% of that centre (asymmetric: extra headroom for multimer/over-length
    # reads). ``expected`` = approx or predicted, so the midpoint collapses to predicted
    # when no approx was given.
    hist = data["reads"].get("hist") if data["reads"].get("ready") else None
    if sub and predicted and hist:
        centre = (predicted + expected) / 2 if expected else predicted
        lo, hi = int(centre * 0.8), int(centre * 1.5)
        reads_in_window = sum(c for b, c in hist if lo <= b <= hi)
        data["subsampling"] = {
            "ready": True, "predicted": predicted, "expected": approx,
            "band": [lo, hi], "reads_in_window": reads_in_window,
            "reads_out": data["reads"].get("reads_out"),
            "coverage": _to_float(sub.get("achieved_coverage")),
            # coverage available = total depth of ALL passing reads; coverage used = the
            # per-subsample target depth actually drawn (each subsample is an independent
            # draw, so they overlap - N subsamples don't need N x reads_per_sub reads).
            "cov_available": _to_float(sub.get("available_coverage")),
            "cov_used": _to_float(sub.get("achieved_coverage")),
            "cov_distinct": _to_float(sub.get("unique_coverage")),
            "unique_reads": _to_int(sub.get("unique_reads")),
            "reads_in": _to_int(sub.get("reads_in")),
            "subsamples": _to_int(sub.get("n_subsamples")),
            "reads_per_sub": sub.get("reads_per_subsample", ""),
            "windowed": sub.get("windowed", "") == "yes",
        }
    else:
        data["subsampling"] = {"ready": bool(sub)}

    # Two different depths, kept apart: ``drawn`` is what each assembly subsample was
    # downsampled to (~the target, whatever the sample holds), ``sample_depth`` is the
    # sample's own depth (all passing read bases over the plasmid length). The headline
    # used to show the draw, ~60x on samples thousands of x deep.
    drawn = _to_float(sub.get("achieved_coverage")) if sub else None
    sample_depth = _to_float(sub.get("available_coverage")) if sub else None
    if not sample_depth:
        _bases = _to_int(trim.get("bases_out")) if trim else None
        _size = length or predicted
        sample_depth = (_bases / _size) if (_bases and _size) else None
    data["coverage"] = {"ready": bool(sub), "depth": drawn, "sample_depth": sample_depth,
                        "reads_used": _to_int(sub.get("reads_windowed")) if sub else None}

    if assembled:
        # short sub name for hover, e.g. "barcode28.sub7" -> "sub7" (helps diagnose which
        # subsample a slow/odd assembly came from against the timing waterfall).
        def _short_sub(nm):
            nm = (nm or "").strip()
            if nm.endswith(".readpoa"):
                return "read consensus"
            return ("sub" + nm.rsplit(".sub", 1)[1]) if ".sub" in nm else nm
        _hint = (f"de novo {_ASM_SHORT[asm_key]} assemblies · reconciled to a consensus"
                 if asm_key in _ASM_SHORT else
                 "replicate assemblies · read-guided consensus from full-length reads"
                 if asm_key == "read-poa" else "replicate assemblies · reconciled to a consensus")
        data["assembly"] = {
            "ready": True, "length": length, "circular": circular,
            "agreement": recon.get("agreement", "") if recon else "",
            "agreement_text": reps["text"],
            # every draft reconcile weighed; None = an assembly that produced no contig
            "sub_lengths": [None if f else l for l, f in zip(reps["lengths"], reps["failed_flags"])],
            "sub_names": [_short_sub(n) for n in reps["names"]],
            "trimmed": _to_int(polish.get("trimmed_overlap")) or 0,
            "method": _hint,
        }
        # Feature 15: copy number + orientation as first-class headline stats.
        # Copies is always shown (1 = single, >=2 = tandem); orientation reports the BASIS
        # the emitted start/strand was fixed by (reference, canonical start gene, or left as
        # assembled) rather than an arbitrary Flye linearisation.
        _copies = (getattr(rec, "tandem_copies", 1) or 1) if rec is not None else 1
        _reo = _tsv_row(run_dir / "10_reorient" / "reorient_summary.tsv", barcode)
        _orient = _orientation_label(_reo.get("status") if _reo else "",
                                     (_reo.get("anchor") if _reo else "") or "")
        data["glance"] = {
            "ready": True, "length": length, "circular": circular, "depth": sample_depth,
            "expected": approx, "mean_q": data["reads"].get("mean_q"),
            "features_n": len(feats) if feats is not None else None,   # 0 = ran, none found
            "copies": _copies, "orientation": _orient,
        }
    else:
        data["assembly"] = {"ready": False}
        data["glance"] = {"ready": False}

    # ``ready`` = has features to draw a map. ``done`` = annotation finished (which can be
    # zero genes). ``n`` = feature count (0 means annotated-but-empty, None means not run
    # yet). This lets the report show "no genes found" instead of an endless spinner.
    # read-anchored consensus (refine): agreement of all window reads with the consensus
    if refine and refine.get("status") == "ok":
        subs_ = _to_int(refine.get("subs")) or 0
        ins_ = _to_int(refine.get("inserted_bp")) or 0
        del_ = _to_int(refine.get("deleted_bp")) or 0
        data["refinement"] = {
            "ready": True,
            "mean_agreement": _to_float(refine.get("mean_agreement")),
            "min_agreement": _to_float(refine.get("min_agreement")),
            "mean_depth": _to_float(refine.get("mean_depth")),
            "reads_used": _to_int(refine.get("reads_used")),
            "reads_in_window": _to_int(refine.get("reads_in_window")),
            "corrections": subs_ + ins_ + del_,
            "subs": subs_, "inserted_bp": ins_, "deleted_bp": del_,
            "trimmed": _to_int(refine.get("trimmed")),
            "draft_length": _to_int(refine.get("draft_length")),
            "length": _to_int(refine.get("length")),
            "low_agreement": _to_int(refine.get("low_agreement")),
            "covered": _to_int(refine.get("covered")),
            "track": _read_agreement_track(run_dir, barcode),
        }
    else:
        data["refinement"] = {"ready": bool(refine)}

    # multi-size fan-out (portal): candidate sizes when the reads had several peaks
    cands = _read_size_candidates(run_dir)
    if cands:
        data["size_candidates"] = cands

    data["map"] = {
        "ready": bool(feats), "done": bool("annotate" in done_keys or all_done),
        "n": (len(feats) if feats is not None else None),
        "length": length, "features": feats or [],
    }

    # Per-base read support against the final sequence (base-support viewer). Baked in full
    # so the viewer works offline; shares coordinates with the map + features above.
    support = _read_base_support(run_dir, barcode)
    data["support"] = {"ready": True, **support} if support else {"ready": False}
    # read-support quality (1.3.1): the mean, from PlasValidate's own pileup on the delivered
    # sequence, and export's <stem>.final.fastq is made from the same (None: not made)
    data["read_support_quality"] = _read_support_quality(run_dir, barcode) if support else None
    # with a cut site: how much of the sample was cut there (1.3.4 #43, information only)
    data["linearisation"] = _read_linearisation(run_dir, barcode)

    # Only show the green identity/variant panel when the assembly actually aligned to the
    # reference. A 'no_alignment' result must NOT render as a certified reference match
    # (the QC verdict FAILs it separately).
    if variants and variants.get("status") in ("ok", "identical", "low_coverage", "partial",
                                               "region"):
        _vstatus = variants.get("status")
        from validation_engine import confirm
        from validation_engine.reference_support import (_final_seq, describe_differences,
                                                         design_seq, interpret)
        _diffs = describe_differences(run_dir, barcode)
        for _d in _diffs:
            _d["reading"] = interpret(_d)
        # primers either side of each and enzymes that cut one version, not the other
        if _diffs:
            confirm.add_to(_diffs, _final_seq(run_dir, barcode),
                           design=design_seq(run_dir, barcode) or None)
        _pc = _to_float(variants.get("plasmid_covered_pct"))
        data["verification"] = {
            "ready": True, "has_reference": True,
            "status": _vstatus,
            # False for a truncated (partial) / under-covered (low_coverage) assembly: the
            # aligned block may be clean, but it does not span the whole reference, so the
            # report must not headline it as an identical full-length match (QC FAILs it).
            "coverage_ok": _vstatus not in ("partial", "low_coverage"),
            "identity": _to_float(variants.get("identity_pct")),
            "snp": _to_int(variants.get("n_snp")), "ins": _to_int(variants.get("n_ins")),
            "del": _to_int(variants.get("n_del")),
            # Feature 06: how many calls sit in a homopolymer / Dam-Dcm context and are
            # therefore probable ONT artifacts rather than real design differences.
            "likely_artifact": _to_int(variants.get("likely_artifact")),
            # each difference: where, what, the reads behind each version, what they suggest
            "differences": _diffs,
            # a reference much shorter than the plasmid (an insert) checks only that region
            "region": _vstatus == "region",
            "plasmid_covered": _pc / 100 if _pc is not None else None,
            "ref_len": _to_int(variants.get("ref_len")),
            "plasmid_len": _to_int(variants.get("asm_len")),
            # the whole reference is there but part of the plasmid isn't in it (a partial
            # design, or a clone with extra sequence): QC FAILs it and says which
            "extra_plasmid": (_vstatus in ("partial", "ok")
                              and (_to_float(variants.get("ref_covered_pct")) or 0) >= 98
                              and _pc is not None and _pc < 95),
        }
    else:
        data["verification"] = {"ready": True, "has_reference": False}

    # The sample's check against its reference, for the summary by the QC verdict: which
    # design (the closest of several, or its own), the identity, whether it differs, the
    # design's length against the plasmid's and the reference verdict. None without one.
    from validation_engine.reference_validation import run_summary
    try:
        data["reference"] = run_summary(run_dir, barcode)
    except Exception:                     # the summary informs; never lose the report to it
        data["reference"] = None

    # Long homopolymers read by read (a poly-A tail is read over a few lengths): each run's
    # length here, what the reads show, the reference's length, and the sizes the plasmid
    # could be if the runs are miscounted.
    from validation_engine import homopolymers as hp_mod
    try:
        _ref = data.get("reference") or {}
        _diffs = data["verification"].get("differences") or []
        data["homopolymer_runs"] = hp_mod.table(run_dir, barcode, differences=_diffs,
                                                span=_ref.get("plasmid_span"))
        from validation_engine.steps.support import HOMOPOLYMER_MEASURE_MIN
        _rng = hp_mod.size_range(length, hp_mod.table(run_dir, barcode,
                                                      min_length=HOMOPOLYMER_MEASURE_MIN))
        data["size_range"] = list(_rng) if _rng else None
    except Exception:
        data["homopolymer_runs"], data["size_range"] = [], None

    if rec is not None and (assembled or all_done):
        # Each check's state is "pass" (green), "warn" (yellow) or "fail" (red). Reason-keyed
        # rows take their severity from WHICH list the tripping reason is in - a soft warning
        # (e.g. assembly differs from the read-length prediction, which isn't authoritative
        # when no expected size was given) shows yellow, not a red cross.
        fails = [_Shown(r) for r in (getattr(rec, "failures", None) or [])]
        warns = [_Shown(r) for r in (getattr(rec, "warnings", None) or [])]

        def _sev(*keys):
            # every matching reason, not just the first, so each one counts as shown
            hit_f = [r for r in fails if any([k in r for k in keys])]
            hit_w = [r for r in warns if any([k in r for k in keys])]
            return "fail" if hit_f else "warn" if hit_w else "pass"

        def _show(*texts):
            # a row drawn from the record, not from a reason, still shows these reasons
            for r in fails + warns:
                if any(str.__contains__(r, t) for t in texts):
                    r.shown = True

        def _sev_support(detail, *keys):
            # A read-support metric (depth / agreement) whose value couldn't be computed shows
            # a dash - the reads didn't support the consensus enough to even measure it, which
            # is a FAILURE, not a green/amber tick. So a dash reads red rather than defaulting
            # to pass (the qc reason is often skipped precisely because there was nothing to
            # measure - e.g. 0 covered columns when the consensus depth failed - which used to
            # leave the row green).
            return "fail" if detail == "-" else _sev(*keys)

        # A check switched off in the run's settings did not run, so its row can't read as a
        # pass: QC warns that it was off, and the row says so in amber.
        _OFF = "not checked: switched off in this run's settings"
        _het_off = any(r.startswith("the mixed-clone and second-plasmid checks were switched "
                                    "off") for r in warns)
        _sv_off = any(r.startswith("the structural-variant and read-based circularity checks "
                                   "were switched off") for r in warns)
        _tandem_off = any(r.startswith("the tandem-repeat (concatemer and duplicate) check was "
                                       "switched off") for r in warns)
        _tc = getattr(rec, "tandem_copies", 1) or 1
        _tu = getattr(rec, "tandem_unit", None)
        _dc = getattr(rec, "duplicate_copies", 1) or 1       # absent before QC recorded it
        _du = getattr(rec, "duplicate_unit", None)
        if _tandem_off:
            dup_row = [_OFF, "warn"]
        elif _tc >= 2:
            dup_row = [f"{_tc}× repeat of ~{_tu:,} bp" if _tu else f"{_tc}× repeat",
                       _sev("tandem repeat", "concatemer")]
        elif _dc >= 2:
            dup_row = [(f"{_dc} near-identical copies" + (f" of ~{_du:,} bp" if _du else "")
                        + (f"; reads show whole {read_est:,} bp molecules" if read_est else "")),
                       _sev("near-identical copies")]
        else:
            dup_row = ["unique sequence", "pass"]
        # What the depth check tests: whether the reads could supply the target depth for
        # each assembly subsample (QC warns "low depth" when they could not). The sample's
        # own depth is shown alongside, not as the thing compared with the target.
        _dtarget = getattr(rec, "target_coverage", None) or qc_mod.MIN_COVERAGE_WARN
        depth_txt = (f"{drawn:.0f}× per subsample / {_dtarget:.0f}× target"
                     + (f" · {sample_depth:,.0f}× available" if sample_depth else "")
                     if drawn else "-")
        if not circular:
            _show("assembly not circularised", "circularity not supported by the reads")
        items = [
            ["Assembly produced", "single contig recovered" if rec.assembled else "no assembly",
             "pass" if rec.assembled else "fail"],
            ["Not a tandem duplication", *dup_row],
            ["Read length supports size",
             f"reads ~{read_est:,} bp vs expected {approx:,} bp" if (read_est and approx) else "no expected size (predict)",
             _sev("reads indicate ~", "read-length ~")],
            ["Circular topology",
             ("circular" + (f" · {reps['text']}" if reps["text"] else "")
              if circular else
              (f"circular to the assembler, but only {rec.circular_unsupported[0]} reads run "
               f"across its ends" if getattr(rec, "circular_unsupported", None)
               else "not circularised")),
             "pass" if circular else "warn"],
            ["Size within expected",
             f"{length:,} bp vs {approx:,} bp" if (length and approx) else "no expected size (predict)",
             _sev("outside the expected")],
            ["Reads reach target depth", depth_txt, _sev_support(depth_txt, "low depth")],
        ]
        # A damaged read file was only partly read: the reads after the damage are lost.
        _salv = getattr(rec, "salvaged", None) or []
        if _salv and any("damaged read file(s) were only partly read" in r for r in warns):
            items.append(["Read files intact",
                          f"{len(_salv)} damaged file{'s' if len(_salv) != 1 else ''} only "
                          f"partly read: " + ", ".join(f"{name} ({n:,} complete reads kept)"
                                                       for name, n in _salv),
                          "warn"])
        # Genes: only once annotation has finished (a pending one is not "none found"), and
        # never when the annotation section is off (nothing ran, so nothing failed).
        if sections["annotation"] and annotated:
            _fast = ((provenance or {}).get("settings") or {}).get("annotate_fast")
            if rec.features:
                items.append(["Genes annotated", f"{rec.features:,} feature(s)"
                              + (" (pLannotate fast mode)" if _fast else ""), "pass"])
            elif getattr(rec, "annotation_failed", False):
                items.append(["Genes annotated", "annotation did not complete",
                              _sev("annotation failed")])
            else:
                items.append(["Genes annotated", "none found", "warn"])
        # Single clone (not mixed) - FAIL (red) when two plasmid populations co-segregate; WARN
        # (amber) when a position splits the reads outside the contexts nanopore gets wrong on
        # its own: two versions differing at 1 or 2 bases, which the co-segregation test can't see.
        # The mixture checks' own WARNs (too few reads to call or check it) show here in short,
        # in amber: the row read green "one population" while the verdict warned about it.
        _mix_warns = []
        if any(r.startswith("possible second plasmid") for r in warns):
            _mix_warns.append(f"possible second plasmid in "
                              f"~{(rec.second_species_share or 0) * 100:.0f}% of "
                              f"{rec.reads_informative} plasmid-length reads, too few to be sure")
        if any(r.startswith("could not check for a mixed clone") for r in warns):
            _mix_warns.append("could not check: no reads aligned to the sequence")
        if any(r.startswith(f"only {rec.het_phased} reads span") for r in warns):
            _mix_warns.append(f"only {rec.het_phased} reads span the positions that vary, "
                              f"too few to tell")
        if any(r.startswith(f"only {rec.reads_informative} plasmid-length reads") for r in warns):
            _mix_warns.append(f"only {rec.reads_informative} plasmid-length reads, too few to "
                              f"check for a second plasmid")
        # also without the mixed-clone check: a split-site WARN needs a row to show on, and a
        # switched-off check needs one to say it did not run
        if het or getattr(rec, "split_sites", None) or _het_off:
            split = getattr(rec, "split_sites", None) or []
            _second = next((r for r in fails if r.startswith("not a single plasmid")),
                           None) if rec is not None else None
            if _het_mixed:
                detail = data["heterogeneity"]["label"] or "two populations detected"
            elif _second:
                _share = _to_float(het.get("second_species_share")) if het else None
                detail = ("a second plasmid in " + (f"~{_share * 100:.0f}% of" if _share
                                                    else "some of") + " the plasmid-length reads")
            elif split or _mix_warns or _het_off:
                detail = "; ".join(([_OFF] if _het_off else [])
                                   + ([f"possible second version: {'; '.join(split[:2])}"]
                                      if split else []) + _mix_warns)
            else:
                detail = "one population"
            if split:
                _show("possible second version of the plasmid")
            items.append(["Single clone (not mixed)", detail,
                          "fail" if (_het_mixed or _second)
                          else ("warn" if (split or _mix_warns or _het_off) else "pass")])
        # Homopolymer lengths the reads don't back (the QC reason names three; all are listed)
        _hp = getattr(rec, "uncertain_homopolymers", None) or []
        if _hp or support:
            if _hp:
                _show("homopolymer length uncertain at", "homopolymer lengths uncertain:")
            items.append(["Homopolymer lengths",
                          f"{len(_hp)} not backed by the reads" if _hp
                          else "every run of 6 or more backed by the reads",
                          "warn" if _hp else "pass"])
        # No structural variants - FAIL (red) when a read subpopulation clearly carries a large
        # indel, on both strands; WARN (amber) when it does less clearly, or when too few reads
        # aligned to check (QC warns), or when the check was switched off.
        if _sv_off:
            items.append(["No structural variants", _OFF, "warn"])
        elif sv:
            _sv_unchecked = next((r for r in warns
                                  if r.startswith("could not check for structural variants")),
                                 None)
            items.append([
                "No structural variants",
                ((data["structural"]["label"] +
                  (f" in ~{_sv_frac * 100:.0f}% of the reads that span it" if _sv_frac else "")
                  + (", on both strands" if _sv_confident else ""))
                 if _sv_detected
                 else (_sv_unchecked.replace("could not check for structural variants",
                                             "could not check", 1) if _sv_unchecked
                       else "no large indels in a read subpopulation")),
                "fail" if _sv_confident else ("warn" if (_sv_detected or _sv_unchecked)
                                              else "pass"),
            ])
        # Consensus polishing - FAIL (red) when Medaka failed and we shipped the un-polished
        # read-anchored draft instead (fail-loud); pass (green) when Medaka polished normally.
        # Also WARN when the reads' headers named no basecaller model, so Medaka's default
        # model polished them (QC says so; the row read green while the banner warned).
        if polish:
            _ps = polish.get("status")
            if _ps == "polish_failed":
                _pol = [polish.get("note") or "Medaka failed - un-polished draft delivered",
                        "fail"]
            # a pass that failed while a polished sequence was delivered (QC warns): the
            # re-polish after rotation, or the hac strand hybrid's bacterial-model pass
            elif getattr(rec, "repolish_failed", False):
                _pol = [f"the re-polish after rotation failed ({rec.repolish_note}); the first "
                        f"polish, rotated, is delivered", "warn"]
            elif any(qc_mod.HYBRID_PASS_FAILED in r for r in warns):
                _pol = [next(r for r in warns if qc_mod.HYBRID_PASS_FAILED in r)
                        .partition(", so the sequence is polished")[0], "warn"]
            elif any("was applied to R9-chemistry reads" in r for r in warns):
                _pol = ["Medaka's R10.4.1 bacterial model was applied to R9 reads", "warn"]
            elif any(r.startswith("polished with Medaka's default model") for r in warns):
                _pol = ["polished with Medaka's default model: the reads' headers don't name "
                        "their basecaller model", "warn"]
            else:
                _pol = ["Medaka-polished consensus", "pass"]
            items.append(["Consensus polished", *_pol])
        # The replicate assemblies did not settle on one size, or most collapsed a long repeat
        # the read-guided draft did not replace: banner-only WARNs before, so the header read
        # "WARN · 14/14 QC checks". Shown only when it happens, like the homopolymer row.
        _settle = []
        if any(r.startswith("size conflict") for r in warns):
            _exp = getattr(rec, "expected_size", None)
            _pred = getattr(rec, "predicted_size", None)
            _settle.append("the replicate assemblies did not settle on the "
                           + (f"expected size ({_exp:,} bp)" if _exp and _exp > 0 else
                              "size the reads indicate"
                              + (f" (~{_pred:,} bp)" if _pred else "")))
        if any(r.startswith("most replicate assemblies collapsed a long repeat") for r in warns):
            _settle.append("most replicate assemblies collapsed a long repeat, and the "
                           "read-guided consensus did not replace them")
        if _settle:
            items.append(["Replicates settle on one size", "; ".join(_settle), "warn"])
        # Assembly length vs the read-length prediction - a soft WARN (yellow), especially when
        # no expected size was given so the prediction isn't authoritative.
        if predicted and length:
            items.append(["Size matches read prediction",
                          f"{length:,} bp vs {predicted:,} bp predicted",
                          _sev("differs from the read prediction")])
        # Subsample read diversity (WARN when subsamples reused the same reads).
        if rec.unique_coverage is not None and rec.coverage:
            items.append(["Read diversity",
                          f"{rec.unique_coverage:.0f}× distinct / {rec.coverage:.0f}× per subsample",
                          _sev("low read diversity")])
        rf = data.get("refinement", {})
        if rf.get("ready"):
            md = rf.get("mean_depth")
            # the floor QC held the consensus to, which is not always the target coverage
            tc = getattr(rec, "depth_floor", None)
            rused, rin = rf.get("reads_used"), rf.get("reads_in_window")
            if md is not None and tc:
                depth_detail = f"{md:.0f}× / {tc:.0f}× ({rused}/{rin} reads aligned)"
            elif md is not None:
                depth_detail = f"{md:.0f}× ({rused}/{rin} reads aligned)"
            else:
                depth_detail = "-"
            items.append(["Consensus depth ≥ minimum", depth_detail,
                          _sev_support(depth_detail, "consensus depth")])
            cov, low = rf.get("covered"), rf.get("low_agreement")
            frac = (1 - low / cov) if (cov and low is not None) else None
            agree_txt = (f"{frac * 100:.0f}% of columns supported by reads"
                         if frac is not None else "-")
            # where most reads disagree with the sequence (QC fails it), say where
            disagree = getattr(rec, "disagree_sites", None) or []
            if disagree and frac is not None:
                agree_txt += "; most reads disagree: " + "; ".join(disagree[:2])
            items.append(["Consensus agreement", agree_txt,
                          _sev_support(agree_txt, "read agreement", "most reads disagree")])
        if data["verification"]["has_reference"]:
            ident = data["verification"]["identity"]
            nvar = (data["verification"]["snp"] or 0) + (data["verification"]["ins"] or 0) + (data["verification"]["del"] or 0)
            # The identity is part of the match row: a separate green "Identity >= 99%" beside
            # a failed match was the contradiction the validation report already dropped.
            # Any difference FAILs (a long run's length the reads don't settle WARNs); the
            # verification panel lists each with its reads.
            idt = f" · identity {ident:.2f}%" if ident else ""
            vf = data["verification"]
            if vf.get("extra_plasmid"):
                _match = [f"the reference covers only {(vf.get('plasmid_covered') or 0) * 100:.0f}% "
                          f"of the plasmid", "fail"]
            elif nvar:
                _sv = _sev("differs from the reference", "run length unresolved")
                _match = [f"{nvar} difference{'s' if nvar != 1 else ''}{idt}",
                          "warn" if _sv == "warn" else "fail"]
            elif vf.get("region"):
                from validation_engine.reference_validation import coverage_text
                _covers = coverage_text(vf.get("plasmid_covered"), vf.get("plasmid_len"))[0]
                _match = [f"identical over the {vf.get('ref_len') or 0:,} bp it covers "
                          f"({_covers})", "warn"]
            else:
                _match = ["identical" if (ident or 0) >= 99.995 else f"no differences listed{idt}",
                          _sev("differs from the reference") if vf.get("coverage_ok")
                          else "fail"]
            items.append(["Matches the reference", *_match])
        # a reference was supplied but not used: the comparison didn't run, which QC warns
        elif any(r.startswith("a reference was supplied, but none matched") for r in warns):
            items.append(["Matches the reference",
                          "no supplied reference matched this barcode's name or alias", "warn"])
            data["_reference_note"] = "not_matched"
        elif any(r.startswith("the supplied reference could not be used") for r in warns):
            items.append(["Matches the reference", "the supplied reference could not be used",
                          "warn"])
            data["_reference_note"] = "unusable"
        # A check the run's preset did not run (1.3.1): a grey row that says so, never a
        # tick, and not counted among the checks in the header
        if data.get("preset"):
            for _check in data["preset"]["not_run"]:
                items.append([_check[:1].upper() + _check[1:],
                              f"not run ({data['preset']['label']})", "skip"])
        # Safety net: a reason no row shows gets a row of its own, listing it. Keyed on the
        # verdict alone, a WARN whose reason had no row went unlisted whenever some other row
        # was amber; and a WARN or FAIL with no amber or red row would read "WARN · 13/13 QC
        # checks".
        _unshown_f = [r for r in fails if not r.shown]
        _unshown_w = [r for r in warns if not r.shown]
        if _unshown_f or (rec.verdict == "FAIL" and not any(i[2] == "fail" for i in items)):
            items.append(["Other failures",
                          "; ".join(_unshown_f or fails) or "see the verdict's reasons", "fail"])
        if _unshown_w or (rec.verdict in ("WARN", "FAIL")
                          and not any(i[2] in ("warn", "fail") for i in items)):
            items.append(["Other warnings",
                          "; ".join(_unshown_w or warns) or "see the verdict's reasons", "warn"])
        data["checks"] = {"ready": True, "items": items}
    else:
        data["checks"] = {"ready": False}

    # ---- deliverables ---- only once the whole pipeline is done (files are the
    # published, alias-named artifacts - they don't exist until annotation finishes).
    if assembled and all_done:
        files = [
            {"ext": "FASTA", "name": f"{stem}.final.fasta",
             "desc": (f"un-polished read-anchored draft · {length:,} bp"
                      if data["polish"]["failed"] else f"polished sequence · {length:,} bp")},
        ]
        if data.get("read_support_quality") is not None:     # export writes it beside
            files.append({"ext": "FASTQ", "name": f"{stem}.final.fastq",
                          "desc": "per-base read-support quality, mean "
                                  f"Q{data['read_support_quality']:.1f}"})
        # Only files the run actually wrote: with annotation off (or failed) there are no
        # pLannotate outputs, and a listed file that doesn't exist is a broken download.
        _ann = run_dir / "11_annotate"
        for _suffix, ext, name, desc in (
                ("_pLann.gbk", "GBK", f"{stem}.annotations.gbk",
                 f"GenBank · {len(feats) if feats else 0} features"),
                ("_pLann.html", "HTML", f"{stem}.plasmid_map.html", "interactive circular map"),
                ("_pLann.csv", "CSV", f"{stem}.annotations.csv", "feature table")):
            if (_ann / f"{barcode}{_suffix}").is_file():
                files.append({"ext": ext, "name": name, "desc": desc})
        if (data["verification"]["has_reference"]
                and (run_dir / "12_variants" / f"{barcode}.vcf").is_file()):
            files.append({"ext": "VCF", "name": f"{stem}.variants.vcf", "desc": "variant calls vs reference"})
        if (run_dir / "10a_reference" / f"{barcode}.reference.fasta").is_file():
            files.append({"ext": "REF", "name": f"{stem}.design.fasta",
                          "desc": "the reference it was checked against"})
        if (run_dir / "12_variants" / f"{barcode}.differences.tsv").is_file():
            files.append({"ext": "TSV", "name": f"{stem}.differences.tsv",
                          "desc": "each difference from the reference"})
        _ver = data.get("second_version") or {}
        if _ver.get("file"):                 # export writes it beside, named the same
            files.append({"ext": "FASTA", "key": "second_version", "name": _ver["file"],
                          "desc": f"the second version · {(_ver['share'] or 0) * 100:.0f}% "
                                  f"of the reads"})
        if provenance is not None:          # export copies it as <stem>.provenance.json
            files.append({"ext": "JSON", "name": f"{stem}.provenance.json",
                          "desc": "what produced it: versions and settings"})
        # the same, turned round (made as they are downloaded): for a design file written the
        # other way round, which free SnapGene can't flip on import
        revcomp = [{"ext": "FASTA", "key": "fasta_rc"}]
        for f in files:
            if f["ext"] in ("GBK", "CSV"):
                revcomp.append({"ext": f["ext"], "key": f["ext"].lower() + "_rc"})
        data["deliverables"] = {"ready": True, "files": files, "revcomp": revcomp}
    else:
        data["deliverables"] = {"ready": False}

    _details(run_dir, barcode, data, stem=stem, ready=bool(assembled and all_done))

    data["_done"] = all_done
    # While the pipeline is still running, report the REAL elapsed (now - start) so
    # the live report can tick a clock; once done, keep the final total duration.
    if not all_done and start_epoch is not None:
        data["elapsed"] = round(time.time() - start_epoch, 1)

    # Rough completion ETA: extrapolate from the weighted fraction of stages done.
    # Variants weight only counts when a reference is in play (else it won't run).
    data["eta"] = None
    has_ref = data["verification"].get("has_reference")
    if not all_done and data.get("elapsed"):
        w_total = sum(w for k, w in _STAGE_WEIGHTS.items()
                      if k in expected_keys or (k == "variants" and has_ref))
        w_done = sum(_STAGE_WEIGHTS.get(k, 0.0) for k in done_keys)
        if w_done > 0 and w_total > 0:
            frac = min(0.98, w_done / w_total)
            data["eta"] = max(0.0, round(data["elapsed"] * (1 - frac) / frac, 1))

    # ---- methods / provenance params (the config ACTUALLY used + derived counts) so the
    # footer states real values instead of hardcoded ones. ----
    _cfg: dict = {}
    try:
        _cfg = json.loads((run_dir / "qc_config.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        _cfg = {}
    data["params"] = {
        "min_quality": _cfg.get("min_quality"),
        "target_coverage": _cfg.get("target_coverage"),
        # assemblies attempted (the read-guided consensus is not an assembly replicate)
        "n_subsamples": reps["attempted"],
        "has_reference": bool(has_ref),
        # which reads refine realigned, for its section subtitle
        "refine_selection": _cfg.get("refine_selection"),
        "refine_strand_x": _cfg.get("refine_strand_x"),
        "refine_max_coverage": _cfg.get("refine_max_coverage"),
    }
    _reo = _tsv_row(run_dir / "10_reorient" / "reorient_summary.tsv", barcode)
    _ann = _tsv_row(run_dir / "11_annotate" / "annotation_summary.tsv", barcode)
    data["methods"] = _methods(
        cfg=_cfg, asm_key=asm_key, asm_label=asm_label, n_attempted=reps["attempted"],
        # only what this barcode actually got: a barcode that never assembled was said to
        # be assembled with Flye, polished with Medaka and annotated with pLannotate
        assembly_ran=bool(recon) and assembled, attempted=bool(recon), polish=polish,
        reorient_status=(_reo.get("status") if _reo else "") or "",
        reorient_anchor=(_reo.get("anchor") if _reo else "") or "",
        repolished=(run_dir / "10b_polish" / "polish_summary.tsv").exists(),
        annotated=bool(annotated and _ann and _ann.get("status") == "ok"),
        has_reference=bool(has_ref), provenance=provenance,
        reference_note=data.get("_reference_note", ""))
    data.pop("_reference_note", None)
    if data.get("_insert_methods"):                  # --primers: how the insert was found
        data["methods"]["text"] += " " + data["_insert_methods"]
    data.pop("_insert_methods", None)
    return data


# --------------------------------------------------------------------------- #
# HTML template (renders entirely from a DATA object; see TEMPLATE + render JS)
# --------------------------------------------------------------------------- #
def _json_for_script(data: object) -> str:
    """``json.dumps`` for embedding inside an inline ``<script>``.

    ``json.dumps`` does NOT escape ``<``, ``>``, ``&`` or the JS line terminators
    U+2028/U+2029, so a data string containing ``</script>`` would terminate the script
    element at HTML-parse time and let following markup execute (stored XSS, e.g. via a
    user-controlled sample alias). Escaping these to their ``\\uXXXX`` forms is
    transparent to ``JSON.parse`` and closes the break-out.
    """
    return (json.dumps(data)
            .replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
            .replace(" ", "\\u2028").replace(" ", "\\u2029"))


def build_html(data: dict | None, live_url: str | None = None) -> str:
    if live_url:
        # a JS string literal, not Python's repr: the two quote and escape differently
        boot = ("(function p(){fetch(%s,{cache:'no-store'}).then(r=>r.json())"
                ".then(d=>{render(d);if(!d._done)setTimeout(p,1500);})"
                ".catch(()=>setTimeout(p,2000));})();" % _json_for_script(live_url))
    else:
        boot = "render(%s);" % _json_for_script(data)
    return TEMPLATE.replace("/*__BOOT__*/", boot)


def _load_template() -> str:
    return (Path(__file__).resolve().parent / "report_template.html").read_text(encoding="utf-8")


TEMPLATE = ""  # populated at import from report_template.html


def main() -> int:
    ap = argparse.ArgumentParser(description="Generate a per-sample HTML validation report.")
    ap.add_argument("--run", required=True, type=Path, help="pipeline output dir (auto -o)")
    ap.add_argument("--barcode", required=True, help="barcode to report on, e.g. barcode33")
    ap.add_argument("--sample-sheet", type=Path, default=None)
    ap.add_argument("-o", "--output", type=Path, default=None, help="HTML output (default: <run>/<barcode>_report.html)")
    ap.add_argument("--json", action="store_true", help="emit the extracted data as JSON instead of HTML")
    args = ap.parse_args()

    data = extract(args.run, args.barcode, args.sample_sheet)
    if args.json:
        out = args.output or (args.run / f"{args.barcode}_report_data.json")
        Path(out).write_text(json.dumps(data, indent=2), encoding="utf-8")
        print(out)
        return 0

    global TEMPLATE
    TEMPLATE = _load_template()
    html = build_html(data)
    out = args.output or (args.run / f"{args.barcode}_report.html")
    Path(out).write_text(html, encoding="utf-8")
    print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

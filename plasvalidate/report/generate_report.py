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


def _orientation_label(reorient_status: str) -> str:
    """Feature 15: the BASIS the emitted start/strand was fixed by (for the headline),
    from the reorient stage status. Reference-free runs that found no start gene, or where
    dnaapler was absent/failed, are honestly labelled 'as assembled'."""
    return {
        "ok": "matched to reference",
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
    times: dict[str, float] = {}
    prev, first, last = start, None, None
    for name, rel in _STAGE_MARKERS:
        p = run_dir / rel
        if not p.exists():
            continue
        mt = p.stat().st_mtime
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


_SUPPORT_SUFFIX = "base_support.tsv"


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


def extract(run_dir: Path, barcode: str, sample_sheet: Path | None = None) -> dict:
    run_dir = Path(run_dir)
    entries = load_sample_sheet(sample_sheet) if sample_sheet else []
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
    circular = bool(recon and recon.get("circular", "").lower() == "yes")

    # QC verdict + checklist (reuse the pipeline's qc module).
    rec = next((r for r in qc_mod.run(run_dir, sample_sheet) if r.barcode == barcode), None)

    # progress + per-stage timing. Done/active keys off the same summary-file markers
    # the sections read, so the stepper can't say "Annotate" while assembly is blank.
    times, total_elapsed, start_epoch = _stage_times(run_dir)
    marker_by_key = dict(_STAGE_MARKERS)
    progress, done_keys = [], set()
    for d, label, tkey in _STAGES:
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
    if all_done and _report_sections(run_dir)["base_support"]:
        all_done = (run_dir / "13_support" / f"{barcode}.{_SUPPORT_SUFFIX}").exists()

    data: dict = {
        "sample": {
            "alias": alias, "barcode": barcode,
            "expected_size": approx,
            "client": next((getattr(e, "client", "") for e in entries if e.barcode == barcode), ""),
            "run": run_dir.name,
        },
        "progress": progress,
        "elapsed": total_elapsed,
        "timeline": _read_timeline(run_dir),   # fine-grained step waterfall (if captured)
        "sections": _report_sections(run_dir), # which report panels to render
    }

    # ---- provenance ---- the assembler behind the CHOSEN consensus + the Medaka model
    # actually used, so the report reflects a fallback (miniasm) assembly or methylation-aware
    # polishing instead of hardcoded strings.
    _ASM_LABEL = {"flye": "Flye (nano-hq)", "miniasm": "miniasm + minipolish (fallback)"}
    _asm = ((recon.get("assembler") if recon else "") or "flye").lower()
    data["assembler"] = _ASM_LABEL.get(_asm, _asm or "Flye (nano-hq)")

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
    data["structural"] = {
        "detected": _sv_detected,
        "kind": _sv_kind, "length": _sv_len, "pos": _sv_pos,
        "fraction": _sv_frac,
        "n_events": _to_int(sv.get("n_events")) if sv else None,
        "label": ((f"{'deletion' if _sv_kind == 'del' else 'insertion'} of ~{_sv_len:,} bp "
                   f"near position {_sv_pos:,}") if (_sv_detected and _sv_len and _sv_pos is not None)
                  else ""),
    }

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

    # ---- verdict ----
    # Show the verdict once the run has finished its required stages (all_done) - not only
    # when it assembled, so a FAIL (e.g. reads don't support the expected size, or no
    # assembly) still surfaces its verdict + reasons instead of reading "in progress".
    if rec is not None and (assembled or all_done):
        data["verdict"] = {"ready": True, "status": rec.verdict,
                           "reasons": rec.reasons}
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

    depth = _to_float(sub["achieved_coverage"]) if sub else None
    data["coverage"] = {"ready": bool(sub), "depth": depth,
                        "reads_used": _to_int(sub["reads_windowed"]) if sub else None}

    if assembled:
        sub_lengths = (recon.get("subsample_lengths", "") if recon else "").split(",")
        sub_names_raw = (recon.get("subsample_names", "") if recon else "").split(",")
        # short sub name for hover, e.g. "barcode28.sub7" -> "sub7" (helps diagnose which
        # subsample a slow/odd assembly came from against the timing waterfall).
        def _short_sub(nm):
            nm = (nm or "").strip()
            return ("sub" + nm.rsplit(".sub", 1)[1]) if ".sub" in nm else nm
        pairs = [(l, sub_names_raw[i] if i < len(sub_names_raw) else "")
                 for i, l in enumerate(sub_lengths) if l]
        data["assembly"] = {
            "ready": True, "length": length, "circular": circular,
            "agreement": recon.get("agreement", "") if recon else "",
            "sub_lengths": [l for l, _ in pairs],
            "sub_names": [_short_sub(n) for _, n in pairs],
            "trimmed": _to_int(polish.get("trimmed_overlap")) or 0,
        }
        # Feature 15: copy number + orientation as first-class headline stats.
        # Copies is always shown (1 = single, >=2 = tandem); orientation reports the BASIS
        # the emitted start/strand was fixed by (reference, canonical start gene, or left as
        # assembled) rather than an arbitrary Flye linearisation.
        _copies = (getattr(rec, "tandem_copies", 1) or 1) if rec is not None else 1
        _reo = _tsv_row(run_dir / "10_reorient" / "reorient_summary.tsv", barcode)
        _orient = _orientation_label(_reo.get("status") if _reo else "")
        data["glance"] = {
            "ready": True, "length": length, "circular": circular, "depth": depth,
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

    # Only show the green identity/variant panel when the assembly actually aligned to the
    # reference. A 'no_alignment' result must NOT render as a certified reference match
    # (the QC verdict FAILs it separately).
    if variants and variants.get("status") in ("ok", "identical", "low_coverage", "partial"):
        _vstatus = variants.get("status")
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
        }
    else:
        data["verification"] = {"ready": True, "has_reference": False}

    if rec is not None and (assembled or all_done):
        # Each check's state is "pass" (green), "warn" (yellow) or "fail" (red). Reason-keyed
        # rows take their severity from WHICH list the tripping reason is in - a soft warning
        # (e.g. assembly differs from the read-length prediction, which isn't authoritative
        # when no expected size was given) shows yellow, not a red cross.
        fails = getattr(rec, "failures", None) or []
        warns = getattr(rec, "warnings", None) or []

        def _sev(*keys):
            if any(k in r for r in fails for k in keys):
                return "fail"
            if any(k in r for r in warns for k in keys):
                return "warn"
            return "pass"

        def _sev_support(detail, *keys):
            # A read-support metric (depth / agreement) whose value couldn't be computed shows
            # a dash - the reads didn't support the consensus enough to even measure it, which
            # is a FAILURE, not a green/amber tick. So a dash reads red rather than defaulting
            # to pass (the qc reason is often skipped precisely because there was nothing to
            # measure - e.g. 0 covered columns when the consensus depth failed - which used to
            # leave the row green).
            return "fail" if detail == "-" else _sev(*keys)

        _tc = getattr(rec, "tandem_copies", 1) or 1
        _dtarget = getattr(rec, "target_coverage", None) or qc_mod.MIN_COVERAGE_WARN
        depth_txt = f"{depth:.0f}× / {_dtarget:.0f}×" if depth else "-"
        items = [
            ["Assembly produced", "single contig recovered" if rec.assembled else "no assembly",
             "pass" if rec.assembled else "fail"],
            ["Not a tandem duplication",
             (f"{_tc}× repeat of ~{rec.tandem_unit:,} bp" if _tc >= 2 and rec.tandem_unit else "unique sequence"),
             _sev("tandem repeat", "concatemer")],
            ["Read length supports size",
             f"reads ~{read_est:,} bp vs expected {approx:,} bp" if (read_est and approx) else "no expected size (predict)",
             _sev("reads indicate", "read-length")],
            ["Circular topology", "3/3 agreement" if circular else "not circularised",
             "pass" if circular else "warn"],
            ["Size within expected",
             f"{length:,} bp vs {approx:,} bp" if (length and approx) else "no expected size (predict)",
             _sev("outside the expected")],
            ["Depth ≥ target", depth_txt, _sev_support(depth_txt, "low depth")],
            ["Genes annotated",
             f"{rec.features:,} feature(s)" if rec.features else ("none found" if rec.assembled else "-"),
             "pass" if rec.features else "fail"],
        ]
        # Single clone (not mixed) - WARN (amber) when two plasmid populations co-segregate.
        if het:
            items.append([
                "Single clone (not mixed)",
                (data["heterogeneity"]["label"] or "two populations detected")
                if _het_mixed else "one population",
                "warn" if _het_mixed else "pass",
            ])
        # No structural variants - WARN (amber) when a read subpopulation carries a large indel.
        if sv:
            items.append([
                "No structural variants",
                ((data["structural"]["label"] +
                  (f" in ~{_sv_frac * 100:.0f}% of reads" if _sv_frac else ""))
                 if _sv_detected else "no large indels in a read subpopulation"),
                "warn" if _sv_detected else "pass",
            ])
        # Consensus polishing - WARN (amber) when Medaka failed and we shipped the un-polished
        # read-anchored draft instead (fail-loud); pass (green) when Medaka polished normally.
        if polish:
            _ps = polish.get("status")
            items.append([
                "Consensus polished",
                (polish.get("note") or "Medaka failed - un-polished draft delivered")
                if _ps == "polish_failed" else "Medaka-polished consensus",
                "warn" if _ps == "polish_failed" else "pass",
            ])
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
            tc = getattr(rec, "target_coverage", None)
            rused, rin = rf.get("reads_used"), rf.get("reads_in_window")
            if md is not None and tc:
                depth_detail = f"{md:.0f}× / {tc:.0f}× ({rused}/{rin} reads aligned)"
            elif md is not None:
                depth_detail = f"{md:.0f}× ({rused}/{rin} reads aligned)"
            else:
                depth_detail = "-"
            items.append(["Consensus depth ≥ target", depth_detail,
                          _sev_support(depth_detail, "consensus depth")])
            cov, low = rf.get("covered"), rf.get("low_agreement")
            frac = (1 - low / cov) if (cov and low is not None) else None
            agree_txt = (f"{frac * 100:.0f}% of columns supported by reads"
                         if frac is not None else "-")
            items.append(["Consensus agreement", agree_txt,
                          _sev_support(agree_txt, "read agreement")])
        if data["verification"]["has_reference"]:
            ident = data["verification"]["identity"]
            nvar = (data["verification"]["snp"] or 0) + (data["verification"]["ins"] or 0) + (data["verification"]["del"] or 0)
            items.append(["Identity ≥ 99%", f"{ident:.2f}% to reference" if ident else "-", _sev("identity")])
            nart = data["verification"].get("likely_artifact") or 0
            _vardetail = f"{nvar} variant(s)" + (f" — {nart} likely ONT artifact(s)" if nart else "")
            items.append(["No sequence variants", _vardetail, _sev("variant(s) vs reference")])
            # Feature 06: a pass/context row so a biologist sees at a glance how many calls are
            # homopolymer/methylation-context (probable miscalls) vs trustworthy real differences.
            if nvar:
                _real = nvar - nart
                items.append([
                    "Variant calls in trustworthy context",
                    (f"{_real} of {nvar} outside homopolymer/methylation context"
                     if nart else "no homopolymer/methylation-context calls"),
                    "warn" if (_real > 0) else "pass",
                ])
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
            {"ext": "GBK", "name": f"{stem}.annotations.gbk", "desc": f"GenBank · {len(feats) if feats else 0} features"},
            {"ext": "HTML", "name": f"{stem}.plasmid_map.html", "desc": "interactive circular map"},
            {"ext": "CSV", "name": f"{stem}.annotations.csv", "desc": "feature table"},
        ]
        if data["verification"]["has_reference"]:
            files.append({"ext": "VCF", "name": f"{stem}.variants.vcf", "desc": "variant calls vs reference"})
        data["deliverables"] = {"ready": True, "files": files}
    else:
        data["deliverables"] = {"ready": False}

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
        w_total = sum(w for k, w in _STAGE_WEIGHTS.items() if k != "variants" or has_ref)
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
        "n_subsamples": len((data.get("assembly") or {}).get("sub_lengths") or []),
        "has_reference": bool(has_ref),
    }
    return data


# --------------------------------------------------------------------------- #
# HTML template (renders entirely from a DATA object; see TEMPLATE + render JS)
# --------------------------------------------------------------------------- #
def _json_for_script(data: dict | None) -> str:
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
        boot = ("(function p(){fetch(%r,{cache:'no-store'}).then(r=>r.json())"
                ".then(d=>{render(d);if(!d._done)setTimeout(p,1500);})"
                ".catch(()=>setTimeout(p,2000));})();" % live_url)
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

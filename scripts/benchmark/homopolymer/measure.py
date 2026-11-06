"""Measure every homopolymer of a delivered sequence read by read, and of the same sequence with
one-base run-length errors planted in it, so a run-length rule can be set where the truth is
known (GitHub #8).

For each sample of a finished benchmark run (its delivered sequence, the reads it came from and
its design), this:

1. keeps the reads the trim step keeps (mean quality 9 or more) in a scratch copy;
2. runs the support step's own pileup (``steps.support.pileup_barcode``, the engine's settings:
   2,000x in hash order, identity 0.7, 40% of the read aligned) against the delivered sequence,
   and with an observer of the same reads records, for every run of 4 or more and the stretch
   one and two bases wider either side, how long each read shows it, forward and reverse
   strand apart;
3. when the sequence is exactly the design, plants up to three one-base errors (one run of
   9-12, one of 7-8 and one of 5-6, each made a base longer or shorter, at random from a seed
   fixed per sample) at least 300 bp apart, and measures the planted sequence the same way.

Each stretch's true length comes from aligning the measured sequence with the design, so a
stretch is right or wrong whether the error was planted or the engine's own. The output is one
JSON line per measured sequence. Nothing is judged here: ``score.py`` does that.

    python scripts/benchmark/homopolymer/measure.py --data $DATA --chem hac \
        --run $RUN_HAC --out $O/hac.jsonl --scratch $S -j 6
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import re
import shutil
import sys
import tempfile
import time
from bisect import bisect_left
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
FLOW_CELLS = ("FBC24981", "FBC27737", "FBC27807", "FBC27848")
COMP = str.maketrans("ACGTN", "TGCAN")
MEASURE_MIN = 4        # runs this long or longer are measured (the engine measures from 6)
PADS = (0, 1, 2)       # the run alone, and the stretch one and two bases wider either side
PLANT_CLASSES = ((9, 12), (7, 8), (5, 6))
PLANT_SPACING = 300
MIN_QUALITY = 9.0      # the trim step's default


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path: Path) -> str:
    with open(path, encoding="utf-8") as fh:
        return "".join(ln.strip() for ln in fh if not ln.startswith(">")).upper()


def runs_of(seq: str, min_run: int = MEASURE_MIN) -> list[tuple[int, int, str]]:
    """Runs of *min_run* or more inside *seq* (not touching either end), (lo, hi, base),
    0-based inclusive. Runs at the ends are left out, as QC leaves out runs at base 1."""
    out, i, n = [], 0, len(seq)
    while i < n:
        j = i
        while j + 1 < n and seq[j + 1] == seq[i]:
            j += 1
        if j - i + 1 >= min_run and seq[i] in "ACGT" and i > 2 and j < n - 3:
            out.append((i, j, seq[i]))
        i = j + 1
    return out


# --- truth: each stretch's length in the design ----------------------------------------
def position_map(seq: str, design: str) -> list[int | None]:
    """For each base of *seq*, the design base it aligns to (0-based, mod the design's
    length), or None where *seq* has a base the design hasn't. The design is turned to
    *seq*'s strand first."""
    import mappy
    Ld = len(design)
    for d in (design, rc(design)):
        a = mappy.Aligner(seq=d + d, preset="asm5")
        hits = [h for h in a.map(seq, cs=True) if h.strand == 1 and h.is_primary]
        if not hits:
            continue
        h = max(hits, key=lambda x: x.q_en - x.q_st)
        if h.q_en - h.q_st < 0.98 * len(seq):
            continue
        m: list[int | None] = [None] * len(seq)
        q, r = h.q_st, h.r_st
        for ln, op in h.cigar:
            if op == 0:
                for k in range(ln):
                    m[q + k] = (r + k) % Ld
                q += ln
                r += ln
            elif op == 1:
                q += ln
            elif op in (2, 3):
                r += ln
        return m
    raise RuntimeError("the sequence does not align to its design")


def design_length(m, lo: int, hi: int, Ld: int) -> int | None:
    """The design's length of the stretch between *seq*'s bases lo - 1 and hi + 1."""
    if lo - 1 < 0 or hi + 1 >= len(m):
        return None
    a, b = m[lo - 1], m[hi + 1]
    if a is None or b is None:
        return None
    return (b - a - 1) % Ld


# --- measuring ---------------------------------------------------------------------------
class StrandRuns:
    """A support-step observer: for each stretch, the length each read accepted by the
    pileup's gate shows, by strand. The flank logic is the pileup's own (support.
    _pileup_chunk): the read bases between the bases either side of the stretch."""

    def __init__(self, L: int, spans, min_identity: float, min_read_frac: float):
        self.L, self.spans = L, spans
        self.min_identity, self.min_read_frac = min_identity, min_read_frac
        self.counts = [(Counter(), Counter()) for _ in spans]
        self.targets = sorted((pos + off, k, side)
                              for k, (lo, hi) in enumerate(spans)
                              for side, pos in ((0, (lo - 1) % L), (1, (hi + 1) % L))
                              for off in (0, L))
        self.tpos = [t[0] for t in self.targets]
        self.reads = 0

    def __call__(self, rec, q0, hits):
        from validation_engine.steps._align import pick_best
        picked = pick_best(hits, q0, len(q0) or 1, min_mapq=0, min_identity=self.min_identity,
                           min_read_frac=self.min_read_frac)
        if picked is None:
            return
        best, q, r, qi = picked
        self.reads += 1
        st = 0 if best.strand == 1 else 1
        L = self.L
        r_start = r
        span_cap = min(sum(ln for ln, op in best.cigar if op in (0, 2, 3)), L)
        at = {}
        for length, op in best.cigar:
            if (r - r_start) >= span_cap:
                break
            if op == 0:
                take = min(length, span_cap - (r - r_start))
                for j in range(bisect_left(self.tpos, r), bisect_left(self.tpos, r + take)):
                    t, k, side = self.targets[j]
                    slot = at.setdefault(k, [None, None])
                    if slot[side] is None and (side == 0 or slot[0] is not None):
                        slot[side] = qi + (t - r)
                r += length
                qi += length
            elif op == 1:
                qi += length
            elif op in (2, 3):
                r += length
        for k, (qa, qz) in at.items():
            if qa is not None and qz is not None and qz > qa:
                self.counts[k][st][qz - qa - 1] += 1


def measure(seq: str, reads: Path, work: Path) -> tuple[list[dict], list[dict]]:
    """(stretches, engine rows): every run of MEASURE_MIN or more in *seq* at each pad, with
    the reads' lengths by strand; and the support step's own homopolymers.tsv rows."""
    from validation_engine.config import PipelineConfig
    from validation_engine.pipeline import qc_pileup_depth
    from validation_engine.steps import support
    cfg = PipelineConfig()
    L = len(seq)
    runs = runs_of(seq)
    stretches = []
    for lo, hi, base in runs:
        for pad in PADS:
            if lo - pad - 1 < 0 or hi + pad + 1 >= L:
                continue
            stretches.append({"lo": lo - pad, "hi": hi + pad, "run_lo": lo, "run_hi": hi,
                              "base": base, "run_len": hi - lo + 1, "pad": pad,
                              "len": hi - lo + 1 + 2 * pad})
    spans = [(s["lo"], s["hi"]) for s in stretches]
    obs = StrandRuns(L, spans, cfg.support_min_identity, cfg.support_min_read_frac)
    work.mkdir(parents=True, exist_ok=True)
    fa = work / "m.fasta"
    fa.write_text(f">m\n{seq}\n")
    out = work / "support"
    support.pileup_barcode("m", fa, reads, out, min_mapq=cfg.align_min_mapq,
                           min_identity=cfg.support_min_identity,
                           min_read_frac=cfg.support_min_read_frac, threads=1,
                           max_depth=qc_pileup_depth(cfg.support_max_depth,
                                                     cfg.support_check_depth),
                           observers=[obs])
    import csv
    with open(out / f"m.{support.HOMOPOLYMER_SUFFIX}", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for s, (fwd, rev) in zip(stretches, obs.counts):
        s["fwd"] = {str(k): v for k, v in sorted(fwd.items())}
        s["rev"] = {str(k): v for k, v in sorted(rev.items())}
    shutil.rmtree(out, ignore_errors=True)
    return stretches, rows


def add_truth(stretches: list[dict], seq: str, design: str) -> None:
    m = position_map(seq, design)
    for s in stretches:
        s["truth"] = design_length(m, s["lo"], s["hi"], len(design))


# --- planting ----------------------------------------------------------------------------
def choose_plants(seq: str, key: str) -> list[tuple[int, int, str, int]]:
    """Up to one run per class of PLANT_CLASSES, PLANT_SPACING apart and away from the ends,
    each with a direction (+1 or -1): (lo, hi, base, delta)."""
    rng = random.Random(int(hashlib.md5(key.encode()).hexdigest(), 16))
    runs = [r for r in runs_of(seq, 5) if 100 < r[0] and r[1] < len(seq) - 100]
    chosen: list[tuple[int, int, str, int]] = []
    for a, b in PLANT_CLASSES:
        cands = [r for r in runs if a <= r[1] - r[0] + 1 <= b
                 and all(abs(r[0] - c[0]) >= PLANT_SPACING for c in chosen)]
        if cands:
            lo, hi, base = rng.choice(cands)
            chosen.append((lo, hi, base, rng.choice((1, -1))))
    return chosen


def plant(seq: str, plants) -> str:
    out = seq
    for lo, hi, base, delta in sorted(plants, reverse=True):     # right to left: no shifts
        out = out[:hi + 1] + base + out[hi + 1:] if delta > 0 else out[:hi] + out[hi + 1:]
    return out


# --- one sample --------------------------------------------------------------------------
def trimmed_reads(raw_dir: Path, dest: Path) -> Path:
    from validation_engine.fastq import iter_records, write_record
    with open(dest, "w", encoding="utf-8") as out:
        for f in sorted(raw_dir.glob("*.fastq*")):
            for rec in iter_records(f):
                if rec.mean_quality >= MIN_QUALITY:
                    write_record(out, rec)
    return dest


def final_of(run: Path, fc: str, bc: str) -> Path | None:
    from validation_engine.benchmark import _find_our_final
    for d in (run / f"out_{fc}_default", run / f"out_{fc}_default" / "barcodes"):
        p = _find_our_final(d, bc)
        if p is not None and p.exists():
            return p
    return None


def one(job: dict) -> list[dict]:
    from validation_engine.benchmark import exact_match
    t0 = time.process_time()
    chem, fc, bc = job["chem"], job["fc"], job["bc"]
    work = Path(tempfile.mkdtemp(prefix=f"{chem}_{fc}_{bc}_", dir=job["scratch"]))
    try:
        seq = read_fasta(Path(job["final"]))
        design = read_fasta(Path(job["design"]))
        exact = exact_match(seq, design)
        if exact and job.get("wrong_only"):
            return []
        reads = trimmed_reads(Path(job["raw"]), work / "reads.fastq")
        base = {"chem": chem, "fc": fc, "bc": bc, "exact": exact, "length": len(seq),
                "design_length": len(design), "tag": job.get("tag", "")}
        out = []
        stretches, rows = measure(seq, reads, work / "orig")
        add_truth(stretches, seq, design)
        out.append(dict(base, kind="delivered", plants=[], stretches=stretches,
                        engine_rows=rows))
        if exact and not job.get("no_plant"):
            plants = choose_plants(seq, f"hp-{chem}-{fc}-{bc}")
            if plants:
                pseq = plant(seq, plants)
                st, rows = measure(pseq, reads, work / "plant")
                add_truth(st, pseq, design)
                out.append(dict(base, kind="planted", length=len(pseq),
                                plants=[{"lo": lo, "hi": hi, "base": b, "len": hi - lo + 1,
                                         "delta": d} for lo, hi, b, d in plants],
                                stretches=st, engine_rows=rows))
        cpu = round(time.process_time() - t0, 1)
        for o in out:
            o["cpu_s"] = cpu
        return out
    finally:
        shutil.rmtree(work, ignore_errors=True)


def jobs(data: Path, chem: str, run: Path, scratch: Path, flow_cells, barcodes=None) -> list[dict]:
    import csv
    with open(data / "analysis/inputs/sample_sheet.csv", newline="") as fh:
        alias = {r["barcode"]: r["alias"] for r in csv.DictReader(fh)}
    out = []
    for fc in flow_cells:
        for bc in sorted(alias):
            if barcodes and bc not in barcodes:
                continue
            final = final_of(run, fc, bc)
            raw = data / "basecalls" / chem / fc / bc
            if final is None or not raw.is_dir():
                continue
            out.append({"chem": chem, "fc": fc, "bc": bc, "final": str(final), "raw": str(raw),
                        "design": str(data / "analysis/inputs/references/full_reference"
                                      / f"{alias[bc]}.full_reference.fasta"),
                        "scratch": str(scratch)})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--chem", choices=("sup", "hac"), required=True)
    ap.add_argument("--run", type=Path, required=True,
                    help="a run_benchmark.py output folder (out_<flow cell>_default/)")
    ap.add_argument("--out", type=Path, required=True, help="JSON lines, appended (resumable)")
    ap.add_argument("--scratch", type=Path, required=True)
    ap.add_argument("--flow-cell", nargs="*", default=list(FLOW_CELLS))
    ap.add_argument("--barcode", nargs="*")
    ap.add_argument("--tag", default="", help="a label for the set (e.g. the depth tier)")
    ap.add_argument("--wrong-only", action="store_true",
                    help="measure only the sequences that differ from their design, unplanted")
    ap.add_argument("--no-plant", action="store_true", help="measure as delivered only")
    ap.add_argument("-j", type=int, default=4)
    a = ap.parse_args(argv)
    sys.path.insert(0, str(ROOT))
    a.scratch.mkdir(parents=True, exist_ok=True)
    done = set()
    if a.out.exists():
        for ln in open(a.out):
            d = json.loads(ln)
            done.add((d.get("tag", ""), d["chem"], d["fc"], d["bc"]))
    todo = [j for j in jobs(a.data, a.chem, a.run, a.scratch, a.flow_cell, a.barcode)
            if (a.tag, j["chem"], j["fc"], j["bc"]) not in done]
    for j in todo:
        j.update(tag=a.tag, wrong_only=a.wrong_only, no_plant=a.no_plant)
    print(f"{len(todo)} samples to measure", flush=True)
    with ProcessPoolExecutor(max_workers=a.j) as ex, open(a.out, "a") as fh:
        futs = {ex.submit(one, j): j for j in todo}
        for i, f in enumerate(as_completed(futs), 1):
            j = futs[f]
            try:
                for rec in f.result():
                    fh.write(json.dumps(rec) + "\n")
                fh.flush()
                print(f"[{i}/{len(todo)}] {j['chem']} {j['fc']} {j['bc']}", flush=True)
            except Exception as exc:                       # noqa: BLE001
                print(f"[{i}/{len(todo)}] {j['chem']} {j['fc']} {j['bc']} ERROR {exc!r}",
                      flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

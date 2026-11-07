"""Check the engine's own QC against score.py's offline prediction (GitHub #8).

For each sample, the changed support step (``pileup_barcode``) writes its homopolymers.tsv for
the delivered sequence, and for the planted one when the sample was planted, from the same
reads; ``qc.uncertain_homopolymers`` then judges it as QC does. The runs it flags must be the
runs ``score.py`` flags with the rule given (on the run or the stretch two bases wider), for
every run measure.py measured (it leaves out runs within 3 bases of either end).

    python scripts/benchmark/homopolymer/engine_check.py --data $DATA --chem hac \
        --run $RUNS/head_hac --flow-cell FBC27807 --rule 'asym(a=0.7,b=0.9;min4;pad0+2)' -j 6
"""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2]))

import measure as M   # noqa: E402
import score as S     # noqa: E402


def engine_flags(seq: str, reads: Path, work: Path) -> set[int]:
    from validation_engine import qc
    from validation_engine.config import PipelineConfig
    from validation_engine.pipeline import qc_pileup_depth
    from validation_engine.steps import support
    cfg = PipelineConfig()
    work.mkdir(parents=True, exist_ok=True)
    (work / "m.fasta").write_text(f">m\n{seq}\n")
    support.pileup_barcode("m", work / "m.fasta", reads, work / "out",
                           min_mapq=cfg.align_min_mapq, min_identity=cfg.support_min_identity,
                           min_read_frac=cfg.support_min_read_frac, threads=1,
                           max_depth=qc_pileup_depth(cfg.support_max_depth,
                                                     cfg.support_check_depth))
    with open(work / "out" / f"m.{support.HOMOPOLYMER_SUFFIX}", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    rows = [r for r in rows if not qc._at_origin(r, len(seq))]
    return {u.start - 1 for u in qc.uncertain_homopolymers(rows, len(seq))}


def offline_flags(seq: str, reads: Path, work: Path, rule: S.Rule, chem: str) -> set[int]:
    stretches, _ = M.measure(seq, reads, work)
    smp = S.Sample(chem, "", "", "delivered", True, "")
    flagged = set()
    for x in stretches:
        fwd, rev = S._counter(x["fwd"]), S._counter(x["rev"])
        c = fwd + rev
        s = S.Stretch(x["lo"], x["hi"], x["base"], x["run_len"], x["pad"], x["len"], None,
                      c, fwd, rev, sum(c.values()))
        if rule.flags(smp, s, None):
            flagged.add(x["run_lo"])
    return flagged


def one(job: dict) -> list[str]:
    work = Path(tempfile.mkdtemp(prefix="ec_", dir=job["scratch"]))
    try:
        seq = M.read_fasta(Path(job["final"]))
        design = M.read_fasta(Path(job["design"]))
        reads = M.trimmed_reads(Path(job["raw"]), work / "reads.fastq")
        seqs = [("delivered", seq)]
        from validation_engine.benchmark import exact_match
        if exact_match(seq, design):
            plants = M.choose_plants(seq, f"hp-{job['chem']}-{job['fc']}-{job['bc']}")
            if plants:
                seqs.append(("planted", M.plant(seq, plants)))
        out = []
        rule = S.parse_rule(job["rule"])
        for kind, s in seqs:
            inside = {lo for lo, hi, _ in M.runs_of(s)}
            eng = engine_flags(s, reads, work / f"e_{kind}") & inside
            off = offline_flags(s, reads, work / f"o_{kind}", rule, job["chem"])
            out.append(f"{job['chem']} {job['fc']} {job['bc']} {kind}: engine {len(eng)} "
                       f"offline {len(off)} " + ("same" if eng == off else
                                                f"DIFFER engine-only {sorted(eng - off)} "
                                                f"offline-only {sorted(off - eng)}"))
        return out
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--chem", choices=("sup", "hac"), required=True)
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--scratch", type=Path, required=True)
    ap.add_argument("--flow-cell", nargs="*", default=list(M.FLOW_CELLS))
    ap.add_argument("--barcode", nargs="*")
    ap.add_argument("--rule", required=True)
    ap.add_argument("-j", type=int, default=4)
    a = ap.parse_args(argv)
    jobs = M.jobs(a.data, a.chem, a.run, a.scratch, a.flow_cell, a.barcode)
    for j in jobs:
        j["rule"] = a.rule
    differ = 0
    with ProcessPoolExecutor(max_workers=a.j) as ex:
        for lines in ex.map(one, jobs):
            for ln in lines:
                differ += "DIFFER" in ln
                print(ln, flush=True)
    print(f"{differ} sequence(s) differ")
    return 1 if differ else 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Run the regression panel through the real pipeline and compare it with golden.tsv.

CI fakes every tool, so a change to the sequences PlasValidate delivers was caught only by the
384-sample benchmark. This runs about 16 chosen samples (panel.tsv: clean passes, the 7,221 bp
family, clones that differ from their designs, mixtures, second versions, long homopolymers,
hac reads, ELP repeats) with ``python -m validation_engine auto`` and compares each one's
delivered sequence (sha256 of the sequence), verdict, length and reasons with golden.tsv.
It exits 1 if anything changed, naming the sample and what changed.

    python scripts/regression/run_regression.py --out /tmp/pv_regression \\
        [--data <plasmid_2025.04 root>] [--elp <ELP barcode folders>] [--threads 8]
        [--only example] [--record] [--golden PATH] [--installed]

Groups whose reads aren't given are skipped (and said so); the bundled ``example`` group
needs nothing, nor does ``example_aligned``, the same reads aligned to their design and
coordinate-sorted, as an aligned BAM. ``--record`` writes what this run gave into golden.tsv instead of comparing:
do that only in a commit that says why the results changed. Golden values are kept per Medaka
backend (``cpu`` or ``gpu``), which can differ by a base; ``--cpu`` hides the GPU. Run it
before tagging a release and before a redeploy (scripts/redeploy.sh, with
PLASVALIDATE_REGRESSION_DATA set). ``--golden PATH`` reads (or with ``--record`` writes) another
golden file, and ``--installed`` runs the installed package instead of this checkout's, as in
the container image (docs/container.md, "Publishing an image").
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
GOLDEN = HERE / "golden.tsv"
# circle_sha256 is of the circle in a fixed frame, whatever base the delivered sequence starts at
FIELDS = ("group", "barcode", "backend", "verdict", "length", "sha256", "circle_sha256", "reasons")
# --sequence-only: with no pLannotate database the origin of replication isn't found, so the same
# circle is delivered from another base
SEQUENCE_KEYS = ("length", "circle_sha256")
EXAMPLE = REPO / "plasvalidate" / "example_data" / "sample"
# Groups that run another group's reads again with extra options that must change nothing
# delivered: each barcode is compared with that group's golden row (no golden rows of their
# own). m13_FBC24981 is sup_FBC24981 with --primers, the per-commit proof that finding the
# inserts changes no sequence, verdict or reason.
SAME_AS = {"m13_FBC24981": "sup_FBC24981"}
EXTRA_ARGS = {"m13_FBC24981": ["--primers", str(HERE / "m13_primers.tsv")]}


def read_panel(path: Path = HERE / "panel.tsv") -> list[dict]:
    lines = [ln for ln in path.read_text().splitlines() if ln and not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def read_golden(path: Path = GOLDEN) -> dict[tuple, dict]:
    if not path.is_file():
        return {}
    with open(path, newline="") as fh:
        return {(r["group"], r["barcode"], r["backend"]): r
                for r in csv.DictReader(fh, delimiter="\t")}


def source(group: str, data: Path | None, elp: Path | None) -> Path | None:
    """The folder of barcodeNN folders a group's reads are in, or None if not given."""
    group = SAME_AS.get(group, group)
    if group in ("example", "example_aligned"):
        return EXAMPLE
    if group == "elp":
        return elp
    if data is None:
        return None
    calls, flow_cell = group.split("_", 1)
    return data / "basecalls" / calls / flow_cell


def stage(group: str, barcodes: list[str], src: Path, work: Path) -> Path:
    """An input folder holding just this group's panel barcodes (links, not copies)."""
    inp = work / "input" / group
    inp.mkdir(parents=True, exist_ok=True)
    for bc in barcodes:
        link = inp / bc
        if group == "example_aligned":         # the bundled reads as an aligned BAM (1.3.1)
            link.mkdir(exist_ok=True)
            bam = link / f"{bc}.aligned.bam"
            if not bam.exists():
                align_example(src, bc, bam)
            continue
        if group == "example":                 # the bundled set is files, not folders
            link.mkdir(exist_ok=True)
            for f in sorted(src.glob(f"{bc}*.fastq*")):
                target = link / f.name
                if not target.exists():
                    target.symlink_to(f)
            continue
        if not link.exists():
            link.symlink_to(src / bc, target_is_directory=True)
    return inp


def align_example(src: Path, bc: str, out: Path) -> None:
    """The bundled reads aligned to their design with minimap2 (read tags kept, soft clips on
    primary records, hard clips on supplementary ones, its defaults) and coordinate-sorted:
    what a lab's aligned BAM looks like."""
    env = tool_env()
    reads = sorted(src.glob(f"{bc}*.fastq*"))
    design = src / f"{bc}.design.fasta"
    aln = subprocess.run(["minimap2", "-ax", "map-ont", "-y", str(design), *map(str, reads)],
                         capture_output=True, check=True, env=env).stdout
    subprocess.run(["samtools", "sort", "-o", str(out), "-"], input=aln, capture_output=True,
                   check=True, env=env)


def backend() -> str:
    """cpu, unless a GPU is visible to Medaka's torch."""
    if os.environ.get("CUDA_VISIBLE_DEVICES", None) == "":
        return "cpu"
    try:
        out = subprocess.run([sys.executable, "-c", "import torch; print(torch.cuda.is_available())"],
                             capture_output=True, text=True, timeout=120)
        return "gpu" if out.stdout.strip() == "True" else "cpu"
    except (OSError, subprocess.SubprocessError):
        return "cpu"


def results(group: str, run_dir: Path, barcodes: list[str], be: str,
            installed: bool = False) -> list[dict]:
    if not installed:
        sys.path.insert(0, str(REPO))
    from validation_engine.export import _final_fasta
    from validation_engine.steps.reorient import sequence_canonical
    qc = {}
    with open(run_dir / "qc_summary.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            qc[r["barcode"]] = r
    out = []
    for bc in barcodes:
        row = qc.get(bc, {})
        fa = _final_fasta(run_dir / "barcodes" / bc, bc)
        seq = ("".join(ln.strip() for ln in fa.read_text().splitlines()
                       if not ln.startswith(">")).upper() if fa else "")
        reasons = sorted(r.strip() for r in (row.get("reasons") or "").split(";") if r.strip())
        out.append({"group": group, "barcode": bc, "backend": be,
                    "verdict": row.get("verdict", "none"), "length": str(len(seq)),
                    "sha256": hashlib.sha256(seq.encode()).hexdigest() if seq else "none",
                    "circle_sha256": (hashlib.sha256(sequence_canonical(seq)[0].encode()).hexdigest()
                                      if seq else "none"),
                    "reasons": " | ".join(reasons)})
    return out


def compare(got: list[dict], golden: dict[tuple, dict], *,
            keys=("verdict", "length", "sha256", "reasons")) -> list[str]:
    """What changed, one line per sample (nothing when all match)."""
    lines = []
    for r in got:
        g = golden.get((SAME_AS.get(r["group"], r["group"]), r["barcode"], r["backend"]))
        name = f"{r['group']} {r['barcode']}"
        if g is None:
            lines.append(f"{name}: no golden value for the {r['backend']} backend (--record)")
            continue
        changed = [f"{k} {g.get(k)!r} -> {r.get(k)!r}" for k in keys if g.get(k) != r.get(k)]
        if changed:
            lines.append(f"{name}: " + "; ".join(changed))
    return lines


def write_golden(rows: list[dict], path: Path = GOLDEN) -> None:
    keep = {k: v for k, v in read_golden(path).items()}
    for r in rows:
        keep[(r["group"], r["barcode"], r["backend"])] = r
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for key in sorted(keep):
            w.writerow({k: keep[key].get(k, "") for k in FIELDS})


def tool_env() -> dict:
    """The environment with this Python's own bin folder first on PATH. The pipeline runs
    minimap2, Flye, Medaka and the rest by name, and an operator's shell (redeploy.sh on the
    server) has no conda environment active: called by full path, the env's python alone
    found none of them."""
    bindir = os.path.dirname(sys.executable)
    path = os.environ.get("PATH", "")
    return dict(os.environ, PATH=bindir + os.pathsep + path if path else bindir)


def engine_note(cwd: Path) -> str:
    """Which validation_engine the runs load (they run in *cwd*), and its commit."""
    r = subprocess.run([sys.executable, "-c", "import validation_engine; print(validation_engine.__file__)"],
                       cwd=cwd, env=tool_env(), capture_output=True, text=True)
    where = Path(r.stdout.strip()).resolve().parent if r.returncode == 0 else None
    if where is None:
        return "engine: not importable"
    c = subprocess.run(["git", "-C", str(where), "rev-parse", "--short", "HEAD"],
                       capture_output=True, text=True)
    return f"engine: {where} ({c.stdout.strip() or 'not a checkout'})"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, required=True, help="work folder (runs go here)")
    ap.add_argument("--data", type=Path, help="the plasmid_2025.04 root (basecalls/...)")
    ap.add_argument("--elp", type=Path, help="the ELP set's folder of barcodeNN folders")
    ap.add_argument("--only", action="append", help="run only these groups")
    ap.add_argument("--threads", type=int, default=8, help="parallel barcodes (default 8)")
    ap.add_argument("--cpu", action="store_true", help="hide the GPU from Medaka")
    ap.add_argument("--record", action="store_true", help="write golden.tsv instead of comparing")
    ap.add_argument("--golden", type=Path, default=GOLDEN,
                    help="the golden file to compare with or --record into (default: golden.tsv)")
    ap.add_argument("--installed", action="store_true",
                    help="run the installed validation_engine, not this checkout's")
    ap.add_argument("--sequence-only", action="store_true",
                    help="compare the delivered circles only, not verdicts, reasons or the base "
                         "they start at (CI, which has no pLannotate database, so annotates "
                         "nothing and finds no origin to start at)")
    args = ap.parse_args(argv)
    args.out = args.out.resolve()               # the runs start in the repo root
    if args.cpu:
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
    args.out.mkdir(parents=True, exist_ok=True)
    print(engine_note(args.out if args.installed else REPO), flush=True)
    be = backend()
    groups: dict[str, list[str]] = {}
    for row in read_panel():
        groups.setdefault(row["group"], []).append(row["barcode"])
    for group, base in SAME_AS.items():
        if base in groups:
            groups[group] = list(groups[base])
    got, skipped = [], []
    for group, barcodes in groups.items():
        if args.only and group not in args.only:
            continue
        src = source(group, args.data, args.elp)
        if src is None or not src.is_dir():
            skipped.append(group)
            continue
        inp = stage(group, barcodes, src, args.out)
        run_dir = args.out / "runs" / group
        cmd = [sys.executable, "-m", "validation_engine", "-p", str(args.threads), "auto",
               str(inp), "-o", str(run_dir), "--threads", "1", "--no-progress",
               *EXTRA_ARGS.get(group, [])]
        print(f"[{group}] {' '.join(cmd)}", flush=True)
        log = args.out / f"{group}.log"
        with open(log, "w") as fh:
            rc = subprocess.run(cmd, cwd=args.out if args.installed else REPO, stdout=fh,
                                stderr=subprocess.STDOUT, env=tool_env()).returncode
        if rc != 0:
            print(f"[{group}] the run failed (exit {rc}); see {log}")
            return 2
        got += results(group, run_dir, barcodes, be, installed=args.installed)
    if skipped:
        print("not run (no reads given): " + ", ".join(skipped))
    if not got:
        print("nothing was run")
        return 2
    if args.record:
        got = [r for r in got if r["group"] not in SAME_AS]     # they have no rows of their own
        write_golden(got, args.golden)
        print(f"recorded {len(got)} sample(s) ({be}) in {args.golden}")
        return 0
    changes = compare(got, read_golden(args.golden), keys=SEQUENCE_KEYS if args.sequence_only
                      else ("verdict", "length", "sha256", "reasons"))
    for line in changes:
        print("CHANGED " + line)
    print(f"{len(got) - len(changes)} of {len(got)} sample(s) as golden ({be})")
    return 1 if changes else 0


if __name__ == "__main__":
    raise SystemExit(main())

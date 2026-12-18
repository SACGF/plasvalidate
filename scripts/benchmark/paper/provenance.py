#!/usr/bin/env python
"""Build or verify the provenance manifest behind the paper's benchmark numbers.

The manifest says what went in and what came out: the public dataset (name, flow cells,
sequencing run IDs, kit, basecalling models) and the sha256 of its read files; each tool's
version and the command lines that ran it; and the sha256 of every output a number was worked
out from (each final FASTA, QC table, timing file and log paper_numbers.py read), plus paper_numbers.py's
own tables. Paths are kept relative to named roots, so nothing in it names a machine.

usage:
  python scripts/benchmark/paper/provenance.py build  --data <root> --root ms=<dir> [...] \\
      --out <dir> [--reads] [-j 4] [--manifest scripts/benchmark/paper/provenance]
  python scripts/benchmark/paper/provenance.py verify --data <root> --root ms=<dir> [...] \\
      [--reads] [-j 4] [--manifest scripts/benchmark/paper/provenance]

build runs paper_numbers.py's work (writing its tables to --out), hashes every file it read, and
writes <manifest>/manifest.json and <manifest>/files.tsv. --reads also hashes the dataset's
776 read files (44 GB). verify does the same work again and compares: it exits 0 when every
file under the roots given is unchanged and the derived parts of the manifest (dataset,
versions, commits) come out the same, and 1 otherwise. Files under a root that isn't given
are counted as skipped, not failed.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paper_numbers as nm  # noqa: E402

MANIFEST_DIR = HERE / "provenance"
TABLE_FILES = ("numbers.tsv", "per_sample.tsv", "check.txt")
DATASET = {
    "name": "Oxford Nanopore Technologies open dataset plasmid_2025.04",
    "url": "https://epi2me.nanoporetech.com/plasmid_2025.04/",
    "what": "the same 96 plasmid clones on four flow cells, Rapid Barcoding Kit SQK-RBK114-96, R10.4.1, basecalled "
            "with the sup and hac models; Oxford Nanopore's sample sheet, designs (full_reference) and EPI2ME "
            "wf-clone-validation outputs",
}
ELP = {
    "name": "Elastin-like polypeptide (ELP) plasmids from another laboratory",
    "bioproject": "PRJNA1372713",
    "p12": {"run": "SRR36298783", "design_length_bp": 22256},
}
# Versions no run log records, with where they were read.
TOOLS_STATED = {
    "Autocycler": {"version": "0.6.3", "with": {"Canu": "2.3", "Flye": "2.9.6", "miniasm": "0.3",
                                                "Minipolish": "0.2.1", "Raven": "1.8.3"},
                   "evidence": "the conda environment the runs used (conda-meta), checked 4 Nov 2026; the 1.3.5 round used the "
                               "same environment"},
    "PlasCAT pipeline": {"version": "denovo_plasmid_assembly.py recovered from the Software Heritage archive",
                         "with": {"Filtlong": "0.2.1", "rasusa": "0.7.1"},
                         "evidence": "the two conda environments the runs used (conda-meta), checked 4 Nov 2026; "
                                     "Unicycler's version is read from its own log"},
}
# The engine commits the drivers logged, against this repository's public history.
COMMITS = {
    "7ef043b": "PlasValidate 1.3.5: tag v1.3.5 (eed8be8) plus one commit of report wording, with the same engine "
               "code (git describe: v1.3.5-1-g7ef043b). Every PlasValidate run here, 9 to 15 December 2026.",
}
COMMANDS = {
    "PlasValidate (ms/cold_r1..r3 and the hac run, final2/hac)": "python scripts/benchmark/run_benchmark.py "
        "--data <data> --out <run> --preset default --workers 12 (8 with --basecalls hac); for each flow cell it runs: "
        "python -m validation_engine -p 12 auto <data>/basecalls/<sup|hac>/<flow cell> -o <run>/out_<flow "
        "cell>_default --threads 1 --no-progress --flye-max-gb 16",
    "PlasValidate cold-cache timing (ms/cold_r1..r3)": "the same, plus --reports 12 --annotate-cache-root <an empty "
        "folder per run>; the run with the GPU hidden adds CUDA_VISIBLE_DEVICES= (empty)",
    "PlasValidate sizes given (final2/sup_sizes)": "the same with --workers 8 -- --sample-sheet "
        "<the sample sheet with approx_size>",
    "PlasValidate Flye first (rel/sup_flye_first)": "the same with --workers 8 --assembler flye "
        "--fallback-assembler miniasm",
    "PlasValidate low depth (final2/tier_x*)": "the same with --workers 8 and --data <the dataset thinned to about "
        "100x, 50x or 30x>",
    "PlasValidate p12 (final2/p12_4threads)": "python -m validation_engine -p 1 auto <p12 reads> -o p12_4threads "
        "--threads 4 --no-progress",
    "EPI2ME published configuration (ms/epi2me/published)": "NXF_VER=24.10.5 nextflow run "
        "epi2me-labs/wf-clone-validation --fastq <data>/basecalls/sup/<flow cell> --sample_sheet <sheet with "
        "approx_size> --out_dir out -c <12-CPU config> --assembly_tool canu --primers "
        "<data>/analysis/inputs/m13_primers.tsv",
    "EPI2ME default Flye (ms/epi2me/default_flye)": "the same without --assembly_tool and --primers",
    "EPI2ME p12 (epi2me_p12)": "the published configuration with --override_basecaller_cfg "
        "dna_r10.4.1_e8.2_400bps_sup@v4.3.0 -c <4-CPU config> -resume",
    "Autocycler (ms/autocycler)": "per sample, 3 samples at a time on 12 cores, 4 threads each, under /usr/bin/time "
        "-v: autocycler subsample --genome_size <approx_size>; autocycler helper <canu|flye|miniasm|raven> on 4 "
        "subsamples; autocycler compress, cluster, trim and resolve per QC-pass cluster, combine. A stall rule in "
        "the run script (not part of Autocycler) stopped a Flye run silent for 10 min, or a Canu, miniasm or Raven "
        "step past 15 min: 48 jobs in 43 samples, each of which Autocycler completed from its other assemblies.",
    "PlasCAT pipeline (ms/plascat, ms/plascat_u051)": "per sample on 12 cores under /usr/bin/time -v: python "
        "denovo_plasmid_assembly.py -l <reads> -a <alias> -d asm -s <approx_size> -c 1000 -v, which runs "
        "filtlong --max_length 20000 --keep_percent 80, rasusa -c 1000 -g <size>b and unicycler -l <reads> "
        "--keep 0 --no_rotate",
    "Scoring": "validation_engine.benchmark.exact_match (scripts/benchmark/score_design.py, and paper_numbers.py here)",
}


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def hash_all(entries: list[tuple[str, str, str]], roots: dict[str, Path], jobs: int) -> list[tuple]:
    """(role, root, path) -> (role, root, path, bytes, sha256), in parallel."""
    def one(e):
        role, root, rel = e
        p = roots[root] / rel
        return (role, root, rel, p.stat().st_size, sha256_file(p))
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
        return list(ex.map(one, entries))


RUN_ID = re.compile(r"^([0-9a-f]{40})_(SQK-[A-Z0-9-]+)_barcode\d+\.fastq(?:\.gz)?$")


def read_files(data: Path) -> list[str]:
    return sorted(p.relative_to(data).as_posix() for p in (data / "basecalls").glob("*/*/*/*.fastq*"))


def first_header(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        return fh.readline().rstrip("\n")


def dataset_identity(data: Path) -> dict:
    """Flow cells, their sequencing run IDs and kit (from the read file names) and the
    basecalling models (from the reads' RG tags)."""
    out = dict(DATASET)
    cells: dict[str, dict] = {}
    for model_dir in sorted((data / "basecalls").iterdir()):
        if not model_dir.is_dir():
            continue
        for fc_dir in sorted(model_dir.iterdir()):
            if not fc_dir.is_dir():
                continue
            runs, kits, n_bc = set(), set(), 0
            sample = None
            for bc_dir in sorted(fc_dir.glob("barcode*")):
                n_bc += 1
                for f in bc_dir.glob("*.fastq*"):
                    m = RUN_ID.match(f.name)
                    if m:
                        runs.add(m.group(1))
                        kits.add(m.group(2))
                    sample = sample or f
            rg = ""
            if sample is not None:
                m = re.search(r"RG:Z:([0-9a-f]{40})_(\S+)", first_header(sample))
                rg = m.group(2) if m else ""
            c = cells.setdefault(fc_dir.name, {"run_ids": set(), "kits": set(), "models": {}})
            c["run_ids"] |= runs
            c["kits"] |= kits
            c["models"][model_dir.name] = {"basecaller_model": rg, "barcodes": n_bc}
    out["flow_cells"] = {fc: {"run_ids": sorted(c["run_ids"]), "kit": sorted(c["kits"]), "basecalls": c["models"]}
                         for fc, c in sorted(cells.items())}
    sheet = data / "analysis" / "inputs" / "sample_sheet.csv"
    with open(sheet, newline="", encoding="utf-8") as fh:
        out["designs"] = sum(1 for _ in csv.DictReader(fh))
    return out


def pv_versions(roots: dict[str, Path]) -> dict:
    """The engine's commit (from the driver's console log) and the versions its
    provenance.json records, per PlasValidate run."""
    out = {}
    runs = [("ms", r) for r in ("cold_r1", "cold_r2", "cold_r3")]
    runs += [("final2", r) for r in ("sup_r1", "sup_r2", "sup_r3", "hac", "sup_sizes", "hac_sizes",
                                     "tier_x100", "tier_x50", "tier_x30")]
    runs += [("rel", r) for r in ("sup_default_r4", "sup_flye_first")]
    for root, run in runs:
        if root not in roots or not (roots[root] / run).is_dir():
            continue
        seen = set()
        for p in sorted((roots[root] / run).glob("out_*_default/barcodes/*/provenance.json")):
            d = json.loads(p.read_text(encoding="utf-8"))
            seen.add(json.dumps({"plasvalidate": d.get("plasvalidate"), "python": d.get("python"),
                                 "tools": d.get("tools"), "config": d.get("config")}, sort_keys=True))
        commit = ""
        for log in (roots[root] / f"{run}.console.log", roots[root] / run / "run.log"):
            if log.is_file():
                m = re.search(r"START benchmark on (\w+)", log.read_text(encoding="utf-8", errors="replace"))
                if m:
                    commit = m.group(1)
                    break
        out[f"{root}/{run}"] = {"engine_commit": commit, "samples_with_provenance": len(list(
            (roots[root] / run).glob("out_*_default/barcodes/*/provenance.json"))),
            "provenance": [json.loads(s) for s in sorted(seen)]}
    return out


def epi2me_versions(roots: dict[str, Path]) -> dict:
    out = {}
    dirs = []
    if "ms" in roots:
        dirs += sorted((roots["ms"] / "epi2me").glob("*/FBC*"))
    for d in dirs:
        log = d / "nextflow.log"
        if not log.is_file():
            continue
        t = log.read_text(encoding="utf-8", errors="replace")
        nf = re.search(r"N E X T F L O W\s+~\s+version (\S+)", t)
        rev = re.search(r"revision: (\w+)", t)
        wf = re.search(r"wf-clone-validation (v[\w.-]+)", t)
        cont = re.search(r"container\s+: \[(.*?)\]", t)
        out[f"ms/{d.relative_to(roots['ms']).as_posix()}"] = {
            "nextflow": nf.group(1) if nf else "", "revision": rev.group(1) if rev else "",
            "workflow": wf.group(1) if wf else "",
            "containers": sorted(c.split(":", 1)[1] for c in cont.group(1).split(", ")) if cont else []}
    return out


def unicycler_versions(roots: dict[str, Path]) -> dict:
    out = {}
    if "ms" not in roots:
        return out
    for folder in ("plascat", "plascat_u051"):
        found = set()
        for log in sorted((roots["ms"] / folder / "sup").glob("FBC*/barcode*/asm/unicycler.log")):
            m = re.search(r"Unicycler version: (v[\d.]+)", log.read_text(encoding="utf-8", errors="replace"))
            if m:
                found.add(m.group(1))
        if found:
            out[f"ms/{folder}"] = sorted(found)
    return out


def derived(roots: dict[str, Path]) -> dict:
    """The parts of the manifest worked out from the files (compared by verify)."""
    return {"dataset": dataset_identity(roots["data"]),
            "plasvalidate_runs": pv_versions(roots),
            "epi2me_runs": epi2me_versions(roots),
            "unicycler": unicycler_versions(roots)}


def collect(roots: dict[str, Path], out: Path, with_reads: bool) -> tuple[list, object]:
    """Run paper_numbers.py's work; list every file to hash, by role."""
    ctx = nm.run({k: v for k, v in roots.items() if k != "tables"})
    out.mkdir(parents=True, exist_ok=True)
    nm.write_tsv(out / "numbers.tsv", ["id", "value", "exact_value", "what", "source"], ctx.numbers)
    nm.write_tsv(out / "per_sample.tsv", ["run", "flow_cell", "barcode", "in_376", "length", "sequence_sha256_16",
                                          "exact", "verdict"], ctx.samples)
    entries = [("input" if root == "data" and rel.startswith("analysis/inputs/") else "output feeding a number",
                root, rel)
               for root, rel in sorted(ctx.inp.used)]
    extra = ["analysis/inputs/m13_primers.tsv"]
    have = {(r, p) for _, r, p in entries}
    entries += [("input", "data", rel) for rel in extra
                if ("data", rel) not in have and (roots["data"] / rel).is_file()]
    if with_reads:
        entries += [("reads", "data", rel) for rel in read_files(roots["data"])]
    lines, ok, bad, absent = nm.check({n[0]: n[1] for n in ctx.numbers}, nm.load_expected(HERE / "expected.tsv"))
    (out / "check.txt").write_text("\n".join(lines + ["", f"{ok} match, {bad} differ, {absent} not worked out "
                                                        f"(of {ok + bad + absent} quoted numbers)"]) + "\n",
                                   encoding="utf-8")
    entries += [("paper_numbers.py result", "tables", name) for name in TABLE_FILES]
    return entries, ctx


def write_manifest(mdir: Path, rows: list[tuple], info: dict, notes: list[str]) -> None:
    mdir.mkdir(parents=True, exist_ok=True)
    with open(mdir / "files.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["role", "root", "path", "bytes", "sha256"])
        w.writerows(sorted(rows, key=lambda r: (r[1], r[2])))
    files_sha = sha256_file(mdir / "files.tsv")
    counts: dict[str, int] = {}
    for r in rows:
        counts[f"{r[1]}: {r[0]}"] = counts.get(f"{r[1]}: {r[0]}", 0) + 1
    manifest = {
        "what": "Provenance of the benchmark numbers in the PlasValidate paper (scripts/benchmark/paper/README.md)",
        "roots": {**nm.ROOTS, "tables": "paper_numbers.py's own tables"},
        "elp": ELP,
        **info,
        "commits": COMMITS,
        "tools_stated": TOOLS_STATED,
        "commands": COMMANDS,
        "files": {"table": "files.tsv", "sha256": files_sha, "counts": dict(sorted(counts.items()))},
        "notes": notes,
    }
    (mdir / "manifest.json").write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def load_files(mdir: Path) -> list[dict]:
    with open(mdir / "files.tsv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def to_check(old: list[dict], roots: dict[str, Path], with_reads: bool) -> tuple[list[dict], list[dict]]:
    """Which manifest files verify can check: those under a root that was given (the read files
    only with --reads, numbers.py's tables only when every root the manifest names is given,
    as with fewer roots it works out fewer numbers). Returns (checked, skipped)."""
    named = {e["root"] for e in old} - {"tables"}
    all_given = named <= set(roots)
    checked, skipped = [], []
    for e in old:
        ok = e["root"] in roots and (e["role"] != "reads" or with_reads) and (e["root"] != "tables" or all_given)
        (checked if ok else skipped).append(e)
    return checked, skipped


def compare(checked: list[dict], now: dict[tuple[str, str], tuple], read_now: set) -> tuple[dict, list[str]]:
    """Each manifest file against its file now (*now*: (root, path) -> hashed row, absent when
    the file is gone), and the files read now that the manifest doesn't list."""
    tally = {"ok": 0, "changed": 0, "missing": 0}
    problems = []
    for e in checked:
        got = now.get((e["root"], e["path"]))
        if got is None:
            tally["missing"] += 1
            problems.append(f"missing  {e['root']}/{e['path']}")
        elif (str(got[3]), got[4]) != (str(e["bytes"]), e["sha256"]):
            tally["changed"] += 1
            problems.append(f"changed  {e['root']}/{e['path']}")
        else:
            tally["ok"] += 1
    listed = {(e["root"], e["path"]) for e in checked}
    for key in sorted(read_now - listed):
        problems.append(f"new      {key[0]}/{key[1]} (read now, not in the manifest)")
        tally["changed"] += 1
    return tally, problems


def same_for_roots(recorded: dict, now: dict, roots: dict, part: str) -> bool:
    """A derived part of the manifest against the same worked out now, over the roots given:
    the per-run parts are keyed '<root>/<run>', so runs under a root not given are left out."""
    if part == "dataset":
        return recorded == now
    keep = lambda d: {k: v for k, v in d.items() if k.split("/", 1)[0] in roots}   # noqa: E731
    return keep(recorded) == keep(now)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("action", choices=("build", "verify"))
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--root", action="append", default=[], metavar="NAME=DIR")
    ap.add_argument("--out", type=Path, help="where paper_numbers.py's tables go (default: a folder beside the manifest "
                                             "for build, a temporary folder for verify)")
    ap.add_argument("--manifest", type=Path, default=MANIFEST_DIR, help="default: %(default)s")
    ap.add_argument("--reads", action="store_true", help="also hash the 776 read files (44 GB)")
    ap.add_argument("-j", "--jobs", type=int, default=4, help="files hashed at once (default: %(default)s)")
    a = ap.parse_args(argv)
    roots = nm.parse_roots(a.root)
    roots["data"] = a.data
    for name, p in roots.items():
        if not p.is_dir():
            ap.error(f"--root {name}: not a directory: {p}")
    import tempfile
    tmp = None
    out = a.out
    if out is None:
        if a.action == "build":
            out = a.manifest.parent / "tables"
        else:
            tmp = tempfile.TemporaryDirectory(prefix="pv_provenance_")
            out = Path(tmp.name)
    roots["tables"] = out
    entries, ctx = collect(roots, out, a.reads and a.action == "build")
    info = derived(roots)
    if a.action == "build":
        rows = hash_all(entries, roots, a.jobs)
        write_manifest(a.manifest, rows, info, ctx.notes)
        print(f"{len(rows)} files hashed -> {a.manifest / 'files.tsv'}; manifest {a.manifest / 'manifest.json'}")
        return 0
    old = load_files(a.manifest)
    checked, skipped = to_check(old, roots, a.reads)
    present = [(e["role"], e["root"], e["path"]) for e in checked if (roots[e["root"]] / e["path"]).is_file()]
    now = {(r[1], r[2]): r for r in hash_all(present, roots, a.jobs)}
    listed_roots = {e["root"] for e in checked}
    read_now = {(r, p) for role, r, p in entries if r in listed_roots and r != "tables" and role != "reads"}
    tally, problems = compare(checked, now, read_now)
    tally["skipped"] = len(skipped)
    manifest = json.loads((a.manifest / "manifest.json").read_text(encoding="utf-8"))
    for part in ("dataset", "plasvalidate_runs", "epi2me_runs", "unicycler"):
        if not same_for_roots(manifest.get(part, {}), json.loads(json.dumps(info[part])), roots, part):
            problems.append(f"changed  manifest.json: {part}")
            tally["changed"] += 1
    if sha256_file(a.manifest / "files.tsv") != manifest["files"]["sha256"]:
        problems.append("changed  files.tsv no longer matches the sha256 manifest.json records for it")
        tally["changed"] += 1
    for p in problems:
        print(p)
    print(", ".join(f"{v} {k}" for k, v in tally.items()))
    if tmp is not None:
        tmp.cleanup()
    return 1 if tally["changed"] or tally["missing"] else 0


if __name__ == "__main__":
    sys.exit(main())

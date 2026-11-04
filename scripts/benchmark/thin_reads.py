#!/usr/bin/env python
"""Thin the plasmid_2025.04 reads to fixed depths, the same way every time.

For each barcode every read gets a key: the first 8 bytes of
``sha256(f"{seed}:{flow cell}:{barcode}:{read id}")``. Reads up to ``--max-read-multiple``
times the barcode's size (4, the engine's ``max_read_multiple``) are taken in key order until
their bases reach the tier's depth times the size; the key of the read that reaches it is the
tier's cut-off. Every read with a key at or below the cut-off is kept, longer reads included
(they don't count towards the depth), in the order of the input files, headers intact. So:

- the tiers are nested (a read in the 30x tier is in the 50x tier);
- the output doesn't depend on ``-j``, nor on how the reads are split into files, as long as
  the files sort into the same read order;
- one very long read can't make up a tier on its own, as one 580 kb read did in the old tiers.

A barcode with fewer bases than a tier asks for keeps every read in that tier.

The output, under ``--out``:

    xNN/basecalls/<model>/<flow cell>/<barcode>/reads.fastq.gz   (gzip with mtime 0)
    xNN/analysis -> the dataset's analysis/ (sheet, designs, EPI2ME's outputs)
    designs_by_barcode/<barcode>.fasta -> the dataset's <alias>.full_reference.fasta
    manifest.tsv                                     one row per tier, flow cell and barcode

usage:
  python scripts/benchmark/thin_reads.py --data ONT_DATA --out OUT
         [--tiers 100,60,50,40,30,24,15] [--flow-cell FBC24981 ...] [--basecalls sup]
         [--seed 20261104] [--max-read-multiple 4] [-j 8] [--check]

``--check`` rebuilds every tier in memory and compares it with the manifest and the files
already written; it exits 1 on any difference.
"""

from __future__ import annotations

import argparse
import csv
import glob
import gzip
import hashlib
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

DEFAULT_TIERS = (100, 60, 50, 40, 30, 24, 15)
DEFAULT_SEED = 20261104
FLOW_CELLS = ("FBC24981", "FBC27737", "FBC27807", "FBC27848")
MAX_KEY = (1 << 64) - 1
MANIFEST_COLUMNS = ("tier", "flow_cell", "barcode", "size", "reads_in", "reads_kept",
                    "bases_kept", "depth", "long_reads_kept", "cutoff", "sha256")
GZIP_LEVEL = 6


def read_key(seed: int, fc: str, barcode: str, read_id: str) -> int:
    """The read's place in the draw: the first 8 bytes of a sha256, as an integer."""
    h = hashlib.sha256(f"{seed}:{fc}:{barcode}:{read_id}".encode()).digest()
    return int.from_bytes(h[:8], "big")


def read_files(folder: Path) -> list[Path]:
    """The barcode's FASTQ files in the order they are read: sorted by name."""
    return sorted(Path(p) for p in glob.glob(str(folder / "*"))
                  if p.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")))


def records(files: list[Path]):
    """``(header line, sequence line, plus line, quality line)`` for every read, in order."""
    for f in files:
        op = gzip.open if f.name.endswith(".gz") else open
        with op(f, "rt", encoding="latin-1", newline="") as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                s, p, q = fh.readline(), fh.readline(), fh.readline()
                if not q:
                    raise ValueError(f"{f}: truncated record after {h.strip()!r}")
                yield h, s, p, q


def _read_id(header: str) -> str:
    return header[1:].split(None, 1)[0] if len(header) > 1 else ""


def cutoffs(keyed: list[tuple[int, int]], size: int, tiers, max_multiple: float) -> dict:
    """``{tier: cut-off key}`` from ``(key, length)`` of every read. Only reads up to
    *max_multiple* x *size* count towards the target (0 = every read counts)."""
    limit = max_multiple * size if max_multiple and max_multiple > 0 else None
    eligible = sorted((k, n) for k, n in keyed if limit is None or n <= limit)
    out = {}
    for tier in tiers:
        target = tier * size
        got, cut = 0, MAX_KEY
        for k, n in eligible:
            got += n
            if got >= target:
                cut = k
                break
        out[tier] = cut
    return out


def thin_barcode(job: dict) -> list[dict]:
    """Every tier for one barcode. Writes the files unless ``job["check"]``; returns the
    manifest rows (with the sha256 of each tier's uncompressed FASTQ)."""
    fc, bc, size = job["fc"], job["barcode"], job["size"]
    files = read_files(Path(job["reads"]))
    seed, tiers = job["seed"], job["tiers"]
    keyed = [(read_key(seed, fc, bc, _read_id(h)), len(s.rstrip("\r\n")))
             for h, s, _p, _q in records(files)]
    cuts = cutoffs(keyed, size, tiers, job["max_multiple"])
    limit = job["max_multiple"] * size if job["max_multiple"] > 0 else None
    stats = {t: {"reads": 0, "bases": 0, "counted": 0, "long": 0} for t in tiers}
    hashes = {t: hashlib.sha256() for t in tiers}
    outs = {}
    if not job["check"]:
        for t in tiers:
            d = Path(job["out"]) / f"x{t}" / "basecalls" / job["model"] / fc / bc
            d.mkdir(parents=True, exist_ok=True)
            tmp = d / "reads.fastq.gz.tmp"
            raw = open(tmp, "wb")
            outs[t] = (raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw,
                                          compresslevel=GZIP_LEVEL, mtime=0), tmp)
    for i, rec in enumerate(records(files)):
        key, n = keyed[i]
        data = "".join(rec).encode("latin-1")
        for t in tiers:
            if key > cuts[t]:
                continue
            st = stats[t]
            st["reads"] += 1
            st["bases"] += n
            if limit is not None and n > limit:
                st["long"] += 1
            else:
                st["counted"] += n
            hashes[t].update(data)
            if outs:
                outs[t][1].write(data)
    rows = []
    for t in tiers:
        if outs:
            raw, gz, tmp = outs[t]
            gz.close()
            raw.close()
            os.replace(tmp, tmp.with_suffix(""))
        st = stats[t]
        rows.append({"tier": t, "flow_cell": fc, "barcode": bc, "size": size,
                     "reads_in": len(keyed), "reads_kept": st["reads"],
                     "bases_kept": st["bases"], "depth": f"{st['counted'] / size:.1f}",
                     "long_reads_kept": st["long"],
                     "cutoff": "all" if cuts[t] == MAX_KEY else f"{cuts[t]:016x}",
                     "sha256": hashes[t].hexdigest()})
    return rows


def sizes_from_sheet(sheet: Path) -> dict[str, tuple[str, int]]:
    """``{barcode: (alias, approx_size)}`` from the EPI2ME sample sheet."""
    out = {}
    with open(sheet, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[r["barcode"]] = (r["alias"], int(float(r["approx_size"])))
    return out


def _link(target: Path, link: Path) -> None:
    if link.is_symlink() or link.exists():
        if link.is_symlink() and Path(os.readlink(link)) == target:
            return
        link.unlink()
    link.symlink_to(target)


def write_manifest(path: Path, rows: list[dict]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(MANIFEST_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in MANIFEST_COLUMNS) + "\n")


def read_manifest(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sort_key(r: dict):
    return (-int(r["tier"]), r["flow_cell"], r["barcode"])


def _file_sha(path: Path) -> str:
    h = hashlib.sha256()
    with gzip.open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", type=Path, required=True, help="plasmid_2025.04 dataset root")
    ap.add_argument("--out", type=Path, required=True, help="where the tiers go")
    ap.add_argument("--tiers", default=",".join(map(str, DEFAULT_TIERS)),
                    help="depths, x the barcode's size (default: %(default)s)")
    ap.add_argument("--flow-cell", action="append", dest="flow_cells",
                    help=f"repeatable (default: all four: {' '.join(FLOW_CELLS)})")
    ap.add_argument("--basecalls", default="sup", help="basecalling model (default: sup)")
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED, help="default: %(default)s")
    ap.add_argument("--max-read-multiple", type=float, default=4.0,
                    help="reads longer than this x the size don't count towards the depth "
                         "(default: %(default)s, the engine's max_read_multiple; 0 = all count)")
    ap.add_argument("-j", "--jobs", type=int, default=1, help="processes (default: 1)")
    ap.add_argument("--check", action="store_true",
                    help="rebuild in memory and compare with the manifest and the files")
    a = ap.parse_args(argv)
    tiers = sorted({int(x) for x in a.tiers.split(",") if x.strip()}, reverse=True)
    if not tiers or min(tiers) <= 0:
        ap.error("--tiers needs positive depths")
    analysis = (a.data / "analysis").resolve()
    sheet = analysis / "inputs" / "sample_sheet.csv"
    refs = analysis / "inputs" / "references" / "full_reference"
    if not sheet.is_file():
        ap.error(f"no sample sheet at {sheet}")
    sizes = sizes_from_sheet(sheet)
    jobs = []
    for fc in a.flow_cells or FLOW_CELLS:
        root = a.data / "basecalls" / a.basecalls / fc
        if not root.is_dir():
            ap.error(f"no reads at {root}")
        for d in sorted(p for p in root.iterdir() if p.is_dir()):
            if d.name not in sizes:
                continue                     # unclassified, or a barcode not in the sheet
            jobs.append({"fc": fc, "barcode": d.name, "size": sizes[d.name][1],
                         "reads": str(d), "seed": a.seed, "tiers": tiers,
                         "max_multiple": a.max_read_multiple, "out": str(a.out),
                         "model": a.basecalls, "check": a.check})
    with ProcessPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        rows = [r for rs in ex.map(thin_barcode, jobs) for r in rs]
    rows.sort(key=_sort_key)
    manifest = a.out / "manifest.tsv"
    if a.check:
        if not manifest.is_file():
            print(f"check: no manifest at {manifest}", file=sys.stderr)
            return 1
        want = {(r["tier"], r["flow_cell"], r["barcode"]): r for r in read_manifest(manifest)}
        bad = 0
        for r in rows:
            k = (str(r["tier"]), r["flow_cell"], r["barcode"])
            old = want.pop(k, None)
            if old is None or any(str(r[c]) != old[c] for c in MANIFEST_COLUMNS):
                print(f"check: {'/'.join(k)} differs from the manifest", file=sys.stderr)
                bad += 1
                continue
            f = (a.out / f"x{r['tier']}" / "basecalls" / a.basecalls / r["flow_cell"]
                 / r["barcode"] / "reads.fastq.gz")
            if not f.is_file() or _file_sha(f) != r["sha256"]:
                print(f"check: {f} differs from the manifest", file=sys.stderr)
                bad += 1
        for k in want:
            if k[1] in (a.flow_cells or FLOW_CELLS) and int(k[0]) in tiers:
                print(f"check: {'/'.join(k)} is in the manifest but was not rebuilt",
                      file=sys.stderr)
                bad += 1
        print(f"check: {len(rows) - bad} of {len(rows)} barcode-tiers match"
              + ("" if not bad else f", {bad} differ"))
        return 1 if bad else 0
    a.out.mkdir(parents=True, exist_ok=True)
    for t in tiers:
        (a.out / f"x{t}").mkdir(exist_ok=True)
        _link(analysis, a.out / f"x{t}" / "analysis")
    designs = a.out / "designs_by_barcode"
    designs.mkdir(exist_ok=True)
    for bc, (alias, _size) in sorted(sizes.items()):
        ref = refs / f"{alias}.full_reference.fasta"
        if ref.is_file():
            _link(ref, designs / f"{bc}.fasta")
    if manifest.is_file():                   # keep the rows of flow cells not rebuilt now
        done = {(str(r["tier"]), r["flow_cell"], r["barcode"]) for r in rows}
        rows += [r for r in read_manifest(manifest)
                 if (r["tier"], r["flow_cell"], r["barcode"]) not in done]
        rows.sort(key=_sort_key)
    write_manifest(manifest, rows)
    print(f"wrote {len(jobs)} barcodes x {len(tiers)} tiers to {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

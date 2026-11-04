#!/usr/bin/env python3
"""Copy the files a `local` image build bakes in, from a conda environment, and check them.

A release image is built with ``--build-arg ASSETS=local --build-context plv_vendor=<dir>``,
so the build fetches nothing from GitHub: Medaka's models and pLannotate's databases come from
<dir>, which this script fills from an environment that already has them:

    python packaging/docker/vendor_assets.py --env <conda env prefix> --out <dir>

It copies every file named in ``assets.sha256`` (beside this script) into <dir> (``medaka/``
and ``plannotate/``), then checks each copy against ``assets.sha256`` and each database file
against pLannotate's own ``database-manifest.json``. It exits 1, naming the file, on any
missing file or any mismatch, and 0 when <dir> is ready. ``--check`` only checks <dir>.

A ``# pending`` line in ``assets.sha256`` names a model whose hash was never taken (the file
had not been fetched where the others were): it exits 1 while any is pending. Once the model
is installed (``validation-engine models fetch --set default``, with network approval),
``--record`` copies it, writes its sha256 into ``assets.sha256`` in place of the pending line,
and goes on as usual. Commit the changed ``assets.sha256`` with the reason.
"""

from __future__ import annotations

import argparse
import glob
import hashlib
import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ASSETS = HERE / "assets.sha256"


_PENDING = "# pending"


def read_assets(path: Path = ASSETS) -> dict[str, str]:
    """``{relative path: sha256}`` from a sha256sum file (comment lines skipped)."""
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        digest, name = line.split(None, 1)
        out[name.strip().lstrip("*")] = digest
    return out


def read_pending(path: Path = ASSETS) -> list[str]:
    """The files named on ``# pending`` lines: in the set, their hash not yet recorded."""
    return [line[len(_PENDING):].strip() for line in path.read_text(encoding="utf-8").splitlines()
            if line.startswith(_PENDING)]


def record(path: Path, rel: str, digest: str) -> None:
    """Replace *rel*'s pending line in *path* with its hash, in place."""
    lines = path.read_text(encoding="utf-8").splitlines()
    lines = [f"{digest}  {rel}" if ln.startswith(_PENDING) and ln[len(_PENDING):].strip() == rel
             else ln for ln in lines]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def site_packages(env: Path) -> Path:
    found = sorted(glob.glob(str(env / "lib" / "python3*" / "site-packages")))
    if not found:
        raise FileNotFoundError(f"no lib/python3*/site-packages under {env}")
    return Path(found[-1])


def source_of(sp: Path, rel: str) -> Path:
    """Where *rel* (``medaka/<file>`` or ``plannotate/<file>``) lives in an environment."""
    top, rest = rel.split("/", 1)
    if top == "medaka":
        return sp / "medaka" / "data" / rest
    if top == "plannotate":
        return sp / "plannotate" / "data" / rest
    raise ValueError(f"unexpected asset path {rel}")


def check(out: Path, assets: dict[str, str]) -> list[str]:
    """Every problem with <out>: a file missing, or not matching assets.sha256 or
    pLannotate's manifest."""
    problems = []
    for rel, digest in sorted(assets.items()):
        f = out / rel
        if not f.is_file():
            problems.append(f"{rel}: missing")
        elif sha256(f) != digest:
            problems.append(f"{rel}: sha256 differs from assets.sha256")
    manifest = out / "plannotate" / "database-manifest.json"
    if manifest.is_file():
        try:
            files = json.loads(manifest.read_text(encoding="utf-8"))["files"]
        except (ValueError, KeyError, TypeError):
            problems.append("plannotate/database-manifest.json: unreadable")
            files = {}
        for rel, entry in sorted(files.items()):
            f = out / "plannotate" / rel
            if f"plannotate/{rel}" not in assets:
                problems.append(f"plannotate/{rel}: in pLannotate's manifest, "
                                f"not in assets.sha256")
            elif f.is_file() and sha256(f) != entry.get("sha256"):
                problems.append(f"plannotate/{rel}: sha256 differs from pLannotate's manifest")
    return problems


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--env", type=Path, help="the conda environment to copy from")
    ap.add_argument("--out", type=Path, required=True, help="the vendor folder")
    ap.add_argument("--assets", type=Path, default=ASSETS, help="default: %(default)s")
    ap.add_argument("--check", action="store_true", help="only check --out")
    ap.add_argument("--record", action="store_true",
                    help="take the hash of each pending model from --env and write it into "
                         "the assets file")
    a = ap.parse_args(argv)
    if a.record:
        if a.env is None:
            ap.error("--record needs --env")
        sp = site_packages(a.env)
        for rel in read_pending(a.assets):
            src = source_of(sp, rel)
            if not src.is_file():
                print(f"vendor: {rel}: still not in {a.env}; fetch it first "
                      f"(validation-engine models fetch --set default)", file=sys.stderr)
                return 1
            record(a.assets, rel, sha256(src))
            print(f"vendor: recorded {rel}")
    assets = read_assets(a.assets)
    pending = read_pending(a.assets)
    if pending:
        for rel in pending:
            print(f"vendor: {rel}: pending, its sha256 not yet recorded", file=sys.stderr)
        print("vendor: fetch the models with network approval (validation-engine models fetch "
              "--set default), then run this again with --record", file=sys.stderr)
        return 1
    if not a.check:
        if a.env is None:
            ap.error("--env is needed unless --check")
        sp = site_packages(a.env)
        for rel in sorted(assets):
            src = source_of(sp, rel)
            if not src.is_file():
                print(f"vendor: {rel}: not in {a.env} ({src.name} missing)", file=sys.stderr)
                return 1
            dst = a.out / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
    problems = check(a.out, assets)
    for p in problems:
        print(f"vendor: {p}", file=sys.stderr)
    if problems:
        return 1
    print(f"vendor: {len(assets)} files in {a.out} match assets.sha256")
    return 0


if __name__ == "__main__":
    sys.exit(main())

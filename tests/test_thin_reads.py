"""scripts/benchmark/thin_reads.py: the depth tiers remade the same way every time (K1).

Pins the read key, that the tiers nest, that the output doesn't depend on -j or on how the
reads are split into files, the 4x read cap, a barcode too short for its tier, byte-stable
gzip output and --check.

Run:  python -m unittest tests.test_thin_reads -v
"""

from __future__ import annotations

import contextlib
import gzip
import hashlib
import io
import importlib.util
import random
import sys
import unittest
from pathlib import Path

from tests._support import temp_dir

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "benchmark" / "thin_reads.py"


def _load():
    spec = importlib.util.spec_from_file_location("thin_reads", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["thin_reads"] = mod
    spec.loader.exec_module(mod)
    return mod


tr = _load()
SIZE = 1000


def _main(args: list[str]) -> int:
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return tr.main(args)


def _reads(bc: str, n: int, rng: random.Random, long_every: int = 0) -> list[str]:
    out = []
    for i in range(n):
        length = rng.randint(200, 1500)
        if long_every and i % long_every == 0:
            length = SIZE * 5                       # over the 4x cap
        seq = "".join(rng.choice("ACGT") for _ in range(length))
        out.append(f"@{bc}_read{i:04d} runid=x model_version_id=dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
                   f"\n{seq}\n+\n{'5' * length}\n")
    return out


def _dataset(test, split: bool = False, short: bool = False) -> Path:
    root = temp_dir(test)
    inputs = root / "analysis" / "inputs"
    refs = inputs / "references" / "full_reference"
    refs.mkdir(parents=True)
    rows = ["alias,barcode,approx_size,insert_reference,full_reference"]
    rng = random.Random(5)
    for bc, alias in (("barcode01", "sample_01"), ("barcode02", "sample_02")):
        rows.append(f"{alias},{bc},{SIZE},,")
        (refs / f"{alias}.full_reference.fasta").write_text(f">{alias}\n{'ACGT' * 250}\n")
        n = 30 if (short and bc == "barcode02") else 300
        reads = _reads(bc, n, rng, long_every=50)
        d = root / "basecalls" / "sup" / "FBC00001" / bc
        d.mkdir(parents=True)
        parts = [reads[: n // 3], reads[n // 3:]] if split else [reads]
        for i, part in enumerate(parts):
            with gzip.open(d / f"chunk_{i}.fastq.gz", "wt") as fh:
                fh.write("".join(part))
    (inputs / "sample_sheet.csv").write_text("\n".join(rows) + "\n")
    return root


def _run(test, data: Path, *extra: str) -> Path:
    out = temp_dir(test)
    rc = _main(["--data", str(data), "--out", str(out), "--flow-cell", "FBC00001",
                  "--tiers", "40,20,10", *extra])
    test.assertEqual(rc, 0)
    return out


def _names(path: Path) -> list[str]:
    with gzip.open(path, "rt") as fh:
        return [ln.split()[0] for i, ln in enumerate(fh) if i % 4 == 0]


def _tier(out: Path, tier: int, bc: str = "barcode01") -> Path:
    return out / f"x{tier}" / "basecalls" / "sup" / "FBC00001" / bc / "reads.fastq.gz"


def _manifest(out: Path) -> dict:
    return {(r["tier"], r["barcode"]): r for r in tr.read_manifest(out / "manifest.tsv")}


class ThinReadsTest(unittest.TestCase):

    def test_key_is_the_first_8_bytes_of_the_sha256(self):
        h = hashlib.sha256(b"20261104:FBC24981:barcode01:abc").digest()
        self.assertEqual(tr.read_key(20261104, "FBC24981", "barcode01", "abc"),
                         int.from_bytes(h[:8], "big"))

    def test_tiers_nest_and_keep_input_order(self):
        out = _run(self, _dataset(self))
        n40, n20, n10 = (_names(_tier(out, t)) for t in (40, 20, 10))
        self.assertTrue(set(n10) < set(n20) < set(n40))
        order = {n: i for i, n in enumerate(n40)}
        self.assertEqual(n20, sorted(n20, key=order.get))
        m = _manifest(out)
        for t in (40, 20, 10):
            depth = float(m[(str(t), "barcode01")]["depth"])
            self.assertGreaterEqual(depth, t)
            self.assertLess(depth, t + 1.6)           # stops at the first read past the target

    def test_same_output_for_one_or_four_processes_and_split_files(self):
        data = _dataset(self)
        a = _run(self, data, "-j", "1")
        b = _run(self, data, "-j", "4")
        c = _run(self, _dataset(self, split=True), "-j", "2")
        for t in (40, 20, 10):
            for bc in ("barcode01", "barcode02"):
                self.assertEqual(_tier(a, t, bc).read_bytes(), _tier(b, t, bc).read_bytes())
                self.assertEqual(_tier(a, t, bc).read_bytes(), _tier(c, t, bc).read_bytes())
        self.assertEqual((a / "manifest.tsv").read_text(), (b / "manifest.tsv").read_text())
        self.assertEqual((a / "manifest.tsv").read_text(), (c / "manifest.tsv").read_text())

    def test_reads_over_four_times_the_size_do_not_count(self):
        out = _run(self, _dataset(self))
        m = _manifest(out)
        row = m[("40", "barcode01")]
        long_kept = int(row["long_reads_kept"])
        self.assertGreater(long_kept, 0)
        counted = int(row["bases_kept"]) - long_kept * SIZE * 5
        self.assertEqual(row["depth"], f"{counted / SIZE:.1f}")
        # with no cap the long reads count, and the same depth needs fewer reads
        nocap = _run(self, _dataset(self), "--max-read-multiple", "0")
        self.assertLess(int(_manifest(nocap)[("40", "barcode01")]["reads_kept"]),
                        int(row["reads_kept"]))

    def test_a_barcode_short_of_the_tier_keeps_every_read(self):
        out = _run(self, _dataset(self, short=True))
        row = _manifest(out)[("40", "barcode02")]
        self.assertEqual(row["cutoff"], "all")
        self.assertEqual(row["reads_kept"], row["reads_in"])
        self.assertLess(float(row["depth"]), 40)

    def test_gzip_bytes_are_stable_and_links_are_made(self):
        data = _dataset(self)
        a, b = _run(self, data), _run(self, data)
        self.assertEqual(_tier(a, 10).read_bytes(), _tier(b, 10).read_bytes())
        self.assertEqual((a / "x10" / "analysis").resolve(), (data / "analysis").resolve())
        self.assertTrue((a / "designs_by_barcode" / "barcode02.fasta").is_file())
        sha = hashlib.sha256(gzip.decompress(_tier(a, 10).read_bytes())).hexdigest()
        self.assertEqual(_manifest(a)[("10", "barcode01")]["sha256"], sha)

    def test_check_passes_then_catches_a_changed_tier(self):
        data = _dataset(self)
        out = _run(self, data)
        args = ["--data", str(data), "--out", str(out), "--flow-cell", "FBC00001",
                "--tiers", "40,20,10", "--check"]
        self.assertEqual(_main(args), 0)
        f = _tier(out, 20)
        with gzip.open(f, "rt") as fh:
            lines = fh.readlines()
        with gzip.open(f, "wt") as fh:
            fh.write("".join(lines[:-4]))
        self.assertEqual(_main(args), 1)
        self.assertEqual(_main(args[:-1] + ["--seed", "1", "--check"]), 1)


if __name__ == "__main__":
    unittest.main()

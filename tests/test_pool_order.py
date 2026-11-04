"""auto hands barcodes to the pool longest-expected first: plasmid length, then input size.

Every stage after the draw works to a depth of the plasmid, so a barcode's time follows its
plasmid's length far more than its input size: by input size alone FBC24981's barcode17 (a
7 kb mixture, 94th of 96 by size) started at 300 s and the run ended 46 s late. The plasmid's
length is taken, before the barcode runs, as the commonest read length (to 200 bp) of the
first 200 reads of 1 kb or more. The order changes when a barcode runs, never its outputs.

Run:  python -m unittest tests.test_pool_order -v
"""

from __future__ import annotations

import contextlib
import gzip
import io
import random
import unittest
from unittest import mock

from tests._support import temp_dir
from validation_engine import cli
from validation_engine.pipeline import BarcodeResult

RND = random.Random(77)


def _reads(lengths) -> str:
    out = []
    for i, n in enumerate(lengths):
        s = "".join(RND.choice("ACGT") for _ in range(n))
        out.append(f"@r{i}\n{s}\n+\n{'I' * n}\n")
    return "".join(out)


def _plasmid_reads(L: int, n: int) -> list[int]:
    """Mostly whole-plasmid reads near L, some fragments and short reads."""
    return [L + RND.randint(-40, 40) if i % 3 else RND.randint(200, L) for i in range(n)]


class TestPlasmidLengthHint(unittest.TestCase):
    def setUp(self):
        self.tmp = temp_dir(self)

    def test_the_commonest_read_length(self):
        d = self.tmp / "bc"
        d.mkdir()
        with gzip.open(d / "a.fastq.gz", "wt") as fh:
            fh.write(_reads(_plasmid_reads(7221, 300)))
        (d / "b.fastq").write_text(_reads([3000] * 300))    # a later chunk: not read
        self.assertEqual(cli._plasmid_length_hint(d), 7300)  # the 7,200-7,399 bp bin
        self.assertEqual(cli._expected_work(d)[0], 7300)

    def test_no_reads_or_no_long_reads(self):
        empty = self.tmp / "empty"
        empty.mkdir()
        self.assertEqual(cli._plasmid_length_hint(empty), 0)
        self.assertEqual(cli._plasmid_length_hint(self.tmp / "missing"), 0)
        short = self.tmp / "short"
        short.mkdir()
        (short / "r.fastq").write_text(_reads([300] * 50))
        self.assertEqual(cli._plasmid_length_hint(short), 0)
        bam = self.tmp / "bam"
        bam.mkdir()
        (bam / "r.bam").write_bytes(b"not read")
        self.assertEqual(cli._plasmid_length_hint(bam), 0)

    def test_auto_submits_longer_plasmids_first_then_larger_inputs(self):
        inn = self.tmp / "in"
        layout = {"barcode01": (2500, 600), "barcode02": (7300, 60), "barcode03": (4100, 300),
                  "barcode04": (7300, 200), "barcode05": (2500, 100)}
        for bc, (L, n) in layout.items():
            (inn / bc).mkdir(parents=True)
            (inn / bc / "r.fastq").write_text(_reads(_plasmid_reads(L, n)))
        order = []

        def fake_task(task):
            order.append(task[0])
            return BarcodeResult(task[0], task[2], produced=True, length=100, circular=True)

        with mock.patch.object(cli.pipeline_mod, "_run_barcode_task", fake_task), \
                mock.patch.object(cli.pipeline_mod, "publish", lambda o: None), \
                mock.patch.object(cli.qc_mod, "run", lambda *a, **k: []), \
                contextlib.redirect_stdout(io.StringIO()):
            rc = cli.main(["auto", str(inn), "-o", str(self.tmp / "out"), "--no-progress"])
        self.assertEqual(rc, 0)
        self.assertEqual(order, ["barcode04", "barcode02", "barcode03", "barcode01",
                                 "barcode05"])


if __name__ == "__main__":
    unittest.main()

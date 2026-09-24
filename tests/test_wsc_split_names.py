"""Pieces of a read cut at the draft's origin get their own names, on real Dorado headers.

Dorado separates the read ID from its tags with TABs, and its ``DS:Z:`` tag holds the GPU
name, which contains a space ("gpu:NVIDIA A100-PCIE-40GB"). Splitting the header at the
first SPACE put ``_o1``/``_o2`` inside that tag, so both pieces kept the read's ID (1,345 of
2,000 real reads). The name ends at the first whitespace of either kind.

Run:  python -m unittest tests.test_wsc_split_names -v
"""

from __future__ import annotations

import gzip
import random
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from validation_engine.steps import polish as P

try:
    import mappy  # noqa: F401
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False

# The header of the first read of FBC24981 barcode55, verbatim (TAB-separated).
DORADO = ("@1c24a5dc-7ba4-4daf-a6bc-b49dc72b8da6\tst:Z:2025-03-14T18:02:45.090+00:00\t"
          "RG:Z:ce156b78d924b8568aa7640fdd6e276c55da8547_dna_r10.4.1_e8.2_400bps_sup@v5.0.0\t"
          "DS:Z:gpu:NVIDIA A100-PCIE-40GB")
TAGS = DORADO.split("\t", 1)[1]


class TestPieceNames(unittest.TestCase):
    def test_name_ends_at_the_first_tab(self):
        self.assertEqual(P._piece_header(DORADO, "_o1"),
                         "@1c24a5dc-7ba4-4daf-a6bc-b49dc72b8da6_o1\t" + TAGS)

    def test_name_ends_at_the_first_space(self):
        self.assertEqual(P._piece_header("@r7 runid=abc ch=5", "_o2"), "@r7_o2 runid=abc ch=5")

    def test_bare_name(self):
        self.assertEqual(P._piece_header("@r7", "_o1"), "@r7_o1")


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class TestSplitKeepsDoradoTags(unittest.TestCase):
    def test_pieces_of_a_dorado_read_have_distinct_ids_and_the_same_tags(self):
        rnd = random.Random(55)
        d = "".join(rnd.choice("ACGT") for _ in range(3000))
        with TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "bc.fasta").write_text(f">bc\n{d}\n")
            read = d[1000:] + d[:1000]
            with gzip.open(tmp / "bc.fastq.gz", "wt") as fh:
                fh.write(f"{DORADO}\n{read}\n+\n{'I' * len(read)}\n")
            path, n = P._split_at_origin("bc", tmp / "bc.fastq.gz", tmp / "bc.fasta", tmp)
            with gzip.open(path, "rt") as fh:
                headers = [line.rstrip("\n") for i, line in enumerate(fh) if i % 4 == 0]
        self.assertEqual(n, 1)
        ids = [h.split(None, 1)[0] for h in headers]
        self.assertEqual(ids, ["@1c24a5dc-7ba4-4daf-a6bc-b49dc72b8da6_o1",
                               "@1c24a5dc-7ba4-4daf-a6bc-b49dc72b8da6_o2"])
        self.assertEqual([h.split("\t", 1)[1] for h in headers], [TAGS, TAGS])


if __name__ == "__main__":
    unittest.main()

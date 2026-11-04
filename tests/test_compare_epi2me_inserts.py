"""scripts/benchmark/compare_epi2me_inserts.py on a made-up plasmid_2025.04 layout: the counts
it prints for (a) the search on EPI2ME's sequences and (b) PlasValidate's own.

Run:  python -m unittest tests.test_compare_epi2me_inserts -v
"""

from __future__ import annotations

import importlib.util
import random
import unittest
from pathlib import Path

from tests._support import requires_numpy, temp_dir

from validation_engine.confirm import revcomp

REPO = Path(__file__).resolve().parents[1]
F, R = "CAGGAAACAGCTATGAC", "TGTAAAACGACGGCCAGT"


def _rnd(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


@requires_numpy
class TestCompareScript(unittest.TestCase):
    def test_counts(self):
        spec = importlib.util.spec_from_file_location(
            "cmp_ins", REPO / "scripts" / "benchmark" / "compare_epi2me_inserts.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        root, pv = temp_dir(self), temp_dir(self)
        ep = root / "analysis" / "outputs" / "outputs" / "sup" / "FBC0"
        refs = root / "analysis" / "inputs" / "references" / "inserts"
        for d in (ep, refs, pv / "10_reorient"):
            d.mkdir(parents=True)
        sheet = ["alias,barcode"]
        for k in (1, 2):
            alias, bc = f"sample_0{k}", f"barcode0{k}"
            sheet.append(f"{alias},{bc}")
            amp = F + _rnd(500, k) + revcomp(R)
            plasmid = _rnd(1000, 10 + k) + amp + _rnd(1000, 20 + k)
            (ep / f"{alias}.final.fasta").write_text(f">{alias}\n{plasmid}\n")
            (ep / f"{alias}.insert.fasta").write_text(f">{alias}\n{amp}\n")
            (refs / f"{alias}.insert_reference.fasta").write_text(f">r\n{amp}\n")
            mine = plasmid if k == 1 else plasmid.replace(amp, amp[:200] + amp[201:])
            (pv / "10_reorient" / f"{bc}.fasta").write_text(f">{bc}\n{revcomp(mine)}\n")
        (root / "analysis" / "inputs" / "sample_sheet.csv").write_text("\n".join(sheet) + "\n")
        primers = root / "p.tsv"
        primers.write_text(f"m13\t{F}\t{R}\n")
        rows = mod.measure(root, pv, primers, "FBC0", "sup")
        self.assertEqual([r["a_identical"] for r in rows], ["yes", "yes"])
        self.assertEqual([r["b_identical"] for r in rows], ["yes", "no"])
        text = mod.summary(rows)
        self.assertIn("(a) PV's search on EPI2ME's sequences: 2 of 2 single-site samples", text)
        self.assertIn("(b) PV's own sequences: 1 of 2", text)
        if rows[1]["pv_vs_reference"] != "":
            self.assertEqual((rows[1]["pv_vs_reference"], rows[1]["epi2me_vs_reference"]), (1, 0))


if __name__ == "__main__":
    unittest.main()

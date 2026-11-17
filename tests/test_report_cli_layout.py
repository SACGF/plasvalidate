"""A report on the command line's run folder (auto -o) reads each barcode from barcodes/<bc>/.

The run folder holds the run's merged summaries, but a barcode's own files (its support
track, its settings, its timings) only in barcodes/<bc>/, a complete run of that barcode
alone. A report made with --run on the run folder drew no base support, no read-support
FASTQ among the deliverables, no settings and no timeline (1.3.3). The verdict still comes
from QC over the whole run, and the run's name from its folder.

Run:  python -m unittest tests.test_report_cli_layout -v
"""

from __future__ import annotations

import json
import shutil
import unittest

from plasvalidate.report import generate_report as gr
from tests.test_qc_reasons import _assembled_run, _write

SEQ = "ACGTTGCAAG" * 636 + "A"


def _cli_run():
    """A one-barcode command-line run: the merged summaries at the top, the barcode's own
    files (support track, settings, timings) only in barcodes/barcode01/."""
    flat = _assembled_run()
    root = flat.parent / (flat.name + "_cli")
    shutil.copytree(flat, root)
    own = root / "barcodes" / "barcode01"
    shutil.copytree(flat, own, ignore=shutil.ignore_patterns("barcodes"))
    track = "pos\tbase\tdepth\tA\tC\tG\tT\tmd\tins\n" + "".join(
        f"{i}\t{b}\t100\t{100 if b == 'A' else 0}\t{100 if b == 'C' else 0}\t"
        f"{100 if b == 'G' else 0}\t{100 if b == 'T' else 0}\t0\t0\n" for i, b in enumerate(SEQ))
    _write(own / "13_support" / "barcode01.base_support.tsv", track)
    _write(root / "13_support" / "support_summary.tsv",
           "barcode\treads_used\treads_total\tmean_depth\nbarcode01\t100\t120\t100\n")
    _write(own / "qc_config.json", json.dumps({"min_quality": 9.0, "target_coverage": 60.0}))
    _write(own / "_timings.json", json.dumps({"spans": [], "total": 12.0}))
    return root


class TestReportOnACommandLineRun(unittest.TestCase):
    def setUp(self):
        self.root = _cli_run()

    def test_the_support_track_is_read_from_the_barcodes_folder(self):
        data = gr.extract(self.root, "barcode01")
        self.assertTrue(data["support"]["ready"])
        self.assertEqual(data["support"]["length"], len(SEQ))

    def test_the_settings_are_read_from_the_barcodes_folder(self):
        data = gr.extract(self.root, "barcode01")
        self.assertEqual(data["params"]["min_quality"], 9.0)

    def test_the_run_is_named_by_its_own_folder(self):
        data = gr.extract(self.root, "barcode01")
        self.assertEqual(data["sample"]["run"], self.root.name)

    def test_the_same_report_as_on_the_barcodes_folder(self):
        on_run = gr.extract(self.root, "barcode01")
        on_own = gr.extract(self.root / "barcodes" / "barcode01", "barcode01")
        for key in ("support", "checks", "params", "verdict", "deliverables"):
            self.assertEqual(on_run[key], on_own[key], key)

    def test_a_flat_run_is_read_as_before(self):
        flat = _assembled_run()
        data = gr.extract(flat, "barcode01")
        self.assertEqual(data["sample"]["run"], flat.name)
        self.assertFalse(data["support"]["ready"])


if __name__ == "__main__":
    unittest.main()

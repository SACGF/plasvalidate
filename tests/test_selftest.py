"""packaging/docker/selftest.py: the self-test an install runs (D2).

Its checks against made-up run folders (a good one, a wrong sequence, a WARN, no features, a
Medaka download, a version that isn't the image's), its exit codes, and that its expected
sequence is the regression panel's golden value for the bundled sample. The real run (the
pipeline on the bundled reads, and the portal) is the release checklist's step, not a unit
test.

Run:  python -m unittest tests.test_selftest -v
"""

from __future__ import annotations

import contextlib
import csv
import hashlib
import importlib.util
import io
import sys
import unittest
from pathlib import Path
from unittest import mock

from tests._support import temp_dir

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "packaging" / "docker" / "selftest.py"


def _load():
    spec = importlib.util.spec_from_file_location("pv_selftest", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["pv_selftest"] = mod
    spec.loader.exec_module(mod)
    return mod


st = _load()
SEQ = ("ACGTTGCAAGCT" * 600)[:st.EXPECTED_LENGTH]
COLUMNS = ["barcode", "alias", "expected_size", "verdict", "length", "circular", "coverage",
           "features", "ref_identity", "ref_variants", "reasons"]


def _run(test, *, verdict="PASS", seq=SEQ, features="5", reasons="") -> Path:
    run = temp_dir(test)
    with open(run / "qc_summary.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerow(["barcode01", "", "", verdict, len(seq), "yes", "120", features, "", "",
                    reasons])
    d = run / "barcodes" / "barcode01" / "10b_polish"
    d.mkdir(parents=True)
    (d / "barcode01.fasta").write_text(">barcode01\n" + seq + "\n")
    return run


def _golden(seq: str = SEQ):
    return mock.patch.object(st, "EXPECTED_SHA256", hashlib.sha256(seq.encode()).hexdigest())


def _failed(results) -> list[str]:
    return [name for name, ok, _ in results if ok is False]


class SelftestChecksTest(unittest.TestCase):

    def test_a_good_run_passes_every_check(self):
        with _golden():
            res = st.check_run(_run(self), "", set())
        self.assertEqual(_failed(res), [])
        self.assertEqual(len(res), 6)

    def test_a_different_sequence_or_length_fails(self):
        other = "T" + SEQ[1:]
        with _golden():
            self.assertEqual(_failed(st.check_run(_run(self, seq=other), "", set())),
                             ["sequence as golden"])
            self.assertIn("length 6,361 bp",
                          _failed(st.check_run(_run(self, seq=SEQ[:-1]), "", set())))

    def test_a_warn_no_features_or_no_run_fails(self):
        with _golden():
            self.assertEqual(_failed(st.check_run(_run(self, verdict="WARN", reasons="x"), "",
                                                  set())), ["verdict PASS"])
            self.assertEqual(_failed(st.check_run(_run(self, features="0"), "", set())),
                             ["features annotated"])
            empty = temp_dir(self)
            self.assertIn("run finished", _failed(st.check_run(empty, "", set())))

    def test_a_medaka_download_fails(self):
        with _golden():
            run = _run(self)
            self.assertEqual(_failed(st.check_run(run, "", {"/m/r1041_x_model_pt.tar.gz"})),
                             ["no Medaka model downloaded"])
            log = "medaka: The model file for r1041_x is not already installed and could not"
            self.assertEqual(_failed(st.check_run(run, log, set())),
                             ["no Medaka model downloaded"])

    def test_version_is_checked_against_the_image(self):
        engine = [sys.executable, "-c", "print('PlasValidate 1.3.1')"]
        self.assertTrue(st.check_version(engine, "1.3.1")[1])
        self.assertFalse(st.check_version(engine, "1.3.2")[1])
        self.assertIsNone(st.check_version(engine, "")[1])     # no image version: skipped

    def test_exit_codes(self):
        run = _run(self)
        engine = f"{sys.executable} -c \"print('PlasValidate 1.3.1')\""
        out = io.StringIO()
        with _golden(), contextlib.redirect_stdout(out):
            self.assertEqual(st.main(["--check-run", str(run), "--engine", engine,
                                      "--expect-version", "1.3.1"]), 0)
            self.assertEqual(st.main(["--check-run", str(run), "--engine", engine,
                                      "--expect-version", "9.9.9"]), 1)
            self.assertEqual(st.main(["--engine", "/nonexistent/validation-engine",
                                      "--expect-version", ""]), 2)
        self.assertIn("all checks passed", out.getvalue())
        self.assertIn("ERROR could not run", out.getvalue())


class SelftestGoldenTest(unittest.TestCase):

    def test_expected_sequence_is_the_golden_example(self):
        with open(ROOT / "scripts" / "regression" / "golden.tsv", newline="") as fh:
            rows = [r for r in csv.DictReader(fh, delimiter="\t")
                    if r["group"] == "example" and r["barcode"] == "barcode01"]
        self.assertEqual({r["backend"] for r in rows}, {"cpu", "gpu"})
        for r in rows:
            self.assertEqual(r["sha256"], st.EXPECTED_SHA256)
            self.assertEqual(int(r["length"]), st.EXPECTED_LENGTH)
            self.assertEqual(r["verdict"], st.EXPECTED_VERDICT)

    def test_the_bundled_sample_is_there(self):
        sample = ROOT / "plasvalidate" / "example_data" / "sample" / st.SAMPLE_NAME
        self.assertTrue(sample.is_file())


if __name__ == "__main__":
    unittest.main()

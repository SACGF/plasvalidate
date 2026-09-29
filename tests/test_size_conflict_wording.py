"""A size conflict says what is known and the one thing PlasValidate can do about it.

It said "check the length before using this sequence", advice to the user rather than a
statement of the result. It now gives the size the reads indicate, says the length is
uncertain, and, only when no expected size was given, that giving one anchors the assembly
(advice about PlasValidate itself, which is allowed).

Run:  python -m unittest tests.test_size_conflict_wording -v
"""

from __future__ import annotations

import unittest

from validation_engine import qc


def _reason(**kw) -> str:
    rec = qc.QCRecord("barcode01", assembled=True, length=25235, circular=True,
                      size_conflict=True, **kw)
    rec = qc.evaluate(rec)
    return next(r for r in rec.reasons if r.startswith("size conflict"))


class TestSizeConflictWording(unittest.TestCase):
    def test_from_the_reads_it_gives_their_size_and_the_pipeline_action(self):
        self.assertEqual(
            _reason(predicted_size=22129),
            "size conflict: the replicate assemblies did not settle on the size the reads "
            "indicate (~22,129 bp), so this sequence's length is uncertain; giving the "
            "expected size anchors the assembly to it")

    def test_with_an_expected_size_it_names_that_and_gives_no_advice(self):
        self.assertEqual(
            _reason(predicted_size=22256, expected_size=22256),
            "size conflict: the replicate assemblies did not settle on the expected size "
            "(22,256 bp), so this sequence's length is uncertain")

    def test_no_user_advice_left(self):
        self.assertNotIn("check the length", _reason(predicted_size=22129))


if __name__ == "__main__":
    unittest.main()

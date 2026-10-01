"""The methods text and provenance row say what happened to a supplied reference: a reference
that matched no barcode was reported as 'No reference sequence was supplied'.

Run:  python -m unittest tests.test_methods_reference_wording -v
"""

from __future__ import annotations

import unittest

from plasvalidate.report import generate_report as gr


def _methods(**kw):
    base = dict(cfg={}, asm_key="miniasm", asm_label="miniasm", n_attempted=4,
                assembly_ran=True, polish={}, reorient_status="", repolished=False,
                annotated=False, has_reference=False, provenance={})
    base.update(kw)
    return gr._methods(**base)


class TestReferenceWording(unittest.TestCase):
    def _text(self, m):
        return m["text"] if isinstance(m, dict) and "text" in m else str(m)

    def test_no_reference(self):
        m = _methods()
        self.assertIn("No reference sequence was supplied", self._text(m))
        self.assertIn(["Verification", "no reference supplied"], m["rows"])

    def test_a_reference_that_matched_no_barcode(self):
        m = _methods(reference_note="not_matched")
        text = self._text(m)
        self.assertNotIn("No reference sequence was supplied", text)
        self.assertIn("A reference was supplied, but none matched this barcode's name or "
                      "alias", text)
        self.assertIn(["Verification", "reference supplied; none matched this barcode"],
                      m["rows"])

    def test_a_reference_that_could_not_be_used(self):
        m = _methods(reference_note="unusable")
        self.assertIn("A reference was supplied but could not be used", self._text(m))
        self.assertIn(["Verification", "reference supplied; could not be used"], m["rows"])

    def test_a_used_reference(self):
        m = _methods(has_reference=True)
        self.assertIn("compared with the supplied reference", self._text(m))


if __name__ == "__main__":
    unittest.main()

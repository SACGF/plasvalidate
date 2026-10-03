"""The report says how the sequence's start was fixed, naming the origin it was rotated to.

Run:  python -m unittest tests.test_report_rotation_text -v
"""

from __future__ import annotations

import unittest

from plasvalidate.report import generate_report as G


def _methods(status, anchor=""):
    out = G._methods(cfg={}, asm_key="miniasm", asm_label="miniasm + minipolish",
                     n_attempted=4, assembly_ran=True, polish=None, reorient_status=status,
                     repolished=False, annotated=True, has_reference=False, provenance=None,
                     reorient_anchor=anchor)
    return out if isinstance(out, str) else " ".join(str(v) for v in out.values())


class TestRotationWording(unittest.TestCase):
    def test_headline_names_the_origin(self):
        self.assertEqual(G._orientation_label("origin", "p15A ori"),
                         "origin of replication (p15A ori)")
        self.assertEqual(G._orientation_label("sequence_canonical"), "fixed sequence-based start")
        self.assertEqual(G._orientation_label("sequence_unsearched"), "fixed sequence-based start")

    def test_older_runs_still_read_correctly(self):
        self.assertEqual(G._orientation_label("canonical"), "canonical start gene")
        self.assertEqual(G._orientation_label("no_gene"), "as assembled")

    def test_methods_say_where_the_sequence_starts(self):
        text = _methods("origin", "ori")
        self.assertIn("origin of replication (ori) starts at base 1 on the forward strand", text)
        self.assertIn("fixed frame", _methods("sequence_canonical"))
        self.assertNotIn("dnaapler", _methods("origin", "ori"))

    def test_a_search_that_could_not_run_is_not_called_no_origin(self):
        text = _methods("sequence_unsearched")
        self.assertIn("could not run", text)
        self.assertIn("fixed frame", text)
        self.assertNotIn("No origin of replication was recognised", text)


if __name__ == "__main__":
    unittest.main()

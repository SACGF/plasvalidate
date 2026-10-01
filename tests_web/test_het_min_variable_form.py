"""The configuration form refuses a mixed-clone minimum below 3 variable sites.

The mixed-clone check only phases a read that covers 3 variable positions, so a minimum of 1
or 2 changed nothing while the form accepted it. Fewer positions can't tell two plasmids from
basecalling error: on the benchmark 58 of 768 runs of clean clones had 1 or 2 such positions.

Run (web env, repo root):  python -m unittest tests_web.test_het_min_variable_form -v
"""
from __future__ import annotations

import tests_web.harness  # noqa: F401  - sets the temp-DB env BEFORE plasvalidate imports

import unittest

from plasvalidate import configs


class MinVariableFormTest(unittest.TestCase):
    def setUp(self):
        self.field = next(f for f in configs.FIELDS if f.key == "het_min_variable")

    def test_one_or_two_is_refused_with_the_reason(self):
        for raw in ("1", "2"):
            with self.subTest(raw=raw):
                with self.assertRaises(ValueError) as ctx:
                    configs.coerce(self.field, raw)
                self.assertIn("between 3 and", str(ctx.exception))

    def test_three_or_more_is_kept(self):
        self.assertEqual(configs.coerce(self.field, "3"), 3)
        self.assertEqual(configs.coerce(self.field, "6"), 6)

    def test_the_help_says_what_it_cannot_catch(self):
        self.assertIn("1 or 2 bases", self.field.help)


if __name__ == "__main__":
    unittest.main()

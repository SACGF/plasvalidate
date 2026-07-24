"""Regression: the baked report must not let user-controlled data break out of its
inline <script> block (stored XSS via a sample alias / client label).

Tool-free: build_html embeds the report DATA object via json.dumps into a single
<script>. json.dumps does not escape <, >, &, so a field containing '</script>' would
terminate the element at HTML-parse time. _json_for_script escapes those (and the JS
line separators U+2028/U+2029) so the payload is inert yet still JSON.parse-able.

Run:  python -m unittest tests.test_report_xss -v
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import generate_report as gr  # noqa: E402


PAYLOAD = "</script><script>alert(document.cookie)</script>"


class TestReportScriptEscaping(unittest.TestCase):
    def setUp(self):
        # main() loads the template at runtime; load it here so build_html renders.
        gr.TEMPLATE = gr._load_template()

    def test_alias_cannot_break_out_of_script_block(self):
        data = {"sample": {"alias": PAYLOAD, "barcode": "barcode01"}}
        html = gr.build_html(data)
        # The literal break-out sequence must never appear verbatim in the page.
        self.assertNotIn(PAYLOAD, html)
        self.assertNotIn("</script><script>", html)
        # But an actual (legitimate) closing tag for the real script block still exists.
        self.assertIn("</script>", html)

    def test_escaping_is_transparent_to_json_parse(self):
        data = {"sample": {"alias": PAYLOAD, "client": "a & b < c > d"}}
        self.assertEqual(json.loads(gr._json_for_script(data)), data)

    def test_dangerous_chars_are_unicode_escaped(self):
        boot = gr._json_for_script({"x": "<>&"})
        for raw, esc in (("<", "\\u003c"), (">", "\\u003e"), ("&", "\\u0026")):
            self.assertNotIn(raw, boot)
            self.assertIn(esc, boot)

    def test_line_separators_are_escaped(self):
        # U+2028/U+2029 are valid JSON but illegal raw in a JS string literal.
        boot = gr._json_for_script({"x": "a b c"})
        self.assertNotIn(" ", boot)
        self.assertNotIn(" ", boot)
        self.assertIn("\\u2028", boot)
        self.assertIn("\\u2029", boot)


if __name__ == "__main__":
    unittest.main()

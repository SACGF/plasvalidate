"""pLannotate's map has the same bytes in every run on the same sequence (#56).

Bokeh named the map's document, root <div> and JSON <script> with random UUIDs, and its models
from a counter that runs on for the life of a process, so every run wrote a different map and
the byte-identity proofs had to normalise it. The annotate step now rewrites the ids from the
map's content. Checked on two real maps of one sequence from different runs (the same bytes
after, a map drawn the same in the headless browser, pixel for pixel); here on a page built
the way Bokeh 3 builds it.

Run:  python -m unittest tests.test_steady_map_ids -v
"""

from __future__ import annotations

import re
import unittest
import uuid
from pathlib import Path
from unittest import mock

from validation_engine.steps import annotate
from validation_engine.steps.annotate import steady_map_ids

from tests._support import temp_dir

LIBRARY = '<script>/* BokehJS: "id":"p77" a7b0c8de-0000-4000-8000-000000000000 */</script>'


def _page(first: int = 1000, ids=None) -> bytes:
    """A map as Bokeh 3 writes it: models numbered from *first*, and three random UUIDs."""
    doc, root, js = ids or (str(uuid.uuid4()) for _ in range(3))
    p = [f"p{first + i}" for i in range(4)]
    docs_json = (f'{{"{doc}":{{"roots":[{{"type":"object","name":"Plot","id":"{p[3]}",'
                 f'"attributes":{{"renderers":[{{"id":"{p[1]}"}}],"tools":[{{"id":"{p[0]}"}}],'
                 f'"title":"p15A ori and p1000 promoter"}}}},'
                 f'{{"type":"object","name":"Hover","id":"{p[0]}"}},'
                 f'{{"type":"object","name":"Glyph","id":"{p[1]}","attributes":{{"source":{{"id":"{p[2]}"}}}}}},'
                 f'{{"type":"object","name":"Data","id":"{p[2]}","attributes":{{"label":"p1001"}}}}]}}}}')
    return (f'<!DOCTYPE html>\n<html lang="en">\n  <head>\n{LIBRARY}\n  </head>\n  <body>\n'
            f'    <div id="{root}" data-root-id="{p[3]}" style="display: contents;"></div>\n'
            f'    <script type="application/json" id="{js}">\n      {docs_json}\n    </script>\n'
            f'    <script>\n      const docs_json = document.getElementById(\'{js}\').textContent;\n'
            f'      const render_items = [{{"docid":"{doc}","roots":{{"{p[3]}":"{root}"}},'
            f'"root_ids":["{p[3]}"]}}];\n    </script>\n  </body>\n</html>\n').encode()


UUID = re.compile(rb"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}")


class SteadyIdsTest(unittest.TestCase):
    def test_two_runs_give_the_same_bytes(self):
        a, b = _page(), _page()
        self.assertNotEqual(a, b)
        self.assertEqual(steady_map_ids(a), steady_map_ids(b))

    def test_a_process_whose_counter_ran_on_gives_the_same_bytes(self):
        self.assertEqual(steady_map_ids(_page(1000)), steady_map_ids(_page(1517)))

    def test_passing_it_through_again_changes_nothing(self):
        once = steady_map_ids(_page())
        self.assertEqual(steady_map_ids(once), once)

    def test_the_parts_still_point_at_each_other(self):
        out = steady_map_ids(_page(1517)).decode()
        root, js, doc = dict.fromkeys(m.decode() for m in UUID.findall(
            out[out.index("<body"):].encode()))
        self.assertIn(f'<div id="{root}" data-root-id="p1000"', out)
        self.assertIn(f'<script type="application/json" id="{js}">', out)
        self.assertIn(f"getElementById('{js}')", out)
        self.assertIn(f'"docid":"{doc}","roots":{{"p1000":"{root}"}},"root_ids":["p1000"]', out)
        self.assertIn(f'{{"{doc}":{{"roots"', out)
        # every reference names a model the page defines
        defined = set(re.findall(r'"id":"(p\d+)"', out[out.index("<body"):]))
        self.assertEqual(defined, {"p1000", "p1001", "p1002", "p1003"})
        # element ids start with a letter, as Bokeh's CSS-safe ids do
        self.assertTrue(root[0].isalpha() and js[0].isalpha())

    def test_text_that_isnt_an_id_and_the_library_are_left_alone(self):
        out = steady_map_ids(_page(1517)).decode()
        self.assertIn('"title":"p15A ori and p1000 promoter"', out)
        self.assertIn('"label":"p1001"', out)           # a label that is also an id's name
        self.assertEqual(steady_map_ids(_page(1000)).count(b'"label":"p1001"'), 1)
        self.assertIn(LIBRARY, out)

    def test_different_maps_get_different_ids(self):
        ids = ("a" * 8 + "-0000-4000-8000-" + "0" * 12,) * 3
        a = steady_map_ids(_page(ids=ids))
        b = steady_map_ids(_page(ids=ids).replace(b"Plot", b"Plot2"))
        self.assertNotEqual(set(UUID.findall(a)) - set(UUID.findall(LIBRARY.encode())),
                            set(UUID.findall(b)) - set(UUID.findall(LIBRARY.encode())))

    def test_a_page_without_a_body_is_kept(self):
        self.assertEqual(steady_map_ids(b"<html>map</html>"), b"<html>map</html>")


class AnnotateWritesSteadyMapsTest(unittest.TestCase):
    def test_the_annotate_step_rewrites_the_map(self):
        out = temp_dir(self)
        fasta = out / "bc01.fasta"
        fasta.write_text(">bc01\nACGT\n")
        page = _page(1300)

        class _P:
            pid, returncode = 1, 0

            def __init__(self, cmd, *a, **k):
                o = Path(cmd[cmd.index("--output") + 1])
                (o / "bc01_pLann.gbk").write_text("LOCUS x\nFEATURES\nORIGIN\n//\n")
                (o / "bc01_pLann.html").write_bytes(page)

            def communicate(self, timeout=None):
                return "", None

        with mock.patch.object(annotate.subprocess, "Popen", _P), \
                mock.patch.object(annotate.plannotate_helper, "enabled", return_value=False):
            r = annotate.annotate_barcode("bc01", fasta, out / "o", cache=None)
        self.assertEqual(r.html.read_bytes(), steady_map_ids(page))
        self.assertEqual(sorted(p.name for p in (out / "o").iterdir()),
                         ["bc01_pLann.gbk", "bc01_pLann.html"])          # no temporary left


if __name__ == "__main__":
    unittest.main()

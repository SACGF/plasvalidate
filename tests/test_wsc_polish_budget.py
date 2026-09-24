"""Preparing the reads counts against polish's time budget, not only Medaka.

Cutting reads at the origin aligns every read Medaka will see. With the depth cap off
(medaka_max_depth=0) that is every read of the barcode: 89 s on barcode55 (45,084x), all of
it outside the Medaka timeout, so a slow or wedged pass could overrun the portal's budget
before Medaka had even started. Both read-preparation passes now stop at the pass's
deadline, remove what they had written, and the pass ends as a timeout that delivers the
draft.

Run:  python -m unittest tests.test_wsc_polish_budget -v
"""

from __future__ import annotations

import gzip
import os
import random
import time
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

from validation_engine.steps import polish as P

try:
    import mappy  # noqa: F401
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False

RND = random.Random(3)
D = "".join(RND.choice("ACGT") for _ in range(3000))


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy (minimap2's Python binding)")
class TestReadPreparationBudget(unittest.TestCase):
    def setUp(self):
        self._t = TemporaryDirectory()
        self.addCleanup(self._t.cleanup)
        self.tmp = Path(self._t.name)
        self.draft = self.tmp / "bc.fasta"
        self.draft.write_text(f">bc\n{D}\n")
        self.reads = self.tmp / "bc.fastq.gz"
        with gzip.open(self.reads, "wt") as fh:
            for i in range(200):
                s = D[(i * 13) % 3000:] + D[:(i * 13) % 3000]
                fh.write(f"@r{i} x\n{s}\n+\n{'I' * len(s)}\n")
        self.out = self.tmp / "out"
        self.out.mkdir()

    def _left(self):
        return sorted(p.name for p in self.out.iterdir())

    def test_the_split_stops_at_the_deadline_and_cleans_up(self):
        with self.assertRaises(P._PassTimeout):
            P._split_at_origin("bc", self.reads, self.draft, self.out,
                               deadline=time.monotonic() - 1)
        self.assertEqual(self._left(), [])

    def test_the_depth_sample_stops_at_the_deadline_and_cleans_up(self):
        with self.assertRaises(P._PassTimeout):
            P._depth_capped_reads("bc", self.reads, self.draft, self.out, 1.0,
                                  deadline=time.monotonic() - 1)
        self.assertEqual(self._left(), [])

    def test_a_slow_split_ends_the_pass_as_a_timeout_without_starting_medaka(self):
        real = P._split_at_origin

        def slow(*a, **kw):
            time.sleep(1.5)
            return real(*a, **kw)

        started = []
        with mock.patch.object(P, "_split_at_origin", slow), \
                mock.patch.object(P.subprocess, "Popen", lambda *a, **k: started.append(a)), \
                mock.patch.dict(os.environ, {P._FORCE_WRAPPER_ENV: "1"}):
            res = P.polish_barcode("bc", self.draft, self.reads, self.out, timeout=1,
                                   max_depth=0, max_overlap=0)
        self.assertEqual(res.status, "polish_failed")
        self.assertIn("exceeded the 1s timeout", res.note)
        self.assertEqual(started, [])
        self.assertEqual([n for n in self._left() if n.endswith(".gz")], [])


if __name__ == "__main__":
    unittest.main()

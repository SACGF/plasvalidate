"""1.2 #34: a read's unaligned end is mapped again, so a ~1 kb deletion in part of the molecules
of a small plasmid gets its signature (it was found in 0 of 3 runs at 30% of a 3 kb plasmid).

Run:  python -m unittest tests.test_structural_clips -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from validation_engine.steps import structural as S

try:
    import mappy  # noqa: F401
    _HAVE_MAPPY = True
except ImportError:
    _HAVE_MAPPY = False


def _noisy(seq: str, rng: random.Random) -> str:
    out = []
    for b in seq:
        x = rng.random()
        if x < 0.015:
            continue
        if x < 0.03:
            out.append(rng.choice("ACGT"))
        elif x < 0.045:
            out.append(rng.choice("ACGT"))
            continue
        out.append(b)
    return "".join(out)


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy")
class SmallPlasmidDeletion(unittest.TestCase):
    def _run(self, deleted_share: float, seed: int = 34):
        rng = random.Random(seed)
        plasmid = "".join(rng.choice("ACGT") for _ in range(3000))
        dele = plasmid[:1200] + plasmid[2000:]            # 800 bp gone
        d = Path(tempfile.mkdtemp())
        (d / "final.fasta").write_text(">p\n" + plasmid + "\n")
        with open(d / "r.fastq", "w") as fh:
            for i in range(300):
                m = dele if rng.random() < deleted_share else plasmid
                s = rng.randrange(len(m))
                r = _noisy((m + m)[s:s + len(m)], rng)
                if rng.random() < 0.5:
                    r = r[::-1].translate(str.maketrans("ACGT", "TGCA"))
                fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
        return S.analyze_barcode("bc", d / "final.fasta", d / "r.fastq", d / "out")

    def test_the_deletion_is_found(self):
        res = self._run(0.3)
        dels = [e for e in res.events if e.kind == "DEL" and abs(e.length - 800) < 160]
        self.assertTrue(dels, res.events)
        self.assertGreater(dels[0].fraction, 0.2)

    def test_a_clean_plasmid_has_no_event(self):
        res = self._run(0.0)
        self.assertEqual(res.events, [])


@unittest.skipUnless(_HAVE_MAPPY, "needs mappy")
class ClipHits(unittest.TestCase):
    def test_short_ends_are_not_mapped(self):
        chain = [mock.Mock(q_st=100, q_en=2900, strand=1)]
        al = mock.Mock()
        self.assertEqual(S.clip_hits(al, "A" * 3000, chain, 3000), [])
        al.map.assert_not_called()

    def test_no_chain_no_clips(self):
        self.assertEqual(S.clip_hits(mock.Mock(), "A" * 3000, [], 3000), [])

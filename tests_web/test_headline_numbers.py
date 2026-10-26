"""Every public statement of the benchmark says what plasvalidate/headline.py says.

The speed was quoted from a warm-cache run (20.8 min, "about 16 times") after the cold-cache
figures came in (21.6 min, 3.6 CPU-hours, about 15 times), and the configurations page counted
"the 376 clones whose DNA matches the design" where 376 is the scored samples. One file holds
the numbers; this checks the README, docs/accuracy.md, the guide, the landing page and the
configurations page against it.

Run (web env, repo root):  python -m unittest tests_web.test_headline_numbers -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import re
import unittest
from pathlib import Path

from plasvalidate import headline as H

REPO = Path(__file__).resolve().parents[1]
TPL = REPO / "plasvalidate" / "templates"


def _text(path: Path) -> str:
    return re.sub(r"\s+", " ", path.read_text(encoding="utf-8"))


class HeadlineTest(unittest.TestCase):
    def test_readme(self):
        t = _text(REPO / "README.md")
        self.assertIn(f"**{H.EXACT} of {H.SCORED}**", t)
        self.assertIn(f"**{H.WALL_MIN} min**", t)
        self.assertIn(f"took {H.WALL_ROUND_MIN} minutes (EPI2ME {H.EPI2ME_HOURS} hours)", t)

    def test_accuracy_doc(self):
        t = _text(REPO / "docs" / "accuracy.md")
        self.assertIn(f"**{H.WALL_MIN} min** | **{H.CPU_HOURS} CPU-hours**", t)
        self.assertIn(f"took {H.WALL_MIN} minutes and {H.CPU_HOURS} CPU-hours", t)
        self.assertIn(f"about {H.SPEEDUP} times longer", t)
        self.assertIn(f"{H.EPI2ME_HOURS} hours and {H.EPI2ME_CPU_HOURS} CPU-hours", t)

    def test_guide(self):
        t = _text(TPL / "guide.html")
        self.assertIn(f"{H.EXACT} of {H.SCORED} exact", t)
        self.assertIn(f"took {H.WALL_MIN} minutes and {H.CPU_HOURS} CPU-hours", t)
        self.assertIn(f"about {H.SPEEDUP} times faster than EPI2ME", t)

    def test_landing(self):
        t = _text(TPL / "landing.html")
        self.assertIn(f"About {H.SPEEDUP}&times; faster", t)
        self.assertIn(f'<span class="lp-bar-val">{H.WALL_ROUND_MIN} min</span>', t)
        speed = t[t.index(f"About {H.SPEEDUP}&times; faster"):]
        width = re.search(r'lp-bar-fill" style="width:([\d.]+)%"', speed).group(1)
        self.assertAlmostEqual(float(width), 100 * H.WALL_MIN / (H.EPI2ME_HOURS * 60), delta=0.1)

    def test_configurations_page(self):
        t = _text(TPL / "configurations.html")
        self.assertIn(f"{H.EXACT} of the {H.SCORED} scored samples exactly", t)

    def test_nowhere_says_the_warm_cache_figures(self):
        for p in (REPO / "README.md", REPO / "docs" / "accuracy.md", TPL / "guide.html",
                  TPL / "landing.html"):
            t = _text(p)
            self.assertNotIn("20.8 min", t, p.name)
            self.assertNotIn("16 times", t, p.name)


if __name__ == "__main__":
    unittest.main()

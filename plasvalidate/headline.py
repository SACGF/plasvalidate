"""The benchmark's headline numbers, in one place.

The README, docs/accuracy.md, the guide, the landing page and the graphical abstract each
state them; tests_web/test_headline_numbers checks that every one says what this file says,
so a rerun changes them all or none. Sources: the 1.3.4 benchmark (bench_ms/final134, scored by
scripts/benchmark/paper/paper_numbers.py): exact matches on 376 scored SUP samples; timing, the
mean of three runs of 1,070 to 1,073 s, each flow cell from an empty annotation cache and its
reports included.
"""

EXACT, SCORED = 372, 376                 # PlasValidate's exact matches, of the scored samples
EPI2ME_EXACT = 348                       # EPI2ME v1.8.4, published configuration, rerun
WALL_MIN = 17.9                          # all 384 samples, four flow cells, 12 CPU threads
WALL_ROUND_MIN = 18                      # as the landing page and the abstract round it
CPU_HOURS = 3.4
EPI2ME_HOURS, EPI2ME_CPU_HOURS = 5.6, 16.7
SPEEDUP = 19                             # EPI2ME 20,049 s / 1,071 s = 18.7: "about 19 times"

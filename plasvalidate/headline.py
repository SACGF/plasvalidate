"""The benchmark's headline numbers, in one place.

The README, docs/accuracy.md, the guide, the landing page and the graphical abstract each
state them; tests_web/test_headline_numbers checks that every one says what this file says,
so a rerun changes them all or none. Sources: the 1.3.5 benchmark of 9 and 10 December 2026
(engine 7ef043b, scored by scripts/benchmark/paper/paper_numbers.py): exact matches on all 384
SUP samples, barcodes 02 and 19 counted as non-matches; timing, the mean of three runs of 1,053
to 1,057 s, each flow cell from an empty annotation cache and its reports included.
"""

EXACT, SCORED = 372, 384                 # PlasValidate's exact matches, of the scored samples
EPI2ME_EXACT = 346                       # EPI2ME v1.8.4, published configuration, rerun
WALL_MIN = 17.6                          # all 384 samples, four flow cells, 12 CPU threads
WALL_ROUND_MIN = 18                      # as the landing page and the abstract round it
CPU_HOURS = 3.3
EPI2ME_HOURS, EPI2ME_CPU_HOURS = 5.3, 16.3
SPEEDUP = 18                             # EPI2ME 19,109 s / 1,055 s = 18.1: "about 18 times"

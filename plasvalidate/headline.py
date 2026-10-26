"""The benchmark's headline numbers, in one place.

The README, docs/accuracy.md, the guide, the landing page and the graphical abstract each
state them; tests_web/test_headline_numbers checks that every one says what this file says,
so a rerun changes them all or none. Sources: bench_ms/RESULTS_TABLE_14oct.md (exact matches
on 376 scored SUP samples; cold-cache timing, the mean of three runs of 1,294 to 1,299 s).
"""

EXACT, SCORED = 372, 376                 # PlasValidate's exact matches, of the scored samples
EPI2ME_EXACT = 348                       # EPI2ME v1.8.4, published configuration, rerun
WALL_MIN = 21.6                          # all 384 samples, four flow cells, 12 CPU threads
WALL_ROUND_MIN = 22                      # as the landing page and the abstract round it
CPU_HOURS = 3.6
EPI2ME_HOURS, EPI2ME_CPU_HOURS = 5.6, 16.7
SPEEDUP = 15                             # EPI2ME 20,049 s / 1,297 s = 15.5: "about 15 times"

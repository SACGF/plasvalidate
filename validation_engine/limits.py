"""The limits of detection PlasValidate declares, and the sentence every report carries.

The numbers are LoD95: the lowest share of the molecules at which a check flagged at least
95% of the runs there and at every higher share, measured by mixing real nanopore reads of
three clean clones with a known share of something else (scripts/benchmark/lod/: the 5,130
runs on 1.3.5, the 4,410 of the release grid plus the sub-10% extension; the same runs on 1.3.0
gave the same limits). Each range
runs from the best to the worst LoD95 over sup and hac reads at 100x, 500x and 2,000x:

- a second plasmid: an unrelated clone, or one sharing 74% of its sequence (the backbone);
- a second version of this plasmid: one base changed, 10 bases missing, three bases changed
  together (a mixed clone), 500 bases missing or 1.3 kb inserted, in part of the molecules.

``scripts/benchmark/lod/score_lod.py`` writes the table these come from; ``tests/test_limits``
checks they match it. Change them only with a new measurement (docs/accuracy.md, "Changing a
threshold").
"""

from __future__ import annotations

ENGINE = "1.3.5"                 # the release the limits were measured on
ENGINE_COMMIT = "7ef043b"        # its commit (scripts/benchmark/lod/tables/<commit>/)
SECOND_PLASMID_LOD = (15, 30)    # percent of the molecules: (best, worst) LoD95
# 5% is a mixed clone (three changes together) at 500x or more, which the minority-clone check
# sees; 50% is a 10 bp deletion on sup reads at 100x. A one-base change needs 22-30%.
SECOND_VERSION_LOD = (5, 50)
# What the sentence states (director, 5 Nov 2026): the second-version range without the mixed
# clone, whose 5% would read as if a one-base change were seen there, and the one-base range.
STATED_KINDS = ("snp", "del10", "sv500", "ins1k")
STATED_SECOND_VERSION_LOD = (15, 50)
ONE_BASE_LOD = (22, 30)
DEPTHS = "100x to 2,000x"


def _range(r: tuple[int, int]) -> str:
    return f"{r[0]}%" if r[0] == r[1] else f"{r[0]}-{r[1]}%"


def lod_sentence(mixture_checks: bool = True) -> str:
    """The limits in one sentence, for a report's methods. With the mixture checks switched
    off, it says that no minority was looked for instead."""
    if not mixture_checks:
        return ("The mixed-clone and second-plasmid checks were switched off for this run, so "
                "no second plasmid or second version of this plasmid was looked for.")
    return (f"A second plasmid in fewer than about {_range(SECOND_PLASMID_LOD)} of the "
            f"molecules, or a second version of this plasmid in fewer than about "
            f"{_range(STATED_SECOND_VERSION_LOD)}, may not be detected; a single-base "
            f"difference needs about {_range(ONE_BASE_LOD)} (measured on mixtures of real "
            f"nanopore reads at {DEPTHS}).")

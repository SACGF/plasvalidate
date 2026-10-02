"""The adaptive loop stops once enough assemblies land on the size anchor.

Without a >50% length majority the loop keeps drawing, so a handful of scattered short
mis-assemblies could force it to assemble the whole pool of 12 even after several
subsamples had already hit the design size. _anchor_confirmed stops it once
`anchor_confirm` (3) assemblies are within the reconcile tolerance of an anchor. Nothing
tested that rule where run_adaptive applies it: with it switched off the suite stayed green.
These run the real run_adaptive with the assembler faked to return a scripted length per
subsample, lengths spread so no cluster ever holds a majority.

Run:  python -m unittest tests.test_adaptive_anchor_stop -v
"""

from __future__ import annotations

import unittest

from tests._support import FakeAdaptiveRun

ANCHOR = 4690
# Off-size lengths: more than the 2% reconcile tolerance apart, so none clusters with another,
# and none near 1/2, 1/3 or 1/4 of the anchor, so no repeat collapse is read into them.
ON = ANCHOR
HITS_AT_1_4_7 = [ON, 3100, 2800, ON, 3900, 5600, ON, 6400, 2000, 3500, 7200, 5100]
TWO_HITS_ONLY = [ON, 3100, 2800, ON, 3900, 5600, 6600, 6400, 2000, 3500, 7200, 5100]


class _Scripted(FakeAdaptiveRun):
    """FakeAdaptiveRun whose primary assembler returns ``lengths[i]`` for the i-th assembly."""

    def __init__(self, test, lengths):
        super().__init__(test, predicted=ANCHOR)
        self.lengths = list(lengths)

    def _primary(self, subname, reads_path, out_dir, **kw):
        self.primary_calls.append(kw)
        return self._write(subname, out_dir, self.lengths[len(self.primary_calls) - 1])


def _assemblies(test, lengths, **config) -> int:
    fake = _Scripted(test, lengths)
    config = {"subsamples": 4, "max_subsamples": 12, **config}
    fake.run(hard_retry=False, fallback_assembler="none", read_consensus_enabled=False,
             **config)
    return len(fake.primary_calls)


class TestAnchorConfirmedStop(unittest.TestCase):
    def test_three_assemblies_on_the_anchor_stop_the_loop_without_a_majority(self):
        # hits at the 1st, 4th and 7th assembly: 3 of 7 is no majority, but 3 hits stop it
        self.assertEqual(_assemblies(self, HITS_AT_1_4_7), 7)

    def test_two_hits_are_not_enough_and_the_pool_is_drained(self):
        self.assertEqual(_assemblies(self, TWO_HITS_ONLY), 12)

    def test_the_configured_count_is_the_one_used(self):
        self.assertEqual(_assemblies(self, HITS_AT_1_4_7, anchor_confirm=4), 12)

    def test_a_cap_below_one_batch_is_the_number_assembled(self):
        # max_subsamples is a hard cap, smaller than the batch too: the portal accepts it
        self.assertEqual(_assemblies(self, TWO_HITS_ONLY, max_subsamples=3), 3)
        self.assertEqual(_assemblies(self, TWO_HITS_ONLY, max_subsamples=2), 2)


if __name__ == "__main__":
    unittest.main()

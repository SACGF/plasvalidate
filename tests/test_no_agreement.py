"""When no two subsample assemblies agree on a length, the size anchors alone pick one, and on a
long repeat that can be a mis-assembled multimer cut to size. ELP p12 (22,256 bp) on 4 threads
in 1.3.3: eight assemblies from 19.6 to 44 kb, a 44 kb dimer halved to 22,096 bp was the draft,
and 22,012 bp was delivered. The read-guided consensus, which was exact on one thread, is the
draft to take then, when it passes its gates and lands on size.

Run:  python -m unittest tests.test_no_agreement -v
"""

from __future__ import annotations

import unittest

from tests.test_repeat_collapse import _ASM, _RC, _Harness, _run, _subs
from validation_engine.steps import reconcile as R
from validation_engine.steps.reconcile import SubAssembly

# The 1.3.3 run's assemblies after de-concatenation (sub12's 44,191 bp dimer halved).
P12_4T = [24407, 38864, 19567, 23499, 22968, 25163, 22096, 25895]


class TestNoTwoAgree(unittest.TestCase):
    def test_p12_on_four_threads(self):
        self.assertTrue(R.no_two_agree(_subs(*P12_4T), 0.02))

    def test_two_that_agree_are_a_consensus(self):
        self.assertFalse(R.no_two_agree(_subs(24407, 38864, 19567, 22096, 22100), 0.02))

    def test_fewer_than_three_assemblies_say_nothing(self):
        self.assertFalse(R.no_two_agree(_subs(24407, 38864), 0.02))

    def test_failed_assemblies_are_not_counted(self):
        subs = _subs(24407, 38864) + [SubAssembly("bc.sub9", None, False, 1, assembler="miniasm")]
        self.assertFalse(R.no_two_agree(subs, 0.02))

    def test_the_read_consensus_is_not_an_assembly(self):
        # p11 on one thread: three scattered assemblies and the read consensus
        subs = _subs(7246, 8741, 547) + [SubAssembly("bc.readpoa", 1970, True, 1,
                                                      assembler="read-poa")]
        self.assertTrue(R.no_two_agree(subs, 0.02))
        subs = _subs(7246, 8741) + [SubAssembly("bc.readpoa", 7250, True, 1,
                                                 assembler="read-poa")]
        self.assertFalse(R.no_two_agree(subs, 0.02))

    def test_a_tight_spread_within_tolerance_agrees(self):
        self.assertFalse(R.no_two_agree(_subs(4976, 5089, 4976, 4984), 0.02))   # ELP p07


class TestScatteredAssembliesTakeTheReadConsensus(unittest.TestCase):
    def test_p12_takes_the_read_consensus(self):
        h = _Harness(P12_4T, rc_len=22256, predicted=22129)
        rec, emitted = _run(h, subsamples=4, max_subsamples=8)
        self.assertEqual(h.asm_calls, 8)               # the whole pool, as before
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual(rec.status, "ok")
        self.assertEqual(rec.assembler, "read-poa")
        self.assertEqual(rec.consensus_length, 22256)
        self.assertEqual(emitted, _RC[:22256])
        self.assertEqual(rec.repeat_collapse, "")      # not a collapse: nothing for QC to warn

    def test_an_off_size_read_consensus_leaves_the_assemblies_to_decide(self):
        h = _Harness(P12_4T, rc_len=30000, predicted=22129)
        rec, emitted = _run(h, subsamples=4, max_subsamples=8)
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual(rec.assembler, "miniasm")
        self.assertEqual(rec.consensus_length, 22096)
        self.assertEqual(emitted, _ASM[:22096])

    def test_a_refused_read_consensus_leaves_the_assemblies_to_decide(self):
        h = _Harness(P12_4T, rc_len=None, predicted=22129)
        rec, emitted = _run(h, subsamples=4, max_subsamples=8)
        self.assertEqual(h.rc_calls, 1)
        self.assertEqual((rec.assembler, rec.consensus_length, rec.agreement),
                         ("miniasm", 22096, "1/8"))

    def test_disabled_read_consensus_is_respected(self):
        h = _Harness(P12_4T, rc_len=22256, predicted=22129)
        rec, _ = _run(h, subsamples=4, max_subsamples=8, read_consensus_enabled=False)
        self.assertEqual(h.rc_calls, 0)
        self.assertEqual(rec.consensus_length, 22096)

    def test_a_pool_that_converges_keeps_its_assembly(self):
        # barcode11 (a mixture) on FBC24981: the first four scatter, the pool then agrees
        h = _Harness([6984, 7208, 6134, 6292, 6850, 6596, 7047, 6208, 6584, 6465, 6245, 7217],
                     rc_len=7221, predicted=7150)
        rec, emitted = _run(h, subsamples=4, max_subsamples=12)
        self.assertEqual(h.rc_calls, 0)
        self.assertEqual(rec.assembler, "miniasm")
        self.assertEqual(emitted, _ASM[:7208])

    def test_agreeing_assemblies_never_build_a_read_consensus(self):
        h = _Harness([22256, 22256, 22255, 22256], rc_len=22256, predicted=22129)
        rec, _ = _run(h)
        self.assertEqual(h.rc_calls, 0)
        self.assertEqual(rec.assembler, "miniasm")


if __name__ == "__main__":
    unittest.main()

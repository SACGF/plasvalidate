"""Reconcile orientation consensus (inverted-repeat fix, barcode17).

Tool-free: exercises reorient_representative with an INJECTED orient_of, so no mappy. An
internal inverted repeat lets Flye assemble a segment either way; if the winning length
cluster splits on orientation and the chosen representative is the minority one, we must
swap to the majority orientation (else we emit an inverted plasmid, as barcode17 did).

Run:  python -m unittest tests.test_reconcile_orientation -v
"""

from __future__ import annotations

import unittest

from validation_engine.steps.reconcile import SubAssembly, reorient_representative


def M(name, length, circ=True, copies=1):
    return SubAssembly(name, length, circ, copies)


class TestReorientRepresentative(unittest.TestCase):
    def test_swaps_when_rep_is_minority_orientation(self):
        # barcode17: sub8 (rep) is inverted; sub1/sub5 are the correct (majority) orientation.
        subs = [M("sub1", 7226), M("sub5", 7221), M("sub8", 7222)]
        rep = subs[2]
        orient = {"sub1": -1, "sub5": -1}     # both opposite to rep; rep itself is +1
        new = reorient_representative(rep, subs, "/x", 0.02,
                                      orient_of=lambda m: orient.get(m.subname, 0))
        self.assertNotEqual(new.subname, "sub8")            # swapped away from inverted
        self.assertEqual(new.subname, "sub5")               # nearest cluster median (7222) among opp

    def test_noop_when_all_same_orientation(self):
        subs = [M("sub1", 7221), M("sub5", 7221), M("sub8", 7222)]
        rep = subs[2]
        new = reorient_representative(rep, subs, "/x", 0.02,
                                      orient_of=lambda m: 1)   # all agree with rep
        self.assertEqual(new.subname, "sub8")               # unchanged

    def test_noop_when_too_few_members(self):
        subs = [M("sub8", 7222), M("sub1", 7226)]           # only 2 in cluster (< min 3)
        rep = subs[0]
        new = reorient_representative(rep, subs, "/x", 0.02, orient_of=lambda m: -1)
        self.assertEqual(new.subname, "sub8")

    def test_noop_on_tie(self):
        # rep(+1) + one same(+1) vs one opp(-1): opp is not a STRICT majority -> no swap.
        subs = [M("sub8", 7222), M("sub1", 7221), M("sub5", 7221)]
        rep = subs[0]
        orient = {"sub1": 1, "sub5": -1}
        new = reorient_representative(rep, subs, "/x", 0.02,
                                      orient_of=lambda m: orient.get(m.subname, 0))
        self.assertEqual(new.subname, "sub8")

    def test_out_of_cluster_members_ignored(self):
        # a differently-sized dimer subassembly is not part of the length cluster and must
        # not participate in the orientation vote.
        subs = [M("sub8", 7222), M("sub1", 7221), M("sub5", 7221), M("sub3", 13648)]
        rep = subs[0]
        orient = {"sub1": -1, "sub5": -1, "sub3": -1}
        new = reorient_representative(rep, subs, "/x", 0.02,
                                      orient_of=lambda m: orient.get(m.subname, 0))
        self.assertIn(new.subname, ("sub1", "sub5"))        # swapped to a same-length majority member


if __name__ == "__main__":
    unittest.main(verbosity=2)

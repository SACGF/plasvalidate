"""One reference check for the command line and the portal.

The portal's reference validation used its own rule (WARN for any difference above 95%
identity) on its own comparison, so one SNP the command line FAILs, and lists with the reads
behind it, came out WARN in the portal with a count and nothing else. Both now call
reference_validation.reference_verdict: the engine's comparison, and QC's rules for it.

Run:  python -m unittest tests.test_reference_validation -v
"""

from __future__ import annotations

import random
import unittest

from tests._support import requires_mappy


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


DESIGN = _plain(5000, 1)


def _snp(seq: str, i: int) -> str:
    return seq[:i] + ("A" if seq[i] != "A" else "C") + seq[i + 1:]


@requires_mappy
class TestVerdict(unittest.TestCase):
    def _check(self, assembly, reference=DESIGN, **kw):
        from validation_engine.reference_validation import reference_verdict
        return reference_verdict(assembly, reference, **kw)

    def test_one_substitution_fails_and_is_listed(self):
        r = self._check(_snp(DESIGN, 2500))
        self.assertEqual(r.verdict, "FAIL")
        self.assertEqual(len(r.differences), 1)
        d = r.differences[0]
        self.assertEqual((d["kind"], d["plasmid_pos"]), ("SNP", 2501))
        self.assertTrue(any(x.startswith("differs from the reference at 1 position")
                            for x in r.failures), r.failures)

    def test_many_differences_are_one_fail_not_an_identity_warning_too(self):
        # the differences say it, with the identity; a second "identity < 99%" line only
        # repeated it
        clone = DESIGN
        for i in range(100, 4900, 80):
            clone = _snp(clone, i)
        r = self._check(clone)
        self.assertLess(r.identity, 99.0)
        self.assertEqual((r.verdict, r.warnings), ("FAIL", []))

    def test_a_small_deletion_fails(self):
        r = self._check(DESIGN[:3000] + DESIGN[3003:])
        self.assertEqual(r.verdict, "FAIL")
        self.assertEqual([d["kind"] for d in r.differences], ["DEL"])

    def test_the_same_plasmid_rotated_and_flipped_passes(self):
        comp = str.maketrans("ACGT", "TGCA")
        r = self._check((DESIGN[1234:] + DESIGN[:1234]).translate(comp)[::-1])
        self.assertEqual((r.verdict, r.differences, r.reasons), ("PASS", [], []))

    def test_the_wrong_design_fails(self):
        r = self._check(_plain(5000, 2))
        self.assertEqual(r.verdict, "FAIL")
        self.assertIn("assembly does not align to the supplied reference", r.failures)

    def test_an_insert_is_a_region_check(self):
        r = self._check(DESIGN, DESIGN[2000:2400])
        self.assertEqual(r.verdict, "WARN")
        self.assertEqual(r.status, "region")
        self.assertTrue(any("covers only 8% of the plasmid" in w for w in r.warnings), r.warnings)

    def test_a_design_missing_part_of_the_plasmid_fails(self):
        r = self._check(DESIGN, DESIGN[:3000])
        self.assertEqual(r.verdict, "FAIL")
        self.assertTrue(any("covers only 60% of the plasmid" in f for f in r.failures),
                        r.failures)

    def test_reads_behind_a_difference_come_from_the_support_track(self):
        assembly = _snp(DESIGN, 2500)
        track = []
        for i, b in enumerate(assembly):
            c = {"A": 0, "C": 0, "G": 0, "T": 0}
            c[b] = 1000
            if i == 2500:
                c[b], c[DESIGN[2500]] = 690, 310
            track.append({"pos": str(i), "base": b, "depth": "1000",
                          **{k: str(v) for k, v in c.items()}, "md": "0", "ins": "0"})
        r = self._check(assembly, support_rows=track)
        d = r.differences[0]
        self.assertAlmostEqual(d["plasmid_share"], 0.69)
        self.assertAlmostEqual(d["reference_share"], 0.31)
        self.assertTrue(d["reading"].startswith("31% of reads carry the reference's version"))

    def test_a_track_for_another_sequence_is_not_used(self):
        track = [{"pos": str(i), "base": "A", "depth": "10", "A": "10", "C": "0", "G": "0",
                  "T": "0", "md": "0", "ins": "0"} for i in range(5000)]
        r = self._check(_snp(DESIGN, 2500), support_rows=track)
        self.assertIsNone(r.differences[0]["plasmid_share"])
        self.assertFalse(r.read_shares)


class TestQcRulesAreShared(unittest.TestCase):
    """qc.py's reference block and the portal apply the same rule function."""

    def test_qc_uses_the_shared_rules(self):
        from validation_engine import qc
        from validation_engine import reference_validation as rv
        rec = qc.QCRecord(barcode="bc", assembled=True, length=5000, expected_size=5000,
                          read_estimate=5000, features=5, coverage=60, unique_coverage=200,
                          target_coverage=60, consensus_depth=500, circular=True,
                          ref_status="ok", ref_identity=99.98, ref_variants=1, ref_len=5000,
                          ref_plasmid_covered=1.0, ref_covered=1.0,
                          ref_differences=["base 2,501: A here, G in the reference"])
        qc.evaluate(rec)
        fail, warn = rv.reference_reasons(
            status="ok", identity=99.98, n_differences=1, ref_len=5000, plasmid_len=5000,
            plasmid_covered=1.0, ref_covered=1.0,
            difference_texts=["base 2,501: A here, G in the reference"])
        self.assertEqual(fail, [f for f in rec.failures if "reference" in f])
        self.assertEqual(warn, [])


if __name__ == "__main__":
    unittest.main()

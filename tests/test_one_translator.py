"""One codon translator for both reports.

The assembly report (steps.variants._protein_change) and the validation report
(consequence._substitution) each kept a codon table and their own reading of a codon, so
the two could disagree. The variants step now asks consequence. This checks, on random genes
on either strand and across base 1, that what it says matches Biopython's translation of the
gene before and after the change.

Run:  python -m unittest tests.test_one_translator -v
"""

from __future__ import annotations

import random
import unittest

from validation_engine.consequence import _substitution
from validation_engine.steps.variants import Variant, _protein_change

try:
    from Bio.Seq import Seq
except ImportError:                                 # pragma: no cover - the genbank extra
    Seq = None

_AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
        "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
        "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "*"}
_COMP = str.maketrans("ACGT", "TGCA")


def _gene(seq: str, f) -> str:
    """The gene's bases in reading order (feature: name, type, start, end, strand)."""
    n, (s, e, strand) = len(seq), (f[2], f[3], f[4])
    span = list(range(s, e + 1)) if s <= e else list(range(s, n + 1)) + list(range(1, e + 1))
    bases = "".join(seq[p - 1] for p in span)
    return bases[::-1].translate(_COMP) if strand == -1 else bases


@unittest.skipIf(Seq is None, "needs Biopython")
class OneTranslatorTest(unittest.TestCase):
    def test_against_biopython(self):
        rng = random.Random(11)
        checked = 0
        for trial in range(300):
            n = 600
            seq = "".join(rng.choice("ACGT") for _ in range(n))
            length = 3 * rng.randrange(20, 60)
            start = rng.randrange(1, n + 1)
            end = (start + length - 2) % n + 1             # may cross base 1
            f = ("gene", "CDS", start, end, rng.choice((1, -1)), "")
            span = (list(range(start, end + 1)) if start <= end
                    else list(range(start, n + 1)) + list(range(1, end + 1)))
            pos = rng.choice(span)
            ref = seq[pos - 1]
            alt = rng.choice([b for b in "ACGT" if b != ref])
            clone = seq[:pos - 1] + alt + seq[pos:]
            v = Variant(pos=pos, kind="SNP", ref=ref, alt=alt, plasmid_pos=pos)
            said = _protein_change(v, f, clone)
            before = str(Seq(_gene(seq, f)).translate())
            after = str(Seq(_gene(clone, f)).translate())
            k = next(i for i, (x, y) in enumerate(zip(before, after)) if x != y) \
                if before != after else None
            if k is None:
                # silent: the codon holding the change
                gpos = (span if f[4] == 1 else span[::-1]).index(pos)
                no = gpos // 3 + 1
                self.assertEqual(said, f"synonymous {_AA3[before[no - 1]]}{no}", trial)
            else:
                a, b, no = _AA3[before[k]], _AA3[after[k]], k + 1
                want = (f"nonsense {a}{no}*" if b == "*" else
                        f"stop lost *{no}{b}" if a == "*" else f"missense {a}{no}{b}")
                self.assertEqual(said, want, trial)
            # and the validation report says the same about it
            c = _substitution({"plasmid_pos": pos, "plasmid": alt}, f, clone, {pos: ref})
            self.assertEqual(c["codon_no"], int("".join(ch for ch in said.split()[-1]
                                                         if ch.isdigit())))
            checked += 1
        self.assertEqual(checked, 300)


if __name__ == "__main__":
    unittest.main()

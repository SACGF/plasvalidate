"""When two length clusters are as close to the size anchors on both tests, the length rules take
the longer one (mis-assemblies mostly err short, Feature 03). ELP p07 (4,976 bp) in 1.3.3 drew a
lone 5,089 bp assembly, a repeat copy no read has, over three that agreed at 4,976-4,984 bp, and
the sequence delivered was wrong. When the longer one wins over a cluster with more members, the
reads now decide; a tied or thin vote keeps the rules' choice.

Run:  python -m unittest tests.test_read_tie_break -v
"""

from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from tests._support import requires_mappy
from tests.test_repeat_collapse import _ASM, _Harness, _run, _subs
from validation_engine import adaptive
from validation_engine.steps import reconcile as R

P07 = [4976, 5089, 4976, 4984]          # 1.3.3's assemblies; the reads peak at 5,040


def _comp(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _reads(seq: str, n: int = 120, seed: int = 7, err: float = 0.03) -> str:
    """Full-length reads of circular *seq* from random starts, either strand, with substitutions."""
    rng = random.Random(seed)
    out = []
    for i in range(n):
        k = rng.randrange(len(seq))
        read = seq[k:] + seq[:k]
        read = "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < err else b
                       for b in read)
        if rng.random() < 0.5:
            read = _comp(read)
        out.append(f"@read{i}\n{read}\n+\n{'I' * len(read)}\n")
    return "".join(out)


def _write(text: str) -> Path:
    p = Path(tempfile.mkdtemp()) / "reads.fastq"
    p.write_text(text)
    return p


class TestPassedOver(unittest.TestCase):
    def test_p07(self):
        chosen, rival = R.passed_over(_subs(*P07), 0.02, predicted=5040)
        self.assertEqual(sorted(m.length for m in chosen), [5089])
        self.assertEqual(sorted(m.length for m in rival), [4976, 4976, 4984])

    def test_the_longer_with_as_many_members_is_no_tie(self):
        self.assertIsNone(R.passed_over(_subs(4976, 5089, 5089), 0.02, predicted=5040))

    def test_clusters_unequally_close_are_no_tie(self):
        # 4,880 is 3.2% short of the anchor: the rules decide on closeness, not length
        self.assertIsNone(R.passed_over(_subs(4880, 4880, 4880, 5040), 0.02, predicted=5040))

    def test_no_anchor_no_tie(self):
        self.assertIsNone(R.passed_over(_subs(*P07), 0.02))

    def test_it_names_the_cluster_choose_consensus_takes(self):
        _, rep, _, _ = R.choose_consensus(_subs(*P07), 0.02, predicted=5040)
        chosen, _ = R.passed_over(_subs(*P07), 0.02, predicted=5040)
        self.assertIn(rep.length, [m.length for m in chosen])


@requires_mappy
class TestReadVote(unittest.TestCase):
    def setUp(self):
        rng = random.Random(3)
        self.design = "".join(rng.choice("ACGT") for _ in range(4000))
        unit = self.design[2000:2046]
        self.longer = self.design[:2046] + unit + self.design[2046:]   # one copy more

    def test_reads_of_the_design_vote_for_it(self):
        reads = _write(_reads(self.design))
        for_design, for_longer = R.read_vote(reads, self.design, self.longer)
        self.assertGreater(for_design, 100)
        self.assertLess(for_longer, 5)

    def test_the_same_vote_whatever_the_file_order(self):
        text = _reads(self.design, n=300)
        records = [text.split("\n")[i:i + 4] for i in range(0, len(text.split("\n")) - 1, 4)]
        random.Random(1).shuffle(records)
        shuffled = "".join("\n".join(r) + "\n" for r in records)
        self.assertEqual(R.read_vote(_write(text), self.design, self.longer),
                         R.read_vote(_write(shuffled), self.design, self.longer))

    def test_it_draws_at_most_its_reads(self):
        a, b = R.read_vote(_write(_reads(self.design, n=300)), self.design, self.longer,
                           n_reads=50)
        self.assertLessEqual(a + b, 50)


class _TieHarness(_Harness):
    """The repeat-collapse harness with the barcode's reads in a real file."""

    def __init__(self, lengths, reads_text, **kw):
        super().__init__(lengths, **kw)
        self.reads_path = _write(reads_text)

    def __enter__(self):
        super().__enter__()
        adaptive.find_barcode_files = lambda d: [("barcode", self.reads_path)]
        return self


@requires_mappy
class TestTheReadsDecideTheDraft(unittest.TestCase):
    def test_p07_takes_the_cluster_the_reads_match(self):
        # the assemblies are prefixes of one random sequence: 4,976 bp is the molecule here
        h = _TieHarness(P07, _reads(_ASM[:4976]), predicted=5040)
        rec, emitted = _run(h)
        self.assertEqual(rec.consensus_length, 4976)
        self.assertEqual(emitted, _ASM[:4976])
        self.assertEqual(rec.agreement, "3/4")

    def test_reads_of_the_longer_keep_it(self):
        h = _TieHarness(P07, _reads(_ASM[:5089]), predicted=5040)
        rec, emitted = _run(h)
        self.assertEqual(rec.consensus_length, 5089)
        self.assertEqual(rec.agreement, "1/4")

    def test_too_few_reads_keep_the_rules_choice(self):
        h = _TieHarness(P07, _reads(_ASM[:4976], n=10), predicted=5040)
        rec, _ = _run(h)
        self.assertEqual(rec.consensus_length, 5089)

    def test_no_reads_file_keeps_the_rules_choice(self):
        h = _Harness(P07, predicted=5040)          # its reads path doesn't exist
        rec, _ = _run(h)
        self.assertEqual(rec.consensus_length, 5089)

    def test_no_tie_no_vote(self):
        h = _TieHarness([4976, 4976, 4976, 4984], _reads(_ASM[:5089]), predicted=5040)
        rec, emitted = _run(h)
        self.assertEqual(rec.consensus_length, 4976)


if __name__ == "__main__":
    unittest.main()

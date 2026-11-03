"""Two clones of a run side by side (#25, plasvalidate/compare.py).

"I picked two colonies of the same design: are they the same, and if not, where do they
differ and which should I keep?" Ticking two samples on the run page offers Compare; the page
says whether the delivered sequences are identical and lists each difference (its place on
each, the change, what it does, the reads behind it in each sample), with both maps.

Run (web env, repo root):  python -m unittest tests_web.test_compare_clones -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
import json
import random
import tempfile
import unittest
from pathlib import Path

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, compare, models

from tests_web.harness import PortalTest

try:
    import mappy  # noqa: F401
except ImportError:                                   # pragma: no cover
    mappy = None

_COMP = str.maketrans("ACGT", "TGCA")


def _plasmid(seed=7, n=3000):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _track(seq: str, depth=200, other: dict | None = None) -> str:
    """A per-base support track: nearly every read carries the sequence's base; *other*
    {1-based position: (base, reads)} puts a share of reads on another base."""
    lines = ["pos\tbase\tA\tC\tG\tT\tdel\tins\tdepth"]
    for i, b in enumerate(seq, 1):
        counts = dict.fromkeys("ACGT", 0)
        counts[b] = depth
        if other and i in other:
            alt, n = other[i]
            counts[alt], counts[b] = n, depth - n
        lines.append(f"{i}\t{b}\t{counts['A']}\t{counts['C']}\t{counts['G']}\t{counts['T']}\t0\t0\t{depth}")
    return "\n".join(lines) + "\n"


@unittest.skipIf(mappy is None, "needs mappy")
class CompareTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.run_, self.samples = self.make_run(4, job_status=models.JOB_DONE)
        self.a_seq = _plasmid()
        swap = "A" if self.a_seq[1199] != "A" else "C"
        # B: one substitution at 1,200 and 12 bases gone after 2,000, turned and read from the
        # other strand, as a clone can come out of its own run
        b = self.a_seq[:1199] + swap + self.a_seq[1200:2000] + self.a_seq[2012:]
        self.swap = swap
        self.b_seq = (b[700:] + b[:700]).translate(_COMP)[::-1]
        self.root = Path(tempfile.mkdtemp(prefix="pv-cmp-"))
        a_track = _track(self.a_seq, other={1200: (swap, 6)})     # 3% of A's reads: B's base
        self._finish(self.samples[0], self.a_seq, a_track, verdict="PASS")
        self._finish(self.samples[1], self.b_seq, _track(self.b_seq), verdict="FAIL")
        self._finish(self.samples[2], self.a_seq, _track(self.a_seq), verdict="PASS")
        owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def _finish(self, s, seq, track, verdict):
        d = self.root / s.barcode
        (d / "support").mkdir(parents=True)
        (d / f"{s.alias}.final.fasta").write_text(f">{s.alias}\n{seq}\n")
        (d / "support" / f"{s.barcode}.base_support.tsv").write_text(track)
        s.job.deliverables_path = str(d)
        s.job.verdict = verdict
        s.job.finished_at = dt.datetime(2026, 11, 3, tzinfo=dt.timezone.utc)
        self.db.commit()

    def _get(self, a, b, **kw):
        q = "&".join(f"{k}={v}" for k, v in {"a": a.id, "b": b.id, **kw}.items())
        return self.client.get(f"/runs/{self.run_.id}/compare?{q}")

    def test_identical_clones(self):
        s1, _, s3, _ = self.samples
        r = compare.compare(s1, s3)
        self.assertEqual(r["summary"], "s1 and s3 are identical (3,000 bp).")
        self.assertEqual(r["differences"], [])

    def test_where_two_clones_differ_and_the_reads_in_each(self):
        s1, s2, _, _ = self.samples
        r = compare.compare(s1, s2)
        self.assertTrue(r["same_plasmid"])
        kinds = sorted(d["kind"] for d in r["differences"])
        self.assertEqual(kinds, ["DEL", "SNP"])             # B lacks 12 of A's bases
        snp = next(d for d in r["differences"] if d["kind"] == "SNP")
        self.assertEqual(snp["pos_a"], 1200)                  # on A, whatever B's turn and strand
        self.assertEqual(snp["a"], self.a_seq[1199])
        self.assertAlmostEqual(snp["a_share"], 194 / 200)     # A's reads: its own base
        self.assertAlmostEqual(snp["a_share_other"], 6 / 200)  # and a few with B's
        self.assertAlmostEqual(snp["b_share"], 1.0)
        gap = next(d for d in r["differences"] if d["kind"] != "SNP")
        self.assertIn("12 bases", gap["change"])
        self.assertTrue(r["summary"].startswith("s1 and s2 differ at 2 positions ("), r["summary"])

    def test_the_better_verdict_is_the_frame_unless_swapped(self):
        s1, s2, _, _ = self.samples
        self.assertEqual(compare.order(s2, s1), (s1, s2))     # PASS before FAIL
        page = self._get(s2, s1).text
        self.assertIn(f"/runs/{self.run_.id}/compare?a={s2.id}&amp;b={s1.id}&amp;fixed=1", page)
        self.assertLess(page.index(">s1</b>"), page.index(">s2</b>"))
        page = self._get(s2, s1, fixed=1).text
        self.assertLess(page.index(">s2</b>"), page.index(">s1</b>"))

    def test_the_page_its_maps_and_downloads(self):
        s1, s2, _, _ = self.samples
        page = self._get(s1, s2).text
        self.assertIn("differ at 2 positions", page)
        self.assertEqual(page.count('<svg class="cmpmap"'), 2)
        self.assertEqual(page.count('class="cmpmark" data-d="1"'), 2)   # on both maps
        tsv = self.client.get(f"/runs/{self.run_.id}/compare.tsv?a={s1.id}&b={s2.id}")
        self.assertEqual(tsv.status_code, 200)
        self.assertEqual(len(tsv.text.splitlines()), 3)
        fa = self.client.get(f"/runs/{self.run_.id}/compare.fasta?a={s1.id}&b={s2.id}").text
        self.assertEqual(fa.count(">"), 2)
        self.assertEqual("".join(fa.split(">s2\n")[1].split()), self.b_seq)

    def test_a_typed_name_never_becomes_a_formula(self):
        s1, s2, _, _ = self.samples
        r = compare.compare(s1, s2)
        r["differences"][0]["where"] = "=HYPERLINK(1)"          # a feature name someone typed
        cells = [c for line in compare.tsv(r).splitlines() for c in line.split("\t")]
        self.assertIn("'=HYPERLINK(1)", cells)
        self.assertFalse(any(c.startswith(("=", "+", "@")) for c in cells))

    def test_different_plasmids(self):
        s1, _, s3, _ = self.samples
        self._finish_other(s3)
        r = compare.compare(s1, s3)
        self.assertFalse(r["same_plasmid"])
        self.assertTrue(r["summary"].startswith("s1 and s3 are different plasmids"), r["summary"])
        self.assertNotIn("cmpmap", self._get(s1, s3).text)

    def _finish_other(self, s):
        seq = _plasmid(seed=99)
        Path(s.job.deliverables_path, f"{s.alias}.final.fasta").write_text(f">x\n{seq}\n")
        Path(s.job.deliverables_path, "support", f"{s.barcode}.base_support.tsv").write_text(_track(seq))
        s.job.finished_at = dt.datetime(2026, 11, 4, tzinfo=dt.timezone.utc)   # a re-run
        self.db.commit()

    def test_kept_and_a_rerun_is_noticed(self):
        s1, _, s3, _ = self.samples
        compare.compare(s1, s3)
        kept = Path(s1.job.deliverables_path) / "compare" / f"{s3.id}.json"
        self.assertTrue(kept.is_file())
        self._finish_other(s3)                                # s3 re-run: another plasmid
        self.assertFalse(compare.compare(s1, s3)["same_plasmid"])
        self.assertIn("2026-11-04", json.loads(kept.read_text())["key"])

    def test_what_cannot_be_compared(self):
        s1, s2, s3, s4 = self.samples
        s4.job.status = models.JOB_RUNNING
        s3.role = models.ROLE_NEGATIVE
        self.db.commit()
        self.assertIn("s4 hasn&#39;t finished", self._get(s1, s4).text)
        self.assertIn("s3 is a blank well", self._get(s1, s3).text)
        # not two samples of this run: nothing to see
        self.assertEqual(self._get(s1, s1).status_code, 404)
        other_run, (stranger,) = self.make_run(1, job_status=models.JOB_DONE)
        self.assertEqual(self._get(s1, stranger).status_code, 404)

    def test_someone_who_cant_see_the_run_gets_nothing(self):
        s1, s2, _, _ = self.samples
        other = models.User(email="nosy@t.test", password_hash="x")
        self.db.add(other)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: other
        self.assertEqual(self._get(s1, s2).status_code, 404)
        self.assertEqual(self.client.get(
            f"/runs/{self.run_.id}/compare.fasta?a={s1.id}&b={s2.id}").status_code, 404)

    def test_the_run_page_offers_it(self):
        self.run_.submitted = True
        self.db.commit()
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn('class="ghost cmpbtn" data-run="%d" disabled' % self.run_.id, page)


if __name__ == "__main__":
    unittest.main()

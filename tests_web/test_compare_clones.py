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


class _Clones(PortalTest):
    """A run of four samples: s1 and s3 the same plasmid, s2 with a substitution and 12 bases
    gone, turned and read from the other strand."""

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
        d = self.root / f"{s.id}_{s.barcode}"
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



@unittest.skipIf(mappy is None, "needs mappy")
class CompareTest(_Clones):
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
        # without the reads' kept alignments (a sample run before #7) the gap has no share
        self.assertIsNone(gap["b_share"])
        self.assertTrue(any("alignments weren't kept" in c for c in r["context"]),
                        r["context"])

    def _keep_alignments(self, s, seq):
        """The alignments a run keeps (read_alignments, #7): 40 whole reads from
        different starts, each as the delivered sequence."""
        from validation_engine import read_alignments
        w = read_alignments.Writer(
            read_alignments.path_for(Path(s.job.deliverables_path) / "support", s.barcode), seq)
        w.add([(start, 1, [[len(seq), 0]]) for start in range(0, 2000, 50)])
        w.close()

    def test_a_gap_gets_the_reads_in_each_from_the_kept_alignments(self):
        s1, s2, _, _ = self.samples
        self._keep_alignments(s1, self.a_seq)
        self._keep_alignments(s2, self.b_seq)
        r = compare.compare(s1, s2)
        gap = next(d for d in r["differences"] if d["kind"] != "SNP")
        self.assertAlmostEqual(gap["b_share"], 1.0)           # B's reads lack the 12 bases
        self.assertAlmostEqual(gap["a_share"], 1.0)           # A's reads hold them
        self.assertGreater(gap["b_depth"], 30)
        self.assertFalse(any("weren't kept" in c for c in r["context"]), r["context"])

    def test_bases_and_summary_are_as_a_reads_them(self):
        # B came out on A's other strand: a deletion's bases were turned twice, and the
        # summary gave B's positions while the table gave A's
        s1, s2, _, _ = self.samples
        r = compare.compare(s1, s2)
        gap = next(d for d in r["differences"] if d["kind"] == "DEL")
        self.assertEqual(gap["a"], self.a_seq[gap["pos_a"]:gap["pos_a"] + 12])
        snp = next(d for d in r["differences"] if d["kind"] == "SNP")
        self.assertEqual(snp["b"], self.swap)
        self.assertIn(f"at {gap['pos_a']:,}", r["summary"])
        self.assertIn(f"{self.a_seq[1199]}\u2192{self.swap} at 1,200", r["summary"])

    def test_a_short_clone_is_a_different_plasmid_either_way_round(self):
        s1, _, s3, _ = self.samples
        short = self.a_seq[:1200]
        Path(s3.job.deliverables_path, f"{s3.alias}.final.fasta").write_text(f">x\n{short}\n")
        Path(s3.job.deliverables_path, "support", f"{s3.barcode}.base_support.tsv").write_text(_track(short))
        s3.job.finished_at = dt.datetime(2026, 11, 5, tzinfo=dt.timezone.utc)
        self.db.commit()
        for a, b in ((s1, s3), (s3, s1)):
            r = compare.compare(a, b)
            self.assertFalse(r["same_plasmid"], r["summary"])
            self.assertIn("are different plasmids: only 40% of s1 matches the other", r["summary"])

    def test_one_difference_in_a_long_plasmid_is_not_100_percent(self):
        self.assertEqual(compare._pct_floor(99.996), "99.99%")
        self.assertEqual(compare._pct_floor(99.9), "99.90%")

    def test_each_samples_reads_and_depth(self):
        s1, s2, _, _ = self.samples
        snp = next(d for d in compare.compare(s1, s2)["differences"] if d["kind"] == "SNP")
        self.assertEqual((snp["a_depth"], snp["b_depth"]), (200, 200))
        page = self._get(s1, s2).text
        self.assertIn("of 200 reads", page)

    def test_an_edited_alias_is_not_kept_from_before(self):
        s1, s2, _, _ = self.samples
        compare.compare(s1, s2)
        s2.alias = "clone7"
        self.db.commit()
        self.assertEqual(compare.compare(s1, s2)["b"]["name"], "clone7")

    def test_the_better_verdict_is_the_frame_unless_swapped(self):
        s1, s2, _, _ = self.samples
        self.assertEqual(compare.order(s2, s1), (s1, s2))     # PASS before FAIL
        page = self._get(s2, s1).text
        self.assertIn(f"/compare?a={s2.id}&amp;b={s1.id}&amp;fixed=1", page)
        self.assertLess(page.index(">s1</b>"), page.index(">s2</b>"))
        page = self._get(s2, s1, fixed=1).text
        self.assertLess(page.index(">s2</b>"), page.index(">s1</b>"))

    def test_the_page_its_maps_and_downloads(self):
        s1, s2, _, _ = self.samples
        page = self._get(s1, s2).text
        self.assertIn("differ at 2 positions", page)
        self.assertEqual(page.count('<svg class="cmpmap"'), 2)
        self.assertEqual(page.count('<a class="cmpmark" href="#cmpd-1" data-ds="1"'), 2)  # both maps
        self.assertIn('id="cmpd-1"', page)                                # the row it opens
        tsv = self.client.get(f"/runs/{self.run_.id}/compare.tsv?a={s1.id}&b={s2.id}")
        self.assertEqual(tsv.status_code, 200)
        self.assertEqual(len(tsv.text.splitlines()), 3)
        fa = self.client.get(f"/runs/{self.run_.id}/compare.fasta?a={s1.id}&b={s2.id}").text
        self.assertEqual(fa.count(">"), 2)
        self.assertEqual("".join(fa.split(">s2\n")[1].split()), self.b_seq)

    def test_each_position_opens_the_reads_in_each_report(self):
        """#39: a position on the Compare page opens that clone's report there."""
        s1, s2, _, _ = self.samples
        page = self._get(s1, s2).text
        r = compare.compare(s1, s2)
        snp = next(d for d in r["differences"] if d["kind"] == "SNP")
        self.assertIn(f'<a href="/r/{s1.public_id}#pos=1200" target="_blank"', page)
        self.assertIn(f'<a href="/r/{s2.public_id}#pos={snp["pos_b"]}" target="_blank"', page)
        gap = next(d for d in r["differences"] if d["kind"] != "SNP")
        self.assertIn(f'#pos={gap["pos_a"]},12"', page)           # A's 12 bases B lacks

    def test_readable_maps(self):
        """#40: close marks drawn as one, labels apart, a legend."""
        m = {"length": 10000, "marks": [{"n": 1, "at": 0.10}, {"n": 2, "at": 0.105},
                                        {"n": 3, "at": 0.108}, {"n": 4, "at": 0.5}],
             "arcs": [{"name": f"f{i}", "colour": "#0B6E64", "kind": "coding sequence",
                       "start": 0.20 + i * 0.001, "span": 0.03, "label": True} for i in range(4)]}
        out = compare.svg(m, "s1")
        self.assertIn('data-ds="1 2 3" aria-label="Differences 1-3"', out)
        self.assertIn('data-ds="4" aria-label="Difference 4"', out)
        ys = sorted(float(t.split('y="')[1].split('"')[0])
                    for t in out.split('class="cmplbl"')[0:-1] for t in [t.rsplit("<text", 1)[1]])
        self.assertTrue(all(b - a >= compare._LABEL_GAP - 0.01 for a, b in zip(ys, ys[1:])), ys)
        self.assertEqual(out.count('class="cmplead"'), 4)
        self.assertEqual(compare._numbers([3, 7]), "3, 7")
        self.assertEqual(compare.legend(m), [("#0B6E64", "coding sequence")])

    def test_each_difference_has_primers_and_a_digest(self):
        """#14 on the Compare page: primers either side on B, enzymes telling B from A."""
        s1, s2, _, _ = self.samples
        r = compare.compare(s1, s2)
        snp = next(d for d in r["differences"] if d["kind"] == "SNP")
        self.assertIn("primers_text", snp["confirm"])
        head = compare.tsv(r).splitlines()[0].split("\t")
        self.assertIn("forward_primer", head)
        self.assertIn('<details class="cmpaid">', self._get(s1, s2).text)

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
        self.assertTrue(r["summary"].startswith("s1 (3,000 bp) and s3 (3,000 bp) are different plasmids"),
                        r["summary"])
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
        s1 = self.samples[0]
        # each row says what the Compare banner needs: its name and run (console.js)
        self.assertIn(f'value="{s1.id}" aria-label="Select s1" data-name="s1" data-run="{self.run_.id}"', page)
        self.assertNotIn("cmpbtn", page)

    def test_two_runs_compared(self):
        s1 = self.samples[0]
        other_run, (t1,) = self.make_run(1, job_status=models.JOB_DONE)
        other_run.owner_id = self.run_.owner_id          # the same person's second run
        self.db.commit()
        self._finish(t1, self.a_seq, _track(self.a_seq), verdict="PASS")
        r = self.client.get(f"/compare?a={s1.id}&b={t1.id}")
        self.assertEqual(r.status_code, 200)
        self.assertIn("are identical (3,000 bp)", r.text)
        self.assertIn("run: test run", r.text)
        self.assertEqual(self.client.get(f"/compare.fasta?a={s1.id}&b={t1.id}").status_code, 200)

    def test_two_runs_need_both_to_be_yours(self):
        s1 = self.samples[0]
        stranger_run, (t1,) = self.make_run(1, job_status=models.JOB_DONE)   # another person's
        self._finish(t1, self.a_seq, _track(self.a_seq), verdict="PASS")
        for url in (f"/compare?a={s1.id}&b={t1.id}", f"/compare?a={t1.id}&b={s1.id}",
                    f"/compare.tsv?a={s1.id}&b={t1.id}", f"/compare.fasta?a={t1.id}&b={s1.id}"):
            self.assertEqual(self.client.get(url).status_code, 404, url)


if __name__ == "__main__":
    unittest.main()


@unittest.skipIf(mappy is None, "needs mappy")
class DesignClonesTest(_Clones):
    """Every clone of one design side by side: a column per clone, closest first."""

    def setUp(self):
        super().setUp()
        for s in self.samples[:3]:
            Path(s.job.deliverables_path, f"{s.alias}.design.fasta").write_text(f">pX\n{self.a_seq}\n")
            s.job.reference_result = json.dumps({"name": "pX", "aligned": True, "identity": 100.0,
                                                 "n_differences": 0, "status": "ok"})
        self.db.commit()

    def test_the_clones_closest_first(self):
        s1, s2, s3, _ = self.samples
        m = compare.design_clones(list(self.run_.samples), "pX")
        self.assertEqual([c["name"] for c in m["clones"]], ["s1", "s3", "s2"])
        self.assertEqual(m["clones"][0]["why"], "matches the design")
        self.assertTrue(m["clones"][2]["why"].startswith("2 changes: "), m["clones"][2]["why"])
        snp = next(r for r in m["rows"] if r["kind"] == "SNP")
        self.assertEqual((snp["pos"], snp["design"], snp["carriers"]), (1200, self.a_seq[1199], 1))
        self.assertEqual(snp["cells"][s2.id]["clone"], self.swap)      # the design's strand
        gap = next(r for r in m["rows"] if r["kind"] == "DEL")
        self.assertEqual(gap["design"], self.a_seq[gap["pos"]:gap["pos"] + 12])

    def test_the_page_its_table_and_the_link_to_it(self):
        r = self.client.get(f"/runs/{self.run_.id}/design-clones?design=pX")
        self.assertEqual(r.status_code, 200)
        self.assertIn("3 clones of pX in this run", r.text)
        self.assertIn("2 match it exactly", r.text)
        self.assertEqual(r.text.count('class="dccell same" title="as designed"'), 4)    # 2 rows x 2 clones
        tsv = self.client.get(f"/runs/{self.run_.id}/design-clones.tsv?design=pX").text.splitlines()
        self.assertEqual(tsv[0].split("\t")[-3:], ["s1", "s3", "s2"])
        self.assertEqual(len(tsv), 4)                                   # header, 2 rows, ranks
        self.run_.submitted = True
        self.db.commit()
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn(f'href="/runs/{self.run_.id}/design-clones?design=pX"', page)

    def test_a_cell_opens_the_clone_at_the_change(self):
        s2 = self.samples[1]
        page = self.client.get(f"/runs/{self.run_.id}/design-clones?design=pX").text
        self.assertIn(f'<a href="/r/{s2.public_id}#pos=', page)

    def test_a_design_no_clone_was_checked_against(self):
        self.assertEqual(self.client.get(
            f"/runs/{self.run_.id}/design-clones?design=nope").status_code, 404)

    def test_only_for_those_who_can_see_the_run(self):
        other = models.User(email="nosy2@t.test", password_hash="x")
        self.db.add(other)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: other
        self.assertEqual(self.client.get(
            f"/runs/{self.run_.id}/design-clones?design=pX").status_code, 404)


@unittest.skipIf(mappy is None, "needs mappy")
class BestCloneTest(_Clones):
    """#34: the clone to pick for each design, marked on the run page; #38: SAME opens its
    pair's comparison."""

    def setUp(self):
        super().setUp()
        for s in self.samples[:3]:
            Path(s.job.deliverables_path, f"{s.alias}.design.fasta").write_text(f">pX\n{self.a_seq}\n")
            s.job.reference_result = json.dumps({"name": "pX", "aligned": True, "identity": 100.0,
                                                 "n_differences": 0, "status": "ok"})
        self.db.commit()

    def test_the_closest_clone_of_each_design(self):
        s1, s2, s3, _ = self.samples
        best = compare.best_clones(list(self.run_.samples))
        self.assertEqual(list(best), [s1.id])
        self.assertEqual(best[s1.id], {"design": "pX", "of": 3, "why": "matches the design"})

    def test_a_mixed_clone_never_gets_it(self):
        s1, _, s3, _ = self.samples
        self.assertEqual(list(compare.best_clones(list(self.run_.samples), excluded={s1.id})),
                         [s3.id])

    def test_none_when_the_closest_changes_the_design(self):
        s1, _, s3, _ = self.samples
        self.assertEqual(compare.best_clones(list(self.run_.samples), excluded={s1.id, s3.id}), {})

    def test_none_for_a_design_with_one_clone(self):
        s1, s2, s3, _ = self.samples
        for s in (s2, s3):
            s.job.reference_result = json.dumps({"name": "pY", "aligned": True, "status": "ok"})
        self.db.commit()
        self.assertNotIn(s1.id, compare.best_clones(list(self.run_.samples)))

    def test_the_run_check_stores_it(self):
        from plasvalidate import jobs
        s1, s2, s3, s4 = self.samples
        self.run_.crosscheck = True
        s4.job.status = models.JOB_ERROR
        self.db.commit()
        self.assertTrue(jobs.run_crosscheck(self.db, self.run_.id))
        self.db.refresh(s1)
        self.assertEqual(json.loads(s1.crosscheck)["best"]["design"], "pX")
        self.assertNotIn("best", json.loads(self.db.get(models.Sample, s3.id).crosscheck))

    def test_the_star_and_the_same_link_on_the_run_page(self):
        s1, _, s3, _ = self.samples
        s1.crosscheck = json.dumps({"same": [[s3.barcode, 0]], "plasmid_length": 3000,
                                    "best": {"design": "pX", "of": 3, "why": "matches the design"}})
        self.run_.submitted = True
        self.db.commit()
        page = self.client.get(f"/runs/{self.run_.id}").text
        self.assertIn(f'<a href="/compare?a={s1.id}&amp;b={s3.id}" class="sameflag"', page)
        self.assertIn(f'<a class="bestflag" href="/runs/{self.run_.id}/design-clones?design=pX" '
                      'title="Closest to pX of its 3 clones in this run: matches the design.', page)
        rows = {r["sample_id"]: r for r in self.client.get("/api/jobs").json()["rows"]}
        self.assertEqual(rows[s1.id]["same_link"], f"/compare?a={s1.id}&b={s3.id}")
        self.assertEqual(rows[s1.id]["best"]["of"], 3)
        self.assertIsNone(rows[s3.id]["best"])


@unittest.skipIf(mappy is None, "needs mappy")
class CompareShareTest(_Clones):
    """#41: a comparison's share link, made of the two reports' own links."""

    def test_the_owner_page_offers_it(self):
        s1, s2, _, _ = self.samples
        page = self._get(s1, s2).text
        self.assertIn(f"'/r/compare/{s1.public_id}/{s2.public_id}'", page)

    def test_anyone_with_it_sees_the_comparison(self):
        s1, s2, _, _ = self.samples
        webapp.app.dependency_overrides.clear()                 # signed out
        url = f"/r/compare/{s1.public_id}/{s2.public_id}"
        r = self.client.get(url)
        self.assertEqual(r.status_code, 200)
        self.assertIn("differ at 2 positions", r.text)
        self.assertIn('<meta name="robots" content="noindex, nofollow">', r.text)
        self.assertEqual(r.headers.get("x-robots-tag"), "noindex, nofollow")
        self.assertNotIn(f'href="/runs/{self.run_.id}"', r.text)     # no way into the run
        self.assertNotIn("Share this comparison", r.text)
        self.assertIn(f'href="/r/compare/{s2.public_id}/{s1.public_id}"', r.text)   # Swap
        self.assertEqual(len(self.client.get(url + "/differences.tsv").text.splitlines()), 3)
        self.assertEqual(self.client.get(url + "/sequences.fasta").text.count(">"), 2)

    def test_it_ends_when_either_report_link_is_reset(self):
        s1, s2, _, _ = self.samples
        old = f"/r/compare/{s1.public_id}/{s2.public_id}"
        s2.public_id = models._public_id()                     # as Reset links does
        self.db.commit()
        webapp.app.dependency_overrides.clear()
        self.assertEqual(self.client.get(old).status_code, 404)
        self.assertEqual(self.client.get(old + "/differences.tsv").status_code, 404)

    def test_a_bad_or_same_token_is_not_found(self):
        s1 = self.samples[0]
        webapp.app.dependency_overrides.clear()
        self.assertEqual(self.client.get(f"/r/compare/{s1.public_id}/{s1.public_id}").status_code, 404)
        self.assertEqual(self.client.get(f"/r/compare/{s1.public_id}/nope").status_code, 404)

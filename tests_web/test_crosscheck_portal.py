"""The portal names where a second plasmid comes from, once every sample of a run has finished.

Each sample is its own job, so the run-level check (validation_engine.crosscheck) runs when the
last one finishes: each sample keeps its unexplained plasmid-length reads beside its
deliverables, the check maps them against every delivered plasmid in the run, and the labels
are stored on each sample. They show on the report as it is served, downloaded or exported,
and under the verdict on the run pages. The run's configure screen can turn it off. Labels
only: no verdict changes, no advice.

Run:  python -m unittest tests_web.test_crosscheck_portal -v
"""

from __future__ import annotations

import io
import json
import random
import shutil
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from fastapi.testclient import TestClient
from tests_web.harness import PortalTest

from plasvalidate import app as appmod
from plasvalidate import auth, jobs, models
from plasvalidate.config import settings
from validation_engine import crosscheck as X


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _reads_of(plasmid: str, n: int, seed: int) -> list[str]:
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        k = rng.randrange(len(plasmid))
        out.append(plasmid[k:] + plasmid[:k])
    return out


PLASMIDS = [_plain(5000, 1), _plain(5200, 2), _plain(4800, 3)]
# the SAME words for sample 3, made sample 1's plasmid 3 bases apart (SamePlasmidTest)
SAID = ("99.94% identity (4,997/5,000 bp) with the plasmid of {}: possibly the same plasmid, or "
        "a mix-up between wells")
GROUP = ("barcode01 and barcode03 have 99.94% identity (4,997/5,000 bp): possibly the same "
         "plasmid, or a mix-up between wells")


class CrosscheckPortalTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.run, self.samples = self.make_run(3, job_status=models.JOB_DONE)
        self.samples[1].alias = "pUC-GFP"
        for i, s in enumerate(self.samples):
            deliv = (settings.user_deliverables_dir(self.run.owner_id) / f"run{self.run.id}"
                     / s.barcode)
            deliv.mkdir(parents=True, exist_ok=True)
            (deliv / f"{s.alias}.final.fasta").write_text(f">{s.alias}\n{PLASMIDS[i]}\n")
            (deliv / "report.html").write_text(
                "<!doctype html><html><head><title>r</title></head><body>"
                "<script>render({});</script></body></html>")
            # sample 1: 40 reads of sample 2's plasmid (a mix), 2 of sample 3's (low)
            reads = _reads_of(PLASMIDS[1], 40, 4) + _reads_of(PLASMIDS[2], 2, 5) if i == 0 else []
            X.write_sample(deliv / "support", s.barcode, reads, unexplained=len(reads),
                           informative=200)
            s.job.deliverables_path = str(deliv)
            s.job.verdict = "FAIL" if i == 0 else "PASS"
            s.job.verdict_reason = ("not a single plasmid: about 20% of the plasmid-length reads"
                                    if i == 0 else None)
        self.db.commit()

    def _label(self, s):
        self.db.expire_all()
        raw = self.db.get(models.Sample, s.id).crosscheck
        return json.loads(raw) if raw else None


class RunCheckTest(CrosscheckPortalTest):
    def test_the_last_sample_finishing_names_the_source(self):
        self.assertTrue(jobs.run_crosscheck(self.db, self.run.id))
        xc = self._label(self.samples[0])
        self.assertEqual([ln["level"] for ln in xc["lines"]], ["mix"])
        self.assertEqual(xc["mixes"], [{"name": "barcode02 (pUC-GFP) 20%", "share": 0.2}])
        self.assertEqual(xc["lines"][0]["text"],
                         "20.0% of the plasmid-length reads match barcode02's plasmid "
                         "(pUC-GFP) in this run")
        self.assertEqual(xc["second_plasmid"], "barcode02 (pUC-GFP) 20%")
        self.assertEqual(self._label(self.samples[1])["lines"], [])      # checked, nothing

    def test_nothing_runs_while_a_sample_is_unfinished(self):
        self.samples[2].job.status = models.JOB_RUNNING
        self.db.commit()
        self.assertFalse(jobs.run_crosscheck(self.db, self.run.id))
        self.assertIsNone(self._label(self.samples[0]))

    def test_an_errored_sample_counts_as_finished(self):
        self.samples[2].job.status = models.JOB_ERROR
        self.db.commit()
        self.assertTrue(jobs.run_crosscheck(self.db, self.run.id))
        self.assertIsNotNone(self._label(self.samples[0]))
        self.assertIsNone(self._label(self.samples[2]))

    def test_a_run_with_the_check_turned_off_is_left_alone(self):
        self.run.crosscheck = False
        self.db.commit()
        self.assertFalse(jobs.run_crosscheck(self.db, self.run.id))
        self.assertIsNone(self._label(self.samples[0]))

    def test_a_second_plasmid_found_nowhere_in_the_run_says_so(self):
        d = Path(self.samples[0].job.deliverables_path) / "support"
        X.write_sample(d, "barcode01", [_plain(5000, 90 + i) for i in range(20)],
                       unexplained=20, informative=200)
        jobs.run_crosscheck(self.db, self.run.id)
        xc = self._label(self.samples[0])
        self.assertEqual(xc["lines"], [{"text": "The second plasmid doesn't match any other "
                                                 "sample in this run", "level": "none"}])

    def test_the_worker_runs_it_after_a_sample_finishes(self):
        calls = []
        with mock.patch.object(jobs, "run_crosscheck", lambda db, rid: calls.append(rid)):
            jobs._after_sample(self.db, self.run.id)
        self.assertEqual(calls, [self.run.id])

    def test_a_failing_check_never_fails_the_sample(self):
        with mock.patch.object(jobs, "run_crosscheck", side_effect=RuntimeError("boom")):
            jobs._after_sample(self.db, self.run.id)                 # no exception

    def test_the_kept_reads_are_copied_beside_the_deliverables(self):
        sub = Path(self.run.raw_path).parent / "sub"
        X.write_sample(sub / "14_heterogeneity", "barcode09", ["ACGT" * 400], unexplained=1,
                       informative=10)
        out = Path(self.run.raw_path).parent / "deliv9"
        out.mkdir(parents=True, exist_ok=True)
        jobs._keep_support(sub, "barcode09", out)
        self.assertIsNotNone(X.load_sample(out / "support", "barcode09", "A" * 100))


class SamePlasmidTest(CrosscheckPortalTest):
    """A sample whose delivered plasmid is another sample's is labelled, on the run pages."""

    def setUp(self):
        super().setUp()
        # sample 3's delivered plasmid becomes sample 1's, 3 bases apart
        seq = list(PLASMIDS[0])
        for p in (10, 20, 30):
            seq[p] = "A" if seq[p] != "A" else "C"
        d = Path(self.samples[2].job.deliverables_path)
        (d / f"{self.samples[2].alias}.final.fasta").write_text(f">s3\n{''.join(seq)}\n")

    def test_both_samples_are_labelled_and_grouped(self):
        jobs.run_crosscheck(self.db, self.run.id)
        a, c = self._label(self.samples[0]), self._label(self.samples[2])
        self.assertEqual(a["same_text"], SAID.format("barcode03 (s3)"))
        self.assertEqual(c["same_text"], SAID.format("barcode01 (s1)"))
        self.assertEqual(a["same_group"], c["same_group"])
        self.assertEqual(a["same_group"], GROUP)
        self.assertIsNone(self._label(self.samples[1]).get("same_group"))

    def test_a_renamed_twin_shows_its_new_name(self):
        from plasvalidate import services
        jobs.run_crosscheck(self.db, self.run.id)
        services.set_sample_alias(self.db, self.samples[2].id, "s3-new")
        self.db.expire_all()
        row = appmod._job_row(self.db.get(models.Sample, self.samples[0].id))
        self.assertEqual(row["same_as"], SAID.format("barcode03 (s3-new)"))

    def test_the_run_pages_show_a_same_flag_and_the_group(self):
        jobs.run_crosscheck(self.db, self.run.id)
        self.db.expire_all()
        s0 = self.db.get(models.Sample, self.samples[0].id)
        row = appmod._job_row(s0)
        self.assertEqual(row["same_as"], SAID.format("barcode03 (s3)"))
        self.assertEqual(row["same_group"], GROUP)
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        client = TestClient(appmod.app, follow_redirects=False)
        self.addCleanup(client.close)
        html = client.get(f"/r/run/{s0.run.share_id}").text
        self.assertIn('class="sameflag"', html)
        self.assertIn(GROUP, html)
        js = (Path(appmod.__file__).parent / "static" / "console.js").read_text()
        self.assertIn("sameflag", js)
        self.assertIn("same_group", js)


class GroupWordsTest(CrosscheckPortalTest):
    def test_the_group_line(self):
        # how close they are, not "carry the same plasmid": two clones 6 bases apart are
        # different plasmids (#29)
        f = jobs._same_group_label
        # 1.3.5 (Ashi): the identity with the bases alike over the plasmid's length
        self.assertEqual(f(("barcode01", "barcode03"), 6, 6361),
                         "barcode01 and barcode03 have 99.91% identity (6,355/6,361 bp): "
                         "possibly the same plasmid, or a mix-up between wells")
        self.assertEqual(f(("barcode01", "barcode02"), 1, 5000),
                         "barcode01 and barcode02 have 99.98% identity (4,999/5,000 bp): "
                         "possibly the same plasmid, or a mix-up between wells")
        self.assertEqual(f(("barcode01", "barcode02", "barcode03"), 2, 5000),
                         "barcode01, barcode02 and barcode03 have at least 99.96% identity (at "
                         "least 4,998/5,000 bp): possibly the same plasmid, or a mix-up between "
                         "wells")
        self.assertEqual(f(("b1", "b2"), 3),
                         "b1 and b2 differ by only 3 bases: possibly the same plasmid, or a "
                         "mix-up between wells")
        self.assertEqual(f(("b1", "b2"), 0, 5000), "b1 and b2 have 100% identity (5,000/5,000 bp)")
        self.assertEqual(f(tuple(f"b{i}" for i in range(7)), 0),
                         "b0, b1, b2, b3 and 3 more have identical plasmids")


class StaleLabelsTest(CrosscheckPortalTest):
    """Labels describe the run as it last finished: queueing, clearing or removing a sample
    wipes them, and they come back once every sample has finished."""

    def setUp(self):
        super().setUp()
        jobs.run_crosscheck(self.db, self.run.id)

    def _all_cleared(self):
        self.db.expire_all()
        return all(s.crosscheck is None for s in self.db.get(models.Run, self.run.id).samples)

    def test_requeueing_a_sample_wipes_the_runs_labels(self):
        from plasvalidate import services
        services.requeue_samples(self.db, self.run.id, [self.samples[1].id])
        self.assertTrue(self._all_cleared())

    def test_clearing_a_sample_wipes_them(self):
        from plasvalidate import services
        services.clear_samples(self.db, self.run.id, [self.samples[1].id])
        self.assertTrue(self._all_cleared())

    def test_removing_a_sample_wipes_them_and_queues_a_recount(self):
        from plasvalidate import services
        queued = []
        self._patch(jobs, "enqueue_crosscheck", lambda rid: queued.append(rid))
        services.delete_samples(self.db, self.run.id, [self.samples[1].id])
        self.assertTrue(self._all_cleared())
        self.assertEqual(queued, [self.run.id])

    def test_no_recount_while_a_sample_is_unfinished(self):
        from plasvalidate import services
        self.samples[2].job.status = models.JOB_RUNNING
        self.db.commit()
        queued = []
        self._patch(jobs, "enqueue_crosscheck", lambda rid: queued.append(rid))
        services.delete_samples(self.db, self.run.id, [self.samples[1].id])
        self.assertEqual(queued, [])

    def test_the_recount_job_puts_them_back(self):
        from plasvalidate import services
        self._patch(jobs, "enqueue_crosscheck", lambda rid: None)
        services.delete_samples(self.db, self.run.id, [self.samples[1].id])
        jobs.run_crosscheck_job(self.run.id)
        self.db.expire_all()
        self.assertIsNotNone(self.db.get(models.Sample, self.samples[0].id).crosscheck)


class ShowingItTest(CrosscheckPortalTest):
    def setUp(self):
        super().setUp()
        jobs.run_crosscheck(self.db, self.run.id)
        self.db.expire_all()
        self.s0 = self.db.get(models.Sample, self.samples[0].id)

    def test_the_served_report_carries_the_label(self):
        html = appmod._render_report(self.s0).body.decode()
        self.assertIn("window.PV_CROSSCHECK", html)
        self.assertIn("match barcode02's plasmid", html)
        self.assertLess(html.index("PV_CROSSCHECK"), html.index("render("))

    def test_the_downloaded_and_exported_reports_carry_it(self):
        self.assertIn("PV_CROSSCHECK", appmod._download_report_html(self.s0).body.decode())
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        client = TestClient(appmod.app, follow_redirects=False)
        self.addCleanup(client.close)
        ex = client.get(f"/r/{self.s0.public_id}/export")
        self.assertEqual(ex.status_code, 200)
        with zipfile.ZipFile(io.BytesIO(ex.content)) as z:
            name = next(n for n in z.namelist() if n.endswith("report.html"))
            self.assertIn("PV_CROSSCHECK", z.read(name).decode())

    def test_a_sample_without_a_label_is_served_as_baked(self):
        s1 = self.db.get(models.Sample, self.samples[1].id)
        self.assertNotIn("PV_CROSSCHECK", appmod._render_report(s1).body.decode())

    def test_the_report_template_draws_it(self):
        from plasvalidate.report import generate_report as gr
        tpl = (Path(gr.__file__).parent / "report_template.html").read_text(encoding="utf-8")
        self.assertIn("PV_CROSSCHECK", tpl)
        self.assertIn("Other plasmids in this run", tpl)

    def test_the_run_pages_show_it_under_the_verdict(self):
        row = appmod._job_row(self.s0)
        self.assertEqual(row["second_plasmid"], "barcode02 (pUC-GFP) 20%")
        share = {r["barcode"]: r for r in appmod._run_share_rows(self.s0.run)}
        self.assertEqual(share["barcode01"]["second_plasmid"], "barcode02 (pUC-GFP) 20%")
        self.assertIsNone(share["barcode02"]["second_plasmid"])
        self.assertEqual(row["mix_tip"], "barcode02 (pUC-GFP) 20%")
        self.assertEqual(row["mix_summary"], "1 other plasmid · 20% of its plasmid-length reads")
        js = (Path(appmod.__file__).parent / "static" / "console.js").read_text()
        self.assertIn("mixflag", js)
        self.assertIn("'xmix-' + rid", js)

    def test_the_run_pages_carry_the_mix_flag_and_the_card(self):
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        client = TestClient(appmod.app, follow_redirects=False)
        self.addCleanup(client.close)
        html = client.get(f"/r/run/{self.s0.run.share_id}").text
        self.assertIn("Batch identity", html)
        self.assertNotIn("platebtn", html)      # Plate is gone (1.3.5, Ashi: it confused)
        self.assertIn('class="mixflag"', html)
        self.assertIn('contains <span class="xtip" data-tip="barcode02 (pUC-GFP) 20%" '
                      'tabindex="0">1 other plasmid</span>', html)
        appmod.app.dependency_overrides[auth.current_user] = lambda: self.s0.run.owner
        self.addCleanup(appmod.app.dependency_overrides.clear)
        owner = client.get(f"/runs/{self.s0.run_id}").text
        self.assertIn(f'id="xmix-{self.s0.run_id}"', owner)
        self.assertIn('class="mixflag"', owner)


class ConfigureTest(PortalTest):
    def setUp(self):
        super().setUp()
        self.run, _ = self.make_run(1)
        self.run.submitted = False
        self.db.commit()
        self.client = TestClient(appmod.app)
        appmod.app.dependency_overrides[auth.current_user] = lambda: self.run.owner
        self.addCleanup(appmod.app.dependency_overrides.clear)
        self.addCleanup(self.client.close)

    def test_it_is_on_by_default(self):
        self.assertTrue(self.run.crosscheck)

    def test_the_configure_screen_offers_the_switch(self):
        html = self.client.get(f"/runs/{self.run.id}").text
        self.assertIn('name="crosscheck"', html)

    def test_submitting_without_it_turns_it_off(self):
        with mock.patch("plasvalidate.services.run_samples", lambda *a, **k: 0):
            self.client.post(f"/runs/{self.run.id}/submit", data={}, follow_redirects=False)
        self.assertFalse(self.reload(self.run).crosscheck)

    def test_submitting_with_it_keeps_it_on(self):
        with mock.patch("plasvalidate.services.run_samples", lambda *a, **k: 0):
            self.client.post(f"/runs/{self.run.id}/submit", data={"crosscheck": "1"},
                             follow_redirects=False)
        self.assertTrue(self.reload(self.run).crosscheck)


class RenameTest(CrosscheckPortalTest):
    """A label names other samples by barcode and display name. Renaming a sample left its
    old name in every other sample's stored label text; the names are now added as the labels
    are shown, so a rename shows at once."""

    def setUp(self):
        super().setUp()
        jobs.run_crosscheck(self.db, self.run.id)
        from plasvalidate import services
        services.set_sample_alias(self.db, self.samples[1].id, "pUC-RFP")
        self.db.expire_all()
        self.s0 = self.db.get(models.Sample, self.samples[0].id)

    def test_the_run_pages_show_the_new_name(self):
        row = appmod._job_row(self.s0)
        self.assertEqual(row["second_plasmid"], "barcode02 (pUC-RFP) 20%")
        self.assertEqual(row["mix_tip"], "barcode02 (pUC-RFP) 20%")
        share = {r["barcode"]: r for r in appmod._run_share_rows(self.s0.run)}
        self.assertEqual(share["barcode01"]["second_plasmid"], "barcode02 (pUC-RFP) 20%")

    def test_the_served_and_downloaded_reports_show_the_new_name(self):
        for html in (appmod._render_report(self.s0).body.decode(),
                     appmod._download_report_html(self.s0).body.decode()):
            self.assertIn("match barcode02's plasmid (pUC-RFP) in this run", html)
            self.assertNotIn("pUC-GFP", html)

    def test_the_stored_label_keeps_the_barcodes(self):
        stored = json.loads(self.s0.crosscheck)
        self.assertEqual(stored["sources"][0]["barcodes"], ["barcode02"])


class KillAndArchiveTest(CrosscheckPortalTest):
    def test_killing_the_last_running_sample_queues_the_labels(self):
        from plasvalidate import services
        self.samples[2].job.status = models.JOB_RUNNING
        self.samples[2].job.rq_id = "rq-3"
        self.db.commit()
        queued = []
        self._patch(jobs, "enqueue_crosscheck", lambda rid: queued.append(rid))
        self.assertEqual(services.force_kill_sample(self.db, self.samples[2].id), "killed")
        self.assertEqual(queued, [self.run.id])

    def test_killing_one_of_two_running_samples_waits_for_the_other(self):
        from plasvalidate import services
        for s in self.samples[1:]:
            s.job.status = models.JOB_RUNNING
        self.db.commit()
        queued = []
        self._patch(jobs, "enqueue_crosscheck", lambda rid: queued.append(rid))
        services.force_kill_sample(self.db, self.samples[2].id)
        self.assertEqual(queued, [])

    def test_an_archived_run_keeps_the_labels(self):
        from plasvalidate import services
        jobs.run_crosscheck(self.db, self.run.id)
        self.db.expire_all()
        run = self.db.get(models.Run, self.run.id)
        archive = services.archive_run(self.db, run)
        self.db.expire_all()
        got = {s.barcode: s.crosscheck for s in self.db.get(models.Run, archive.id).samples}
        want = {s.barcode: s.crosscheck for s in self.db.get(models.Run, self.run.id).samples}
        self.assertEqual(got, want)
        self.assertIsNotNone(got["barcode01"])

    def test_an_archive_keeps_the_runs_switch(self):
        from plasvalidate import services
        self.run.crosscheck = False
        self.db.commit()
        archive = services.archive_run(self.db, self.db.get(models.Run, self.run.id))
        self.db.expire_all()
        self.assertFalse(self.db.get(models.Run, archive.id).crosscheck)


class StoredBeforeTest(unittest.TestCase):
    """A label stored before the barcodes were (text only for the same plasmid and the
    unmatched line) still shows them."""

    def test_an_older_label_keeps_its_unmatched_line_and_same_words(self):
        old = {"lines": [{"text": "The second plasmid doesn't match any other sample in this "
                                  "run", "level": "none"}],
               "sources": [], "same_text": "same plasmid as barcode03 (s3) (3 bases apart)"}
        got = jobs.crosscheck_named(old, {"barcode03": "renamed"})
        self.assertEqual([ln["level"] for ln in got["lines"]], ["none"])
        self.assertEqual(got["same_text"], "same plasmid as barcode03 (s3) (3 bases apart)")
        self.assertIsNone(got["second_plasmid"])


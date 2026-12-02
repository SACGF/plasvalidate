"""Anyone with a no-login run's link can compare a finished sample against its design.

Comparing against a design needed an account (a saved reference set and the owner-gated
/samples/<id>/validate routes), so a visitor without one, the NAR editor included, could not
try it. A no-login sample's share link now offers it: upload the design, and the same queued
check an account gets runs on the low-priority lane, with its report under the same link.
Only no-login runs get it: a signed-in owner's shared report stays read-only. The design and
the result go when the run goes.

Run (web env, repo root):  python -m unittest tests_web.test_anon_design_validation -v
"""

from __future__ import annotations

import importlib.util
import json
import random
import shutil
import unittest
from collections import namedtuple
from pathlib import Path

from tests_web.harness import PortalTest, jobs, models  # noqa: F401  (sets up test env first)

from fastapi.testclient import TestClient

from plasvalidate import app as webapp, services
from plasvalidate.config import ANON_OWNER_EMAIL, settings

_DU = namedtuple("usage", "total used free")


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


DESIGN = _plain(5000, 1)
CLONE = DESIGN[:2500] + ("A" if DESIGN[2500] != "A" else "C") + DESIGN[2501:]   # one SNP


class _Anon(PortalTest):
    def setUp(self):
        super().setUp()
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)
        self.lanes: list[tuple[int, bool]] = []

        def enqueue(vid, *, low_priority=False):
            self.lanes.append((vid, low_priority))
            return f"rq-val-{vid}"

        self._patch(jobs, "enqueue_reference_validation", enqueue)
        self._patch(webapp, "_MAX_DISK_PCT", 90)        # the defaults, whatever the shell sets
        self._patch(webapp, "_ANON_MAX_DISK_PCT", 75)
        self._disk(10)

    def _disk(self, pct: int):
        orig = getattr(self, "_orig_du", None) or shutil.disk_usage
        self._orig_du = orig
        shutil.disk_usage = lambda _p: _DU(100 * 1024**3, pct * 1024**3, (100 - pct) * 1024**3)
        self.addCleanup(setattr, shutil, "disk_usage", orig)

    def _sample(self, *, anonymous: bool = True, status: str = models.JOB_DONE):
        run, [sample] = self.make_run(1, job_status=status)
        if anonymous:
            anon = self.db.query(models.User).filter_by(email=ANON_OWNER_EMAIL).one()
            run.owner_id = anon.id
            self.db.commit()
        owner = run.owner_id
        deliv = settings.user_deliverables_dir(owner) / f"run{run.id}" / sample.barcode
        deliv.mkdir(parents=True, exist_ok=True)
        (deliv / f"{sample.alias}.final.fasta").write_text(f">{sample.alias}\n{CLONE}\n")
        sample.job.deliverables_path = str(deliv)
        self.db.commit()
        return self.reload(sample)

    def _post(self, sample, text=f">pDesign\n{DESIGN}\n", name="design.fasta", **extra):
        files = {"full_fasta": (name, text.encode(), "text/plain")}
        files.update(extra)
        return self.client.post(f"/demo/compare/{sample.public_id}", files=files,
                                follow_redirects=False)


class TestOffered(_Anon):
    def test_the_run_page_offers_it_for_a_finished_no_login_sample(self):
        s = self._sample()
        page = self.client.get(f"/r/run/{s.run.share_id}").text
        self.assertIn(f'href="/r/{s.public_id}/validate"', page)

    def test_not_for_a_sample_still_running(self):
        s = self._sample(status=models.JOB_RUNNING)
        page = self.client.get(f"/r/run/{s.run.share_id}").text
        self.assertNotIn(f"/r/{s.public_id}/validate", page)

    def test_the_shared_report_links_to_it(self):
        s = self._sample()
        self.assertIn(f"/r/{s.public_id}/validate", self.client.get(f"/r/{s.public_id}").text)

    def test_the_form_takes_a_design_file(self):
        s = self._sample()
        r = self.client.get(f"/r/{s.public_id}/validate")
        self.assertEqual(r.status_code, 200)
        self.assertIn('name="full_fasta"', r.text)
        self.assertIn('enctype="multipart/form-data"', r.text)
        self.assertIn(f'action="/demo/compare/{s.public_id}"', r.text)
        self.assertEqual(r.headers.get("x-robots-tag"), "noindex, nofollow")


class TestRuns(_Anon):
    def test_a_design_queues_the_check_on_the_low_lane(self):
        s = self._sample()
        r = self._post(s)
        self.assertEqual(r.status_code, 303)
        (v,) = self.db.query(models.RefValidation).all()
        self.assertEqual(r.headers["location"], f"/r/{s.public_id}/reference-validation/{v.id}")
        self.assertEqual((v.sample_id, v.status), (s.id, models.JOB_QUEUED))
        self.assertEqual(self.lanes, [(v.id, True)])
        self.assertEqual(v.ref_set.owner_id, s.run.owner_id)     # the no-login account's

    def test_the_report_gives_the_same_verdict_as_an_account_gets(self):
        s = self._sample()
        self._post(s)
        (v,) = self.db.query(models.RefValidation).all()
        self.assertEqual(jobs.run_reference_validation(v.id), "done")
        base = f"/r/{s.public_id}/reference-validation/{v.id}"
        page = self.client.get(base)
        self.assertEqual(page.status_code, 200)
        self.assertIn("DIFFERS", page.text)          # the Validation (1.3.5), not FAIL
        self.assertIn("2,501", page.text)
        self.assertIn(f'href="{base}/report.html"', page.text)
        self.assertNotIn("/samples/", page.text)              # no owner-gated links
        self.assertEqual(self.client.get(base + "/report.html").status_code, 200)
        data = self.client.get(base + "/report-data").json()
        self.assertEqual((data["status"], data["verdict"]), ("done", "FAIL"))

    def test_while_it_runs_the_page_polls_the_share_route(self):
        s = self._sample()
        self._post(s)
        (v,) = self.db.query(models.RefValidation).all()
        base = f"/r/{s.public_id}/reference-validation/{v.id}"
        page = self.client.get(base).text
        self.assertIn(f"{base}/report-data", page)
        self.assertNotIn("/samples/", page)

    def test_the_form_lists_earlier_comparisons(self):
        s = self._sample()
        self._post(s)
        (v,) = self.db.query(models.RefValidation).all()
        jobs.run_reference_validation(v.id)
        page = self.client.get(f"/r/{s.public_id}/validate").text
        self.assertIn(f"/r/{s.public_id}/reference-validation/{v.id}", page)

    @unittest.skipUnless(importlib.util.find_spec("Bio"), "GenBank needs Biopython (the genbank extra)")
    def test_a_genbank_design_is_read(self):
        s = self._sample()
        body = "".join(f"{i * 60 + 1:>9} {DESIGN[i * 60:(i + 1) * 60]}\n"
                       for i in range((len(DESIGN) + 59) // 60))
        gb = f"LOCUS       pDesign {len(DESIGN)} bp DNA circular\nORIGIN\n{body}//\n"
        self.assertEqual(self._post(s, gb, "design.gb").status_code, 303)
        (v,) = self.db.query(models.RefValidation).all()
        jobs.run_reference_validation(v.id)
        self.assertEqual(self.reload(v).verdict, "FAIL")
        self.assertEqual(len(json.loads(self.reload(v).details)["differences"]), 1)


class TestRefused(_Anon):
    def _nothing_made(self):
        self.db.expire_all()
        self.assertEqual(self.db.query(models.RefValidation).count(), 0)
        self.assertEqual(self.db.query(models.ReferenceSet).count(), 0)

    def test_an_account_owners_shared_report_stays_read_only(self):
        s = self._sample(anonymous=False)
        self.assertEqual(self.client.get(f"/r/{s.public_id}/validate").status_code, 404)
        self.assertEqual(self._post(s).status_code, 404)
        self.assertNotIn(f"/r/{s.public_id}/validate", self.client.get(f"/r/{s.public_id}").text)
        self._nothing_made()

    def test_an_owners_validation_is_not_reachable_through_the_share_link(self):
        s = self._sample(anonymous=False)
        rs = models.ReferenceSet(owner_id=s.run.owner_id, name="mine")
        self.db.add(rs)
        self.db.flush()
        v = models.RefValidation(sample_id=s.id, set_id=rs.id, status=models.JOB_DONE)
        self.db.add(v)
        self.db.commit()
        base = f"/r/{s.public_id}/reference-validation/{v.id}"
        for path in (base, base + "/report.html", base + "/report-data"):
            self.assertEqual(self.client.get(path).status_code, 404, path)

    def test_another_samples_validation_is_not_reachable(self):
        a, b = self._sample(), self._sample()
        self._post(a)
        (v,) = self.db.query(models.RefValidation).all()
        self.assertEqual(
            self.client.get(f"/r/{b.public_id}/reference-validation/{v.id}").status_code, 404)

    def test_not_before_the_sample_has_finished(self):
        s = self._sample(status=models.JOB_RUNNING)
        self.assertEqual(self._post(s).status_code, 409)
        self._nothing_made()

    def test_a_file_that_is_not_a_sequence(self):
        s = self._sample()
        r = self._post(s, "this is not a FASTA file\n")
        self.assertEqual(r.status_code, 400)
        self._nothing_made()

    def test_no_file(self):
        s = self._sample()
        r = self.client.post(f"/demo/compare/{s.public_id}", data={}, follow_redirects=False)
        self.assertEqual(r.status_code, 400)
        self._nothing_made()

    def test_a_design_over_the_size_cap(self):
        s = self._sample()
        big = ">big\n" + "ACGT" * (webapp._ANON_DESIGN_MAX_BYTES // 4 + 10) + "\n"
        self.assertEqual(self._post(s, big).status_code, 413)
        self._nothing_made()

    def test_a_full_server(self):
        s = self._sample()
        self._disk(95)
        self.assertEqual(self._post(s).status_code, 507)
        self._nothing_made()

    def test_one_at_a_time_per_sample(self):
        s = self._sample()
        self.assertEqual(self._post(s).status_code, 303)
        self.assertEqual(self._post(s).status_code, 429)
        self.assertEqual(self.db.query(models.RefValidation).count(), 1)

    def test_a_cap_per_sample(self):
        s = self._sample()
        for _ in range(webapp._ANON_DESIGNS_PER_SAMPLE):
            self.assertEqual(self._post(s).status_code, 303)
            self.db.expire_all()
            for v in self.db.query(models.RefValidation).all():
                v.status = models.JOB_DONE
            self.db.commit()
        self.assertEqual(self._post(s).status_code, 429)


class TestPerVisitor(_Anon):
    """Each sample allowed one comparison at a time and 10 in all, but nothing held a visitor:
    96 barcodes x 10 comparisons, each on a design of many records, from one address. Now one
    comparison runs at a time per visitor (the key every no-login limit uses), and a design
    holds at most _ANON_DESIGN_MAX_RECORDS sequences."""

    def _as(self, ip):
        self._patch(webapp, "_client_ip", lambda _request: ip)

    def _finish_all(self):
        self.db.expire_all()
        for v in self.db.query(models.RefValidation).all():
            v.status = models.JOB_DONE
        self.db.commit()

    def test_one_running_comparison_per_visitor(self):
        a, b = self._sample(), self._sample()
        self._as("203.0.113.7")
        self.assertEqual(self._post(a).status_code, 303)
        r = self._post(b)
        self.assertEqual(r.status_code, 429)
        self.assertIn("comparison you started is still running", r.text)
        self.assertEqual(self.db.query(models.RefValidation).count(), 1)
        self._finish_all()
        self.assertEqual(self._post(b).status_code, 303)

    def test_another_visitor_is_not_held(self):
        a, b = self._sample(), self._sample()
        self._as("203.0.113.7")
        self.assertEqual(self._post(a).status_code, 303)
        self._as("198.51.100.9")
        self.assertEqual(self._post(b).status_code, 303)

    def test_an_ipv6_visitor_is_held_across_its_64(self):
        a, b = self._sample(), self._sample()
        self._as("2001:db8:1:2::10")
        self.assertEqual(self._post(a).status_code, 303)
        self._as("2001:db8:1:2::99")
        self.assertEqual(self._post(b).status_code, 429)

    def test_a_design_of_too_many_records_is_refused(self):
        s = self._sample()
        n = webapp._ANON_DESIGN_MAX_RECORDS
        many = "".join(f">p{i}\n{_plain(60, i)}\n" for i in range(n + 1))
        r = self._post(s, many)
        self.assertEqual(r.status_code, 400)
        self.assertIn(f"{n + 1} sequences", r.text)
        self._nothing_made()
        enough = "".join(f">p{i}\n{_plain(60, i)}\n" for i in range(n))
        self.assertEqual(self._post(s, enough).status_code, 303)

    def _nothing_made(self):
        self.assertEqual(self.db.query(models.RefValidation).count(), 0)
        self.assertEqual(self.db.query(models.ReferenceSet).count(), 0)


class TestRetention(_Anon):
    def test_the_design_and_result_go_with_the_run(self):
        s = self._sample()
        self._post(s)
        (v,) = self.db.query(models.RefValidation).all()
        jobs.run_reference_validation(v.id)
        v = self.reload(v)
        set_dir = Path(v.ref_set.references[0].full_path).parent
        report = Path(v.report_path)
        self.assertTrue(set_dir.exists() and report.exists())
        services.delete_run(self.db, s.run_id)
        self.db.expire_all()
        self.assertEqual(self.db.query(models.RefValidation).count(), 0)
        self.assertEqual(self.db.query(models.ReferenceSet).count(), 0)
        self.assertEqual(self.db.query(models.Reference).count(), 0)
        self.assertFalse(set_dir.exists())
        self.assertFalse(report.exists())

    def test_an_owners_own_reference_set_is_kept(self):
        s = self._sample(anonymous=False)
        rs = models.ReferenceSet(owner_id=s.run.owner_id, name="library")
        self.db.add(rs)
        self.db.flush()
        self.db.add(models.RefValidation(sample_id=s.id, set_id=rs.id, status=models.JOB_DONE))
        self.db.commit()
        services.delete_run(self.db, s.run_id)
        self.db.expire_all()
        self.assertEqual(self.db.query(models.ReferenceSet).count(), 1)


class TestExampleDesign(_Anon):
    """The one-click sample run needs a design to try the comparison with: the example
    plasmid's published design is bundled beside its reads."""

    def test_the_example_design_downloads(self):
        r = self.client.get("/demo/design")
        self.assertEqual(r.status_code, 200)
        design = "".join(l for l in r.text.splitlines() if not l.startswith(">"))
        demo = Path(webapp.__file__).parent / "example_data" / "demo" / "barcode01.final.fasta"
        ours = "".join(l.strip() for l in demo.read_text().splitlines() if not l.startswith(">"))
        self.assertEqual(len(design), len(ours))
        rc = ours[::-1].translate(str.maketrans("ACGT", "TGCA"))
        self.assertTrue(ours in design + design or rc in design + design)   # the same circle

    def test_the_demo_page_offers_it(self):
        page = self.client.get("/demo").text
        self.assertIn('href="/demo/design"', page)
        self.assertIn("Validate against a design", page)


if __name__ == "__main__":
    import unittest
    unittest.main()

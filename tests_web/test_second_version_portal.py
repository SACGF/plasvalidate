"""The second version of a mixed clone on the portal (1.3.4).

What must hold. A sample whose reads hold a second version of its plasmid gets
``<alias>.second_version.fasta`` among its deliverables (an earlier run's dropped, whatever
alias it had) and its summary row in ``support/``; both go in the export zip; the FASTA
downloads from the owner's and the share routes and is linked from the run pages. A sample
without one gets neither, and no link.

Run:  python -m unittest tests_web.test_second_version_portal -v
"""

from __future__ import annotations

import io
import zipfile
from pathlib import Path

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from fastapi.testclient import TestClient
from tests_web.test_crosscheck_portal import PLASMIDS, CrosscheckPortalTest

from plasvalidate import app as appmod
from plasvalidate import auth, jobs
from validation_engine.steps import second_version as V


class SecondVersionPortalTest(CrosscheckPortalTest):
    """barcode01 holds a second version of its plasmid, one base different."""

    def setUp(self):
        super().setUp()
        self.s0 = self.samples[0]
        self.deliv = Path(self.s0.job.deliverables_path)
        seq = list(PLASMIDS[0])
        seq[1000] = "A" if seq[1000] != "A" else "C"
        self.seq = "".join(seq)
        (self.deliv / f"{self.s0.alias}{jobs.VERSION_SUFFIX}").write_text(
            f">{self.s0.alias}.second_version second version, 29% of the reads\n{self.seq}\n")
        self.res = V.VersionResult("barcode01", status="built", sites=["base 1,001 G>A"],
                                   reads_used=40, length=len(seq), share=0.29,
                                   reads_second=58, reads_delivered=142, differences=1)
        V.write_summary(self.deliv / "support" / V.SUMMARY_FILENAME, [self.res])

    def _client(self, owner: bool = True) -> TestClient:
        client = TestClient(appmod.app, follow_redirects=False)
        self.addCleanup(client.close)
        if owner:
            appmod.app.dependency_overrides[auth.current_user] = lambda: self.run.owner
            self.addCleanup(appmod.app.dependency_overrides.clear)
        return client

    def test_it_downloads_from_the_owner_and_the_share_routes(self):
        orig = auth.SHARE_MAX_LOOKUPS
        auth.SHARE_MAX_LOOKUPS = 0
        self.addCleanup(lambda: setattr(auth, "SHARE_MAX_LOOKUPS", orig))
        r = self._client(owner=False).get(f"/r/{self.s0.public_id}/download/second_version")
        self.assertEqual(r.status_code, 200)
        self.assertTrue(r.text.startswith(f">{self.s0.alias}.second_version second version"))
        r = self._client().get(f"/samples/{self.s0.id}/download/second_version")
        self.assertEqual(r.status_code, 200)

    def test_the_run_pages_link_it_and_only_for_that_sample(self):
        row = appmod._job_row(self.s0)
        self.assertEqual(row["second_version_url"],
                         f"/samples/{self.s0.id}/download/second_version")
        self.assertIsNone(appmod._job_row(self.samples[1])["second_version_url"])
        share = {r["barcode"]: r for r in appmod._run_share_rows(self.s0.run)}
        self.assertEqual(share["barcode01"]["second_version_url"],
                         f"/r/{self.s0.public_id}/download/second_version")
        self.assertIsNone(share["barcode02"]["second_version_url"])
        page = self._client().get(f"/runs/{self.run.id}").text
        self.assertEqual(page.count("Second version (FASTA)"), 1)
        self.assertIn(f'href="/samples/{self.s0.id}/download/second_version"', page)

    def test_the_export_zip_holds_it_and_its_summary(self):
        r = self._client().get(f"/samples/{self.s0.id}/export")
        self.assertEqual(r.status_code, 200)
        names = zipfile.ZipFile(io.BytesIO(r.content)).namelist()
        stem = self.s0.alias
        self.assertIn(f"{stem}/{stem}{jobs.VERSION_SUFFIX}", names)
        self.assertIn(f"{stem}/support/{V.SUMMARY_FILENAME}", names)
        r = self._client().get(f"/samples/{self.samples[1].id}/export")
        names = zipfile.ZipFile(io.BytesIO(r.content)).namelist()
        self.assertFalse(any("second_version" in n for n in names))

    def test_the_deliverables_keep_this_runs_and_drop_an_earlier_one(self):
        sub = Path(self.run.raw_path).parent / "sub9"
        (sub / "10_reorient").mkdir(parents=True, exist_ok=True)
        (sub / "10_reorient" / "barcode01.fasta").write_text(f">barcode01\n{PLASMIDS[0]}\n")
        (sub / "16_second").mkdir(parents=True, exist_ok=True)
        (sub / "16_second" / f"barcode01{V.FASTA_SUFFIX}").write_text(
            f">barcode01.second_version second version, 29% of the reads\n{self.seq}\n")
        V.write_summary(sub / "16_second" / V.SUMMARY_FILENAME, [self.res])
        (self.deliv / f"old-alias{jobs.VERSION_SUFFIX}").write_text(">old\nA\n")
        deliv = jobs._flush_deliverables(sub, self.s0, None)
        self.assertEqual(deliv, self.deliv)
        kept = sorted(p.name for p in deliv.glob(f"*{jobs.VERSION_SUFFIX}"))
        self.assertEqual(kept, [f"{self.s0.alias}{jobs.VERSION_SUFFIX}"])
        text = (deliv / kept[0]).read_text()
        self.assertTrue(text.startswith(f">{self.s0.alias}.second_version second version, "
                                        f"29% of the reads"))
        self.assertIn(self.seq, text.replace("\n", ""))
        row = V.read_summary(deliv / "support" / V.SUMMARY_FILENAME)["barcode01"]
        self.assertEqual((row["status"], row["share"]), ("built", "0.29"))

    def test_a_run_without_one_leaves_none(self):
        sub = Path(self.run.raw_path).parent / "sub8"
        (sub / "10_reorient").mkdir(parents=True, exist_ok=True)
        (sub / "10_reorient" / "barcode01.fasta").write_text(f">barcode01\n{PLASMIDS[0]}\n")
        deliv = jobs._flush_deliverables(sub, self.s0, None)
        self.assertEqual(list(deliv.glob(f"*{jobs.VERSION_SUFFIX}")), [])
        self.assertFalse((deliv / "support" / V.SUMMARY_FILENAME).exists())


if __name__ == "__main__":
    import unittest
    unittest.main()

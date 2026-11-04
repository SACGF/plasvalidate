"""A design's map on the References page (#33): a GenBank design's from its own features at
once; a FASTA design's annotated once in the background (never in the page request), then
served from what was kept.

Run (web env, repo root):  python -m unittest tests_web.test_reference_map -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import random
import unittest
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, jobs, models, references

from tests_web.harness import PortalTest
from tests_web.test_design_genbank_portal import SeqIO, _gb


class DesignMapTest(PortalTest):
    def setUp(self):
        super().setUp()
        rng = random.Random(3)
        self.seq = "".join(rng.choice("ACGT") for _ in range(1200))
        self.run_, _ = self.make_run(1)
        self.owner = self.db.get(models.User, self.run_.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)
        self.queued = []
        fake = mock.Mock()
        fake.enqueue = lambda fn, *a, **kw: self.queued.append((fn, a))
        self._patch(jobs, "queue_low", fake)

    def _set(self, texts):
        rs = references.create_set(self.db, self.owner.id, "designs", None, texts)
        return rs.references[0]

    def test_a_fasta_design_is_annotated_once_in_the_background(self):
        ref = self._set(f">pA\n{self.seq}\n")
        url = f"/references/{ref.id}/map"
        self.assertEqual(self.client.get(url).json(), {"state": "queued"})
        self.assertEqual(self.client.get(url).json(), {"state": "queued"})
        self.assertEqual(len(self.queued), 1)                     # asked twice, queued once
        fn, args = self.queued[0]
        feats = [("AmpR", "CDS", 100, 960, -1, None, "pLannotate")]
        with mock.patch("validation_engine.design_features.DesignAnnotator.__call__",
                        return_value=feats):
            self.assertEqual(fn(*args), "done")
        m = self.client.get(url).json()
        self.assertEqual((m["state"], m["n"], m["source"]), ("ready", 1, "pLannotate"))
        self.assertIn('<svg class="cmpmap"', m["svg"])
        self.assertIn(">AmpR</text>", m["svg"])
        self.assertEqual(m["legend"], [{"colour": "#0B6E64", "words": "coding sequence"}])
        self.assertEqual(len(self.queued), 1)

    @unittest.skipIf(SeqIO is None, "needs Biopython")
    def test_a_genbank_design_draws_its_own_features_at_once(self):
        ref = self._set([_gb("pA", self.seq)])
        m = self.client.get(f"/references/{ref.id}/map").json()
        self.assertEqual((m["state"], m["source"]), ("ready", "GenBank"))
        self.assertIn("myGene", m["svg"])
        self.assertEqual(self.queued, [])

    def test_only_for_those_who_may_use_the_set(self):
        ref = self._set(f">pA\n{self.seq}\n")
        other = models.User(email="nosy3@t.test", password_hash="x")
        self.db.add(other)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: other
        self.assertEqual(self.client.get(f"/references/{ref.id}/map").status_code, 404)
        self.assertEqual(self.queued, [])

    def test_the_page_offers_it(self):
        ref = self._set(f">pA\n{self.seq}\n")
        page = self.client.get("/references").text
        self.assertIn(f'<details class="refmap" data-ref="{ref.id}"><summary>Map</summary>', page)


if __name__ == "__main__":
    unittest.main()

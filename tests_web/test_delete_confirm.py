"""Deletes are confirmed by the server, not a browser dialog (1.3.1, D1).

Deleting a submitted run, removing or clearing its samples and deleting its raw reads first
render a confirmation page and delete nothing. The second POST must carry the page's token,
signed and bound to the user, their session generation, the action, the run and the samples,
for 15 minutes; a whole run also needs its name typed again. A draft skips it.

Run (web env, repo root):  python -m unittest tests_web.test_delete_confirm -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import re
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, labs, models

from tests_web.harness import PortalTest, confirmed_post
from tests_web.test_login_throttle import _FakeRedis

PW = "Confirm-Pw-123"


class _Confirm(PortalTest):
    def setUp(self):
        super().setUp()
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())
        p.start()
        self.addCleanup(p.stop)
        self.run, self.samples = self.make_run(3, job_status=models.JOB_DONE)
        self.run.name, self.run.submitted = "MYB clones", True
        self.owner = self.run.owner
        self.owner.password_hash = auth.hash_password(PW)
        self.db.commit()
        self.c = self.client(self.owner)

    def client(self, user):
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        self.assertEqual(c.post("/login", data={"email": user.email, "password": PW}).status_code,
                         302)
        return c

    def exists(self, model, pk) -> bool:
        self.db.expire_all()
        return self.db.get(model, pk) is not None

    @staticmethod
    def token(page) -> str:
        return re.search(r'name="confirm" value="([^"]+)"', page.text).group(1)


class RunDeleteTest(_Confirm):
    def test_the_first_post_asks_and_deletes_nothing(self):
        r = self.c.post(f"/runs/{self.run.id}/delete")
        self.assertEqual(r.status_code, 200)
        self.assertIn("Delete this run?", r.text)
        self.assertIn("MYB clones", r.text)
        self.assertIn("Type the run name to confirm", r.text)
        self.assertIn("3 samples", r.text)
        self.assertTrue(self.exists(models.Run, self.run.id))

    def test_the_name_must_be_typed(self):
        page = self.c.post(f"/runs/{self.run.id}/delete")
        r = self.c.post(f"/runs/{self.run.id}/delete",
                        data={"confirm": self.token(page), "typed": "MYB"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("Type the run name exactly as shown to confirm.", r.text)
        self.assertTrue(self.exists(models.Run, self.run.id))
        r = self.c.post(f"/runs/{self.run.id}/delete",
                        data={"confirm": self.token(page), "typed": "  MYB clones "})
        self.assertEqual(r.status_code, 302)
        self.assertFalse(self.exists(models.Run, self.run.id))

    def test_a_forged_or_borrowed_token_is_refused(self):
        other, _ = self.make_run(1, job_status=models.JOB_DONE)
        other.owner_id, other.submitted, other.name = self.owner.id, True, "other"
        self.db.commit()
        page = self.c.post(f"/runs/{other.id}/delete")        # a token for another run
        for token in (self.token(page), "nonsense", ""):
            r = self.c.post(f"/runs/{self.run.id}/delete",
                            data={"confirm": token, "typed": "MYB clones"})
            if token:
                self.assertEqual(r.status_code, 400)
                self.assertIn("This confirmation has expired. Start again from the run page.",
                              r.text)
            else:
                self.assertEqual(r.status_code, 200)            # no token: just the question
        self.assertTrue(self.exists(models.Run, self.run.id))

    def test_a_token_expires_and_sign_out_everywhere_voids_it(self):
        page = self.c.post(f"/runs/{self.run.id}/delete")
        token = self.token(page)
        with mock.patch.object(webapp, "CONFIRM_SECONDS", -1):
            r = self.c.post(f"/runs/{self.run.id}/delete",
                            data={"confirm": token, "typed": "MYB clones"})
        self.assertEqual(r.status_code, 400)
        # a new session generation: the old token no longer matches
        self.owner.session_gen = (self.owner.session_gen or 0) + 1
        self.db.commit()
        c2 = self.client(self.owner)
        r = c2.post(f"/runs/{self.run.id}/delete", data={"confirm": token, "typed": "MYB clones"})
        self.assertEqual(r.status_code, 400)
        self.assertTrue(self.exists(models.Run, self.run.id))

    def test_another_users_token_is_refused_and_others_get_404(self):
        stranger = models.User(email="x@t.test", password_hash=auth.hash_password(PW))
        self.db.add(stranger)
        self.db.commit()
        token = self.token(self.c.post(f"/runs/{self.run.id}/delete"))
        x = self.client(stranger)
        r = x.post(f"/runs/{self.run.id}/delete", data={"confirm": token, "typed": "MYB clones"})
        self.assertEqual(r.status_code, 404)
        self.assertTrue(self.exists(models.Run, self.run.id))

    def test_a_draft_is_deleted_at_once(self):
        self.run.submitted = False
        self.db.commit()
        self.assertEqual(self.c.post(f"/runs/{self.run.id}/delete").status_code, 302)
        self.assertFalse(self.exists(models.Run, self.run.id))

    def test_the_browser_dialog_is_gone_for_a_submitted_run(self):
        page = self.c.get(f"/runs/{self.run.id}").text
        form = re.search(rf'<form method="post" action="/runs/{self.run.id}/delete"[^>]*>', page)
        self.assertIsNotNone(form)
        self.assertNotIn("confirm(", form.group(0))
        self.assertNotIn("return confirm('Clear the selected", page)

    def test_a_lab_manager_is_told_whose_it_is(self):
        manager = models.User(email="m@t.test", password_hash=auth.hash_password(PW))
        self.db.add(manager)
        self.db.commit()
        lab = labs.create_lab(self.db, self.owner, "Smith lab")
        labs.add_member(self.db, lab, "m@t.test", models.LAB_MANAGER)
        self.run.lab_id = lab.id
        self.db.commit()
        r = self.client(manager).post(f"/runs/{self.run.id}/delete")
        self.assertIn(f"It belongs to {self.owner.email}", r.text)


class SamplesTest(_Confirm):
    def test_remove_lists_the_samples_and_needs_the_token(self):
        ids = [self.samples[0].id, self.samples[1].id]
        r = self.c.post(f"/runs/{self.run.id}/delete-samples", data={"sample_ids": ids})
        self.assertEqual(r.status_code, 200)
        self.assertIn("Remove 2 samples from this run?", r.text)
        self.assertIn("s1", r.text)
        self.assertTrue(self.exists(models.Sample, ids[0]))
        r = confirmed_post(self.c, f"/runs/{self.run.id}/delete-samples", {"sample_ids": ids})
        self.assertEqual(r.status_code, 302)
        self.assertFalse(self.exists(models.Sample, ids[0]))
        self.assertTrue(self.exists(models.Sample, self.samples[2].id))

    def test_a_token_for_other_samples_is_refused(self):
        page = self.c.post(f"/runs/{self.run.id}/delete-samples",
                           data={"sample_ids": [self.samples[0].id]})
        r = self.c.post(f"/runs/{self.run.id}/delete-samples",
                        data={"sample_ids": [self.samples[1].id], "confirm": self.token(page)})
        self.assertEqual(r.status_code, 400)
        self.assertTrue(self.exists(models.Sample, self.samples[1].id))

    def test_clear_keeps_the_samples(self):
        sid = self.samples[0].id
        r = self.c.post(f"/runs/{self.run.id}/clear", data={"sample_ids": [sid]})
        self.assertIn("Clear the results of 1 sample?", r.text)
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Sample, sid).job.status, models.JOB_DONE)
        r = confirmed_post(self.c, f"/runs/{self.run.id}/clear", {"sample_ids": [sid]})
        self.assertEqual(r.status_code, 302)
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Sample, sid).job.status, models.JOB_PENDING)

    def test_nothing_chosen_goes_back(self):
        r = self.c.post(f"/runs/{self.run.id}/clear", data={})
        self.assertEqual(r.status_code, 303)

    def test_samples_of_another_run_are_not_listed(self):
        other, (os_,) = self.make_run(1, job_status=models.JOB_DONE)
        r = self.c.post(f"/runs/{self.run.id}/delete-samples", data={"sample_ids": [os_.id]})
        self.assertEqual(r.status_code, 303)                  # none of this run's: nothing to do
        self.assertTrue(self.exists(models.Sample, os_.id))


if __name__ == "__main__":
    import unittest
    unittest.main()

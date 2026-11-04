"""Lab groups and run transfer (labs.py, C3).

Runs, reference sets and configurations belonged to one account: a lab couldn't share its
designs, and a core facility couldn't hand a run to the scientist who owns the clones. Now a
thing saved to a lab is its members' to see and use, its managers' to delete or change, and
still its owner's; and a run can be transferred to another account, files and all.

Run (web env, repo root):  python -m unittest tests_web.test_labs -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

from pathlib import Path
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import auth, configs, labs, models, references, services
from plasvalidate.config import settings

from tests_web.harness import PortalTest, confirmed_post
from tests_web.test_login_throttle import _FakeRedis

PW = "Right-Pw-123"


class _Lab(PortalTest):
    """Owner o@ (manager of the lab), member m@, outsider x@; a finished run of o@'s."""

    def setUp(self):
        super().setUp()
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())
        p.start()
        self.addCleanup(p.stop)
        self.owner, self.member, self.outsider = (self.user(e) for e in ("o@t.test", "m@t.test",
                                                                          "x@t.test"))
        self.lab = labs.create_lab(self.db, self.owner, "Smith lab")
        labs.add_member(self.db, self.lab, "m@t.test")
        self.run, (self.s,) = self.make_run(1, job_status=models.JOB_DONE)
        self.run.owner_id, self.run.submitted = self.owner.id, True
        self.db.commit()

    def user(self, email):
        u = models.User(email=email, password_hash=auth.hash_password(PW))
        self.db.add(u)
        self.db.commit()
        return u

    def client(self, user=None):
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        if user is not None:
            self.assertEqual(c.post("/login", data={"email": user.email,
                                                    "password": PW}).status_code, 302)
        return c

    def to_lab(self, thing):
        thing.lab_id = self.lab.id
        self.db.commit()


class RunAccessTest(_Lab):
    def test_only_the_owner_until_it_is_saved_to_the_lab(self):
        m = self.client(self.member)
        self.assertEqual(m.get(f"/runs/{self.run.id}").status_code, 404)
        r = self.client(self.owner).post(f"/runs/{self.run.id}/lab",
                                         data={"lab_id": str(self.lab.id)})
        self.assertEqual(r.status_code, 303)
        self.assertEqual(m.get(f"/runs/{self.run.id}").status_code, 200)
        self.assertIn("lab: Smith lab", m.get("/dashboard").text)
        self.assertEqual(len(m.get("/api/jobs").json()["rows"]), 1)
        self.assertEqual(self.client(self.outsider).get(f"/runs/{self.run.id}").status_code, 404)

    def test_a_member_uses_it_but_only_a_manager_deletes_it(self):
        self.to_lab(self.run)
        m = self.client(self.member)
        self.assertEqual(m.get(f"/runs/{self.run.id}/results.csv").status_code, 200)
        self.assertEqual(m.get(f"/samples/{self.s.id}/validate").status_code, 200)
        page = m.get(f"/runs/{self.run.id}").text
        self.assertNotIn(f'action="/runs/{self.run.id}/delete"', page)
        self.assertNotIn(f'action="/runs/{self.run.id}/share/reset"', page)
        self.assertNotIn(f'action="/runs/{self.run.id}/transfer"', page)
        for path in ("delete", "share/reset", "delete-samples", "clear"):
            self.assertEqual(m.post(f"/runs/{self.run.id}/{path}").status_code, 404, path)
        self.assertEqual(m.post(f"/runs/{self.run.id}/lab", data={"lab_id": ""}).status_code,
                         403)                                    # the owner moves it
        labs.set_role(self.db, self.lab, self.member.id, models.LAB_MANAGER)
        self.assertEqual(m.post(f"/runs/{self.run.id}/share/reset").status_code, 303)
        rid = self.run.id
        # the server confirms it (1.3.1): the run's name typed again
        self.assertIn(confirmed_post(m, f"/runs/{rid}/delete", typed=self.run.name).status_code,
                      (302, 303))
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.Run, rid))

    def test_leaving_ends_access_and_the_owners_runs_stay_in_the_lab(self):
        self.to_lab(self.run)
        m = self.client(self.member)
        r = m.post(f"/labs/{self.lab.id}/members/{self.member.id}/remove")
        self.assertEqual(r.status_code, 303)
        self.assertEqual(m.get(f"/runs/{self.run.id}").status_code, 404)
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Run, self.run.id).lab_id, self.lab.id)

    def test_only_a_lab_of_yours(self):
        other = labs.create_lab(self.db, self.outsider, "Other lab")
        r = self.client(self.owner).post(f"/runs/{self.run.id}/lab", data={"lab_id": str(other.id)})
        self.assertEqual(r.status_code, 400)


class SetsAndConfigsTest(_Lab):
    def test_a_lab_reference_set(self):
        rs = references.create_set(self.db, self.owner.id, "lab designs", None, ">pA\nACGTACGT\n")
        m = self.client(self.member)
        self.assertNotIn("lab designs", m.get("/references").text)
        self.client(self.owner).post(f"/references/{rs.id}/lab", data={"lab_id": str(self.lab.id)})
        page = m.get("/references").text
        self.assertIn("lab designs", page)
        self.assertNotIn(f'action="/references/{rs.id}/delete"', page)
        self.db.expire_all()
        member, rs = self.db.get(models.User, self.member.id), self.db.get(models.ReferenceSet, rs.id)
        self.assertTrue(webapp._may_use_set(self.db, member, rs))
        self.assertFalse(webapp._may_use_set(self.db, member, rs, manage=True))
        self.assertEqual(m.post(f"/references/{rs.id}/delete").status_code, 404)
        self.assertEqual(self.client(self.outsider).post(
            f"/references/{rs.id}/lab", data={"lab_id": ""}).status_code, 404)

    def test_a_lab_configuration(self):
        cfg = configs.create_config(self.db, self.owner.id, "lab-7kb", {}, 7000, None)
        self.to_lab(cfg)
        self.to_lab(self.run)
        m = self.client(self.member)
        self.assertEqual(m.get(f"/configurations/{cfg.id}").status_code, 200)
        self.assertIn("only its managers and owner can change it",
                      m.get(f"/configurations/{cfg.id}").text)
        self.assertEqual(m.post(f"/configurations/{cfg.id}", data={"name": "x"}).status_code, 404)
        self.assertEqual(m.post(f"/configurations/{cfg.id}/delete").status_code, 404)
        r = m.post(f"/samples/{self.s.id}/set-config", data={"configuration_id": str(cfg.id)})
        self.assertEqual(r.status_code, 200, r.text[:200])
        self.assertIn("lab-7kb", m.get("/configurations").text)
        self.assertEqual(self.client(self.outsider).get(f"/configurations/{cfg.id}").status_code,
                         404)


class LabRulesTest(_Lab):
    def test_members_by_existing_account_only(self):
        with self.assertRaises(ValueError):
            labs.add_member(self.db, self.lab, "nobody@t.test")
        with self.assertRaises(ValueError):
            labs.add_member(self.db, self.lab, "m@t.test")              # already in
        with self.assertRaises(ValueError):
            labs.add_member(self.db, self.lab, settings_anon())

    def test_a_lab_always_has_a_manager(self):
        with self.assertRaises(ValueError):
            labs.remove_member(self.db, self.lab, self.owner.id)        # last manager, not alone
        with self.assertRaises(ValueError):
            labs.set_role(self.db, self.lab, self.owner.id, models.LAB_MEMBER)
        labs.remove_member(self.db, self.lab, self.member.id)
        labs.remove_member(self.db, self.lab, self.owner.id)            # alone: the lab goes
        self.assertIsNone(self.db.get(models.Lab, self.lab.id))

    def test_deleting_a_lab_gives_everything_back(self):
        self.to_lab(self.run)
        r = self.client(self.member).post(f"/labs/{self.lab.id}/delete")
        self.assertEqual(r.status_code, 404)                            # a member can't
        r = self.client(self.owner).post(f"/labs/{self.lab.id}/delete")
        self.assertEqual(r.status_code, 303)
        self.db.expire_all()
        run = self.db.get(models.Run, self.run.id)
        self.assertEqual((run.owner_id, run.lab_id), (self.owner.id, None))

    def test_deleting_the_manager_makes_a_member_manager(self):
        self.to_lab(self.run)
        rid, lab_id, member_id = self.run.id, self.lab.id, self.member.id
        services.delete_user(self.db, self.owner.id)
        self.db.expire_all()
        lab = self.db.get(models.Lab, lab_id)
        self.assertEqual([(m.user_id, m.role) for m in lab.members],
                         [(member_id, models.LAB_MANAGER)])
        self.assertIsNone(self.db.get(models.Run, rid))                  # the owner's run went

    def test_the_labs_page(self):
        c = self.client(self.owner)
        self.assertIn('href="/account/labs"', c.get("/account").text)
        page = c.get("/account/labs").text
        self.assertIn("Smith lab", page)
        self.assertIn("m@t.test", page)
        r = c.post(f"/labs/{self.lab.id}/members", data={"email": "x@t.test", "role": "member"})
        self.assertEqual(r.status_code, 303)
        r = c.post(f"/labs/{self.lab.id}/members", data={"email": "who@t.test"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("they need to sign up first", r.text)
        self.assertEqual(self.client(self.member).post(
            f"/labs/{self.lab.id}/members", data={"email": "x@t.test"}).status_code, 404)
        self.assertEqual(c.post("/labs", data={"name": "Core facility"}).status_code, 303)
        self.assertIn("Core facility", c.get("/account/labs").text)

    def test_the_privacy_page_says_so(self):
        self.assertIn("<b>Labs.</b>", self.client().get("/privacy").text)


def settings_anon():
    from plasvalidate.config import ANON_OWNER_EMAIL
    return ANON_OWNER_EMAIL


class TransferTest(_Lab):
    def _files(self):
        old = settings.user_root(self.owner.id)
        raw = old / "uploads" / "session-abc" / "fastq_pass"
        (raw / "barcode01").mkdir(parents=True)
        (raw / "barcode01" / "r.fastq").write_text("@r\nA\n+\nI\n")
        (raw.parent / "sample_sheet.csv").write_text("barcode,alias\n")
        deliv = old / "deliverables" / f"run{self.run.id}" / "barcode01"
        deliv.mkdir(parents=True)
        (deliv / "report.html").write_text("x")
        v = models.RefValidation(sample_id=self.s.id, status=models.JOB_DONE)
        self.db.add(v)
        self.db.flush()
        (old / "refvalidations").mkdir(parents=True)
        (old / "refvalidations" / f"{v.id}.html").write_text("x")
        v.report_path = str(old / "refvalidations" / f"{v.id}.html")
        self.run.raw_path = str(raw)
        self.s.job.deliverables_path = str(deliv)
        self.db.commit()
        return v

    def test_the_run_and_its_files_become_theirs(self):
        v = self._files()
        self.to_lab(self.run)
        o = self.client(self.owner)
        r = o.post(f"/runs/{self.run.id}/transfer", data={"email": "x@t.test"})
        self.assertEqual(r.status_code, 303)
        self.assertEqual(r.headers["location"], "/dashboard")
        self.db.expire_all()
        run = self.db.get(models.Run, self.run.id)
        new = settings.user_root(self.outsider.id)
        self.assertEqual((run.owner_id, run.lab_id), (self.outsider.id, None))  # not in the lab
        self.assertEqual(run.raw_path, str(new / "uploads" / "session-abc" / "fastq_pass"))
        self.assertTrue((Path(run.raw_path) / "barcode01" / "r.fastq").is_file())
        self.assertTrue((Path(run.raw_path).parent / "sample_sheet.csv").is_file())
        self.assertTrue((Path(run.samples[0].job.deliverables_path) / "report.html").is_file())
        v = self.db.get(models.RefValidation, v.id)
        self.assertTrue(Path(v.report_path).is_file())
        self.assertTrue(v.report_path.startswith(str(new)))
        self.assertFalse((settings.user_root(self.owner.id) / "uploads" / "session-abc").exists())
        self.assertEqual(o.get(f"/runs/{self.run.id}").status_code, 404)
        self.assertEqual(self.client(self.outsider).get(f"/runs/{self.run.id}").status_code, 200)

    def test_a_member_keeps_it_in_the_lab(self):
        self.to_lab(self.run)
        services.transfer_run(self.db, self.run, self.db.get(models.User, self.member.id))
        self.db.expire_all()
        self.assertEqual(self.db.get(models.Run, self.run.id).lab_id, self.lab.id)

    def test_refused(self):
        self.s.job.status = models.JOB_RUNNING
        self.db.commit()
        with self.assertRaises(ValueError):
            services.transfer_run(self.db, self.run, self.outsider)
        r = self.client(self.owner).post(f"/runs/{self.run.id}/transfer",
                                         data={"email": "nobody@t.test"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("Not transferred", r.text)
        self.to_lab(self.run)
        self.assertEqual(self.client(self.member).post(
            f"/runs/{self.run.id}/transfer", data={"email": "m@t.test"}).status_code, 403)


if __name__ == "__main__":
    import unittest
    unittest.main()

"""The audit trail (1.3.1, D1): what was deleted or changed, when, and by whom.

Each event names the run and the accounts by id: no sequence, file name, path, address or
email. Emails are looked up when the page is shown. An owner sees the events of their runs and
their own (Account, Activity); a superuser sees every one (/admin/audit). Kept 365 days by
default, and deleted with the account. Drafts are not recorded.

Run (web env, repo root):  python -m unittest tests_web.test_audit_log -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import datetime as dt
from unittest import mock

from fastapi.testclient import TestClient

from plasvalidate import app as webapp
from plasvalidate import audit, auth, labs, models, services

from tests_web.harness import PortalTest, confirmed_post
from tests_web.test_login_throttle import _FakeRedis

PW = "Audit-Pw-123"


class _Audit(PortalTest):
    def setUp(self):
        super().setUp()
        p = mock.patch.object(auth, "_login_redis", _FakeRedis())
        p.start()
        self.addCleanup(p.stop)
        self.run, self.samples = self.make_run(2, job_status=models.JOB_DONE)
        self.run.submitted, self.run.name = True, "Plate 7"
        self.owner = self.run.owner
        self.owner.password_hash = auth.hash_password(PW)
        self.db.commit()

    def login(self, user):
        c = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(c.close)
        c.post("/login", data={"email": user.email, "password": PW})
        return c

    def user(self, email, *, superuser=False):
        u = models.User(email=email, password_hash=auth.hash_password(PW), is_superuser=superuser)
        self.db.add(u)
        self.db.commit()
        return u

    def events(self, **kw):
        self.db.expire_all()
        return self.db.query(models.AuditEvent).filter_by(**kw).all()


class RecordTest(_Audit):
    def test_a_run_delete_names_the_run_and_no_email(self):
        services.delete_run(self.db, self.run.id, actor=self.owner, audited=True)
        (ev,) = self.events(action="run_deleted")
        self.assertEqual((ev.run_name, ev.run_token, ev.sample_count, ev.actor_kind),
                         ("Plate 7", self.run.token, 2, "user"))
        self.assertEqual((ev.owner_id, ev.actor_id), (self.owner.id, self.owner.id))
        for col in ("run_name", "detail", "run_token"):
            self.assertNotIn("@", getattr(ev, col) or "")

    def test_drafts_are_not_recorded(self):
        self.run.submitted = False
        self.db.commit()
        services.delete_run(self.db, self.run.id, actor=self.owner, audited=True)
        self.assertEqual(self.events(), [])

    def test_the_clean_up_records_an_expired_run(self):
        for s in self.samples:
            s.job.finished_at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=40)
        self.db.commit()
        services.purge_expired_runs()
        (ev,) = self.events(action="run_expired")
        self.assertEqual((ev.actor_kind, ev.actor_id), ("system", None))

    def test_a_lab_manager_and_an_admin_are_named_as_such(self):
        m = self.user("m@t.test")
        lab = labs.create_lab(self.db, self.owner, "Lab")
        labs.add_member(self.db, lab, m.email, models.LAB_MANAGER)
        self.run.lab_id = lab.id
        self.db.commit()
        confirmed_post(self.login(m), f"/runs/{self.run.id}/delete-samples",
                       {"sample_ids": [self.samples[0].id]})
        (ev,) = self.events(action="samples_removed")
        self.assertEqual((ev.actor_kind, ev.actor_id, ev.owner_id), ("lab", m.id, self.owner.id))
        admin = self.user("root@t.test", superuser=True)
        confirmed_post(self.login(admin), f"/runs/{self.run.id}/clear",
                       {"sample_ids": [self.samples[1].id]})
        (ev,) = self.events(action="results_cleared")
        self.assertEqual(ev.actor_kind, "admin")

    def test_a_transfer_is_seen_by_both(self):
        new = self.user("new@t.test")
        services.transfer_run(self.db, self.db.get(models.Run, self.run.id), new, actor=self.owner)
        owners = sorted(ev.owner_id for ev in self.events(action="run_transferred"))
        self.assertEqual(owners, sorted([self.owner.id, new.id]))


class PagesTest(_Audit):
    def test_the_owner_sees_their_activity_with_emails_looked_up(self):
        m = self.user("m@t.test")
        lab = labs.create_lab(self.db, self.owner, "Lab")
        labs.add_member(self.db, lab, m.email, models.LAB_MANAGER)
        self.run.lab_id = lab.id
        self.db.commit()
        services.clear_samples(self.db, self.run.id, [self.samples[0].id], actor=m, audited=True)
        page = self.login(self.owner).get("/account/activity").text
        self.assertIn("Results cleared", page)
        self.assertIn("a lab manager, m@t.test", page)
        self.assertIn("Plate 7", page)
        # the manager sees it too (they did it); an outsider doesn't
        self.assertIn("Results cleared", self.login(m).get("/account/activity").text)
        x = self.user("x@t.test")
        self.assertNotIn("Plate 7", self.login(x).get("/account/activity").text)

    def test_the_account_page_links_it(self):
        page = self.login(self.owner).get("/account").text
        self.assertIn('href="/account/activity"', page)
        self.assertIn("in the last 365 days", page)

    def test_admin_audit_is_superusers_only_and_filters(self):
        services.delete_run(self.db, self.run.id, actor=self.owner, audited=True)
        r = self.login(self.owner).get("/admin/audit")
        self.assertNotEqual(r.status_code, 200)
        admin = self.user("root@t.test", superuser=True)
        a = self.login(admin)
        page = a.get("/admin/audit").text
        self.assertIn("Run deleted", page)
        self.assertIn(self.owner.email, page)
        self.assertNotIn("Plate 7", a.get("/admin/audit?action=reads_deleted").text)
        self.assertIn("Plate 7", a.get("/admin/audit?action=run_deleted").text)
        self.assertNotIn("Plate 7", a.get("/admin/audit?account=nobody@t.test").text)
        self.assertIn("Plate 7", a.get(f"/admin/audit?account={self.owner.email}").text)


class KeepAndForgetTest(_Audit):
    def test_old_events_are_pruned(self):
        audit.record(self.db, audit.RUN_DELETED, actor=self.owner, run=self.run)
        old = audit.record(self.db, audit.RUN_DELETED, actor=self.owner, run=self.run)
        old.at = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=400)
        self.db.commit()
        self.assertEqual(audit.prune(self.db), 1)
        self.assertEqual(len(self.events()), 1)

    def test_an_account_deleted_takes_its_trail_and_leaves_one_anonymous_event(self):
        other = self.user("o2@t.test")
        services.delete_run(self.db, self.run.id, actor=self.owner, audited=True)
        mine = audit.record(self.db, audit.RUN_DELETED, actor=self.owner, owner_id=other.id)
        self.db.commit()
        services.delete_user(self.db, self.owner.id)
        self.assertEqual(self.events(owner_id=self.owner.id), [])
        self.db.expire_all()
        self.assertIsNone(self.db.get(models.AuditEvent, mine.id).actor_id)   # named no more
        (gone,) = self.events(action="account_deleted")
        self.assertEqual((gone.owner_id, gone.actor_id, gone.actor_kind), (None, None, "user"))

    def test_an_admin_delete_names_the_admin(self):
        admin = self.user("root@t.test", superuser=True)
        services.delete_user(self.db, self.owner.id, actor=admin)
        (gone,) = self.events(action="account_deleted")
        self.assertEqual((gone.actor_id, gone.actor_kind), (admin.id, "admin"))

    def test_the_watchdog_prunes(self):
        with mock.patch.object(audit, "prune") as prune:
            webapp._prune_audit()
        prune.assert_called_once()


if __name__ == "__main__":
    import unittest
    unittest.main()

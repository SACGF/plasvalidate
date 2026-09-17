"""Regression: references.assembly_path must not follow a crafted alias/barcode out of the
sample's own deliverables dir into another tenant's assembly (path-traversal, sec/high)."""

from __future__ import annotations

import tempfile
from pathlib import Path

from tests_web.harness import PortalTest

from plasvalidate import references


class AssemblyPathTraversalTest(PortalTest):
    def _dirs(self):
        root = Path(tempfile.mkdtemp(prefix="pv-asm-"))
        self.addCleanup(lambda: __import__("shutil").rmtree(root, ignore_errors=True))
        attacker = root / "user" / "A" / "deliverables" / "run1" / "barcode01"
        victim = root / "user" / "B" / "deliverables" / "run1" / "barcode01"
        attacker.mkdir(parents=True)
        victim.mkdir(parents=True)
        (victim / "victim.final.fasta").write_text(">victim\nACGTACGT\n", encoding="utf-8")
        return attacker, victim

    def test_traversal_alias_cannot_reach_another_tenants_assembly(self):
        attacker, victim = self._dirs()
        _, [s] = self.make_run(1)
        s.alias = "../../../../B/deliverables/run1/barcode01/victim"
        s.job.deliverables_path = str(attacker)
        self.db.commit()

        # The crafted alias resolves to the victim's real file on disk, but it lies
        # outside the attacker's deliverables dir, so it must NOT be returned.
        self.assertTrue((victim / "victim.final.fasta").exists())
        self.assertIsNone(references.assembly_path(s))

    def test_traversal_barcode_is_contained(self):
        attacker, victim = self._dirs()
        _, [s] = self.make_run(1)
        s.alias = ""                       # fall through to the barcode candidate
        s.barcode = "../../../../B/deliverables/run1/barcode01/victim"
        s.job.deliverables_path = str(attacker)
        self.db.commit()

        self.assertIsNone(references.assembly_path(s))

    def test_normal_alias_still_resolves(self):
        attacker, _ = self._dirs()
        (attacker / "s1.final.fasta").write_text(">s1\nACGT\n", encoding="utf-8")
        _, [s] = self.make_run(1)
        s.alias = "s1"
        s.job.deliverables_path = str(attacker)
        self.db.commit()

        got = references.assembly_path(s)
        self.assertEqual(got, attacker / "s1.final.fasta")

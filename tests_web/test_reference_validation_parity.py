"""The portal's reference validation gives the command line's verdict and differences.

It used its own rule (WARN for any difference at 95% identity or more), so one SNP the
command line FAILs came out WARN; it kept only counts, so the page rebuilt without its baked
report said "No variants - the assembly matches the reference base for base" beside
n_snp = 1. It now uses the engine's reference_verdict, stores each difference, and renders
the report and the fallback from them.

Run (web env, repo root):  python -m unittest tests_web.test_reference_validation_parity -v
"""

from __future__ import annotations

import json
import random
from pathlib import Path

from tests_web.harness import PortalTest, jobs, models  # noqa: F401  (sets up test env first)
from plasvalidate.config import settings


def _plain(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


DESIGN = _plain(5000, 1)


def _snp(seq: str, i: int) -> str:
    return seq[:i] + ("A" if seq[i] != "A" else "C") + seq[i + 1:]


class _Refval(PortalTest):
    def _validate(self, assembly: str, *, support: dict[int, dict] | None = None,
                  reference: str = DESIGN):
        _run, [sample] = self.make_run(1, job_status=models.JOB_DONE)
        owner = sample.run.owner_id
        deliv = settings.user_deliverables_dir(owner) / f"run{sample.run_id}" / sample.barcode
        deliv.mkdir(parents=True, exist_ok=True)
        (deliv / f"{sample.alias}.final.fasta").write_text(f">{sample.alias}\n{assembly}\n")
        if support is not None:
            (deliv / "support").mkdir()
            lines = ["pos\tbase\tdepth\tA\tC\tG\tT\tmd\tins"]
            for i, b in enumerate(assembly):
                c = {"A": 0, "C": 0, "G": 0, "T": 0}
                c[b] = 1000
                c.update(support.get(i + 1, {}))
                lines.append(f"{i}\t{b}\t1000\t{c['A']}\t{c['C']}\t{c['G']}\t{c['T']}\t0\t0")
            (deliv / "support" / f"{sample.barcode}.base_support.tsv").write_text(
                "\n".join(lines) + "\n")
        sample.job.deliverables_path = str(deliv)
        rs = models.ReferenceSet(owner_id=owner, name="designs")
        self.db.add(rs)
        self.db.flush()
        full = deliv.parent / "design.fasta"
        full.write_text(f">design\n{reference}\n")
        self.db.add(models.Reference(set_id=rs.id, name="pDesign", full_path=str(full),
                                     full_length=len(reference)))
        v = models.RefValidation(sample_id=sample.id, set_id=rs.id, status=models.JOB_QUEUED)
        self.db.add(v)
        self.db.commit()
        self.assertEqual(jobs.run_reference_validation(v.id), "done")
        return sample, self.reload(v)


class TestVerdict(_Refval):
    def test_one_snp_fails(self):
        _s, v = self._validate(_snp(DESIGN, 2500))
        self.assertEqual(v.verdict, "FAIL")
        details = json.loads(v.details)
        (d,) = details["differences"]
        self.assertEqual((d["kind"], d["plasmid_pos"]), ("SNP", 2501))
        self.assertTrue(any("differs from the reference at 1 position" in f
                            for f in details["failures"]))

    def test_a_3_bp_deletion_fails(self):
        _s, v = self._validate(DESIGN[:3000] + DESIGN[3003:])
        self.assertEqual(v.verdict, "FAIL")
        self.assertEqual([d["kind"] for d in json.loads(v.details)["differences"]], ["DEL"])

    def test_the_same_plasmid_rotated_passes(self):
        _s, v = self._validate(DESIGN[1234:] + DESIGN[:1234])
        self.assertEqual(v.verdict, "PASS")
        self.assertEqual(json.loads(v.details)["differences"], [])

    def test_the_reads_behind_a_difference_come_from_the_kept_track(self):
        _s, v = self._validate(_snp(DESIGN, 2500),
                               support={2501: {"A": 0, "C": 0, "G": 0, "T": 0,
                                               _snp(DESIGN, 2500)[2500]: 690,
                                               DESIGN[2500]: 310}})
        (d,) = json.loads(v.details)["differences"]
        self.assertAlmostEqual(d["plasmid_share"], 0.69)
        self.assertIn("31% of reads carry the reference's version", d["reading"])


class TestReports(_Refval):
    def test_the_baked_report_lists_the_difference(self):
        _s, v = self._validate(_snp(DESIGN, 2500))
        html = Path(v.report_path).read_text()
        self.assertIn("What the reads suggest", html)
        self.assertIn("2,501", html)
        self.assertIn("differs from the reference at 1 position", html)
        self.assertNotIn("matches the reference base for base", html)

    def test_the_rebuilt_report_lists_it_too(self):
        from plasvalidate import app as webapp
        sample, v = self._validate(_snp(DESIGN, 2500))
        Path(v.report_path).unlink()
        html = webapp._ref_report_html(sample, v)
        self.assertIn("2,501", html)
        self.assertIn("FAIL", html)
        self.assertNotIn("matches the reference base for base", html)

    def test_an_older_row_without_the_list_does_not_claim_a_match(self):
        from plasvalidate import app as webapp
        sample, v = self._validate(_snp(DESIGN, 2500))
        Path(v.report_path).unlink()
        v.details = None
        self.db.commit()
        html = webapp._ref_report_html(sample, v)
        self.assertNotIn("matches the reference base for base", html)

    def test_without_a_track_it_says_there_are_no_read_shares(self):
        _s, v = self._validate(_snp(DESIGN, 2500))
        self.assertIn("read support track was not kept",
                      Path(v.report_path).read_text())

    def test_research_use_only(self):
        _s, v = self._validate(DESIGN)
        self.assertIn("For research use only.", Path(v.report_path).read_text())


class TestDeliverablesKeepTheTrack(PortalTest):
    def test_the_support_track_is_kept_with_the_deliverables(self):
        # the scratch subtree is reaped after a run, and a later reference validation needs
        # the per-base reads to say how many carry each version
        subtree = Path(settings.data_dir) / "scratch-test" / "barcode01"
        (subtree / "13_support").mkdir(parents=True)
        for name in ("base_support.tsv", "homopolymers.tsv", "indel_runs.tsv"):
            (subtree / "13_support" / f"barcode01.{name}").write_text("x\n")
        out = Path(settings.data_dir) / "deliv-test"
        jobs._keep_support(subtree, "barcode01", out)
        for name in ("base_support.tsv", "homopolymers.tsv", "indel_runs.tsv"):
            self.assertTrue((out / "support" / f"barcode01.{name}").exists(), name)

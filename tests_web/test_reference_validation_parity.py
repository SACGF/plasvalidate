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
                  reference: str = DESIGN, alignments: list | None = None):
        _run, [sample] = self.make_run(1, job_status=models.JOB_DONE)
        owner = sample.run.owner_id
        deliv = settings.user_deliverables_dir(owner) / f"run{sample.run_id}" / sample.barcode
        deliv.mkdir(parents=True, exist_ok=True)
        # the data folder outlives a test: no other test's support files
        import shutil
        shutil.rmtree(deliv / "support", ignore_errors=True)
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
        if alignments is not None:
            # the reads' alignments the run kept (read_alignments, #7)
            from validation_engine import read_alignments
            w = read_alignments.Writer(
                read_alignments.path_for(deliv / "support", sample.barcode), assembly)
            w.add(alignments)
            w.close()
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


class TestIndelSharesAfterTheRun(_Refval):
    """A design given after the run: an insertion or deletion outside a homopolymer gets its
    read share from the reads' kept alignments (#7); a sample run before they were kept still
    shows none."""

    ASSEMBLY = DESIGN[:3000] + DESIGN[3003:]          # 3 of the design's bases gone after 3,000
    # 90 reads as the plasmid; 10 with the design's 3 bases, between the plasmid's 3,000 and
    # 3,001 (start 500 on the plasmid, 0-based)
    READS = ([(500, 1, [[4000, 0]])] * 90
             + [(500, -1, [[2500, 0], [3, 1], [1500, 0]])] * 10)

    def test_a_deletion_validated_afterwards_gets_its_share(self):
        _s, v = self._validate(self.ASSEMBLY, support={}, alignments=self.READS)
        (d,) = json.loads(v.details)["differences"]
        self.assertEqual((d["kind"], d["plasmid_pos"]), ("DEL", 3000))
        self.assertEqual(d["depth"], 100)
        self.assertAlmostEqual(d["plasmid_share"], 0.9)
        self.assertAlmostEqual(d["reference_share"], 0.1)
        html = Path(v.report_path).read_text()
        self.assertIn("90 of 100 reads (90.0%) carry this plasmid", html)

    def test_an_older_sample_without_them_shows_none(self):
        _s, v = self._validate(self.ASSEMBLY, support={})
        (d,) = json.loads(v.details)["differences"]
        self.assertIsNone(d["plasmid_share"])
        self.assertIn("read alignments weren't kept", d["share_note"])

    def test_alignments_made_on_another_sequence_are_not_used(self):
        # a re-polished sequence one base different: the kept file is for the old one
        other = self.ASSEMBLY[:100] + ("A" if self.ASSEMBLY[100] != "A" else "C") + \
            self.ASSEMBLY[101:]
        sample, v = self._validate(self.ASSEMBLY, support={}, alignments=self.READS)
        deliv = Path(sample.job.deliverables_path)
        (deliv / f"{sample.alias}.final.fasta").write_text(f">x\n{other}\n")
        from validation_engine.read_alignments import path_for
        rows, runs, _ = jobs._support_for(sample, deliv / f"{sample.alias}.final.fasta")
        self.assertFalse(runs.has_alignments)
        self.assertTrue(path_for(deliv / "support", sample.barcode).is_file())

    def test_they_count_in_the_owners_disk_use(self):
        sample, _v = self._validate(self.ASSEMBLY, support={}, alignments=self.READS)
        from validation_engine.read_alignments import path_for
        kept = path_for(Path(sample.job.deliverables_path) / "support", sample.barcode)
        before = settings.user_usage_bytes(sample.run.owner_id)
        size = kept.stat().st_size
        kept.unlink()
        self.assertEqual(before - settings.user_usage_bytes(sample.run.owner_id), size)


class TestReports(_Refval):
    def test_the_baked_report_lists_the_difference(self):
        _s, v = self._validate(_snp(DESIGN, 2500))
        html = Path(v.report_path).read_text()
        self.assertIn("What each difference does", html)
        self.assertIn("2,501", html)
        self.assertIn("<b>Why DIFFERS:</b><ul><li>1 difference from pDesign: T→A at 2,501", html)   # the Validation (1.3.5)
        self.assertNotIn("matches the reference base for base", html)

    def test_the_rebuilt_report_lists_it_too(self):
        from plasvalidate import app as webapp
        sample, v = self._validate(_snp(DESIGN, 2500))
        Path(v.report_path).unlink()
        html = webapp._ref_report_html(sample, v)
        self.assertIn("2,501", html)
        self.assertIn("DIFFERS", html)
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
        self.assertIn("the read support wasn&#x27;t kept for this sequence",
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
        kept = ("base_support.tsv", "homopolymers.tsv", "indel_runs.tsv",
                "read_alignments.tsv.gz")         # and the reads' alignments (#7)
        for name in kept:
            (subtree / "13_support" / f"barcode01.{name}").write_text("x\n")
        out = Path(settings.data_dir) / "deliv-test"
        jobs._keep_support(subtree, "barcode01", out)
        for name in kept:
            self.assertTrue((out / "support" / f"barcode01.{name}").exists(), name)


class DeepDiveTest(_Refval):
    """What the validation report adds over the assembly report (and what it got wrong)."""

    def _set(self, sample, records):
        rs = models.ReferenceSet(owner_id=sample.run.owner_id, name="set")
        self.db.add(rs)
        self.db.flush()
        for name, seq in records:
            f = Path(sample.job.deliverables_path).parent / f"{name}.fasta"
            f.write_text(f">{name}\n{seq}\n")
            self.db.add(models.Reference(set_id=rs.id, name=name, full_path=str(f),
                                         full_length=len(seq)))
        v = models.RefValidation(sample_id=sample.id, set_id=rs.id, status=models.JOB_QUEUED)
        self.db.add(v)
        self.db.commit()
        self.assertEqual(jobs.run_reference_validation(v.id), "done")
        return self.reload(v)

    def test_an_iupac_design_passes_with_no_substitutions(self):
        design = DESIGN[:1200] + "NNK" + DESIGN[1203:]
        clone = DESIGN[:1200] + "GCG" + DESIGN[1203:]
        _s, v = self._validate(clone, reference=design)
        self.assertEqual(v.verdict, "PASS")
        self.assertEqual(v.n_snp, 0)
        html = Path(v.report_path).read_text()
        self.assertIn("What the library positions became", html)
        self.assertIn('class="iu"', html)
        self.assertNotIn('class="mm"', html)

    def test_a_difference_late_in_a_20_kb_plasmid_is_in_the_alignment(self):
        big = _plain(20000, 9)
        _s, v = self._validate(_snp(big, 15000), reference=big)
        html = Path(v.report_path).read_text()
        self.assertIn('class="mm"', html)
        self.assertIn('href="#blk-', html)
        self.assertIn("matching columns", html)

    def test_a_rotated_clone_numbers_the_reference_round_its_circle(self):
        _s, v = self._validate(_snp(DESIGN, 2500)[1234:] + _snp(DESIGN, 2500)[:1234])
        import re
        labels = [int(x) for x in re.findall(r"Ref +(\d+)</span>", Path(v.report_path).read_text())]
        self.assertTrue(labels and max(labels) <= len(DESIGN))

    def test_against_the_runner_up_and_whose_version_the_clone_has(self):
        sample, _v = self._validate(_snp(DESIGN, 2500))
        mutant = _snp(DESIGN, 2500)
        v = self._set(sample, [("pParent", DESIGN), ("pMutant", mutant)])
        self.assertEqual(v.reference.name, "pMutant")
        html = Path(v.report_path).read_text()
        self.assertIn("Against pParent", html)
        self.assertIn("carries pMutant's version at 1", html)

    def test_a_tie_names_the_reference_the_run_was_checked_against(self):
        third = next(b for b in "ACGT" if b not in (DESIGN[2500], _snp(DESIGN, 2500)[2500]))
        clone = DESIGN[:2500] + third + DESIGN[2501:]
        sample, _v = self._validate(clone)
        sample.job.reference_result = json.dumps({"name": "pZed"})
        self.db.commit()
        v = self._set(sample, [("pAlpha", DESIGN), ("pZed", _snp(DESIGN, 2500))])
        self.assertEqual(v.reference.name, "pZed")
        self.assertIn("equally close", Path(v.report_path).read_text())

    def test_the_downloads(self):
        from fastapi.testclient import TestClient
        from plasvalidate import app as webapp, auth
        sample, v = self._validate(_snp(DESIGN, 2500))
        owner = self.db.get(models.User, sample.run.owner_id)
        webapp.app.dependency_overrides[auth.current_user] = lambda: owner
        self.addCleanup(webapp.app.dependency_overrides.clear)
        client = TestClient(webapp.app)
        base = f"/samples/{sample.id}/reference-validation/{v.id}"
        r = client.get(f"{base}/download/differences.csv")
        self.assertEqual(r.status_code, 200)
        self.assertIn("2501", r.text.splitlines()[1])
        r = client.get(f"{base}/download/variants.vcf")
        self.assertIn("pDesign", r.text)
        self.assertEqual(client.get(f"{base}/download/nope.txt").status_code, 404)
        # the report routes beside them still work
        self.assertEqual(client.get(f"{base}/report-data").status_code, 200)

    def test_a_validation_from_before_a_rerun_is_not_this_assembly(self):
        from plasvalidate import app as webapp
        sample, v = self._validate(_snp(DESIGN, 2500))
        rs = v.ref_set
        sample.run.ref_set_id = rs.id
        self.db.commit()
        self.assertEqual(webapp._run_reference_validation(sample).id, v.id)
        sample.job.started_at = v.created_at + __import__("datetime").timedelta(minutes=5)
        self.db.commit()
        self.assertIsNone(webapp._run_reference_validation(sample))

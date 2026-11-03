"""The portal keeps a GenBank design's record and uses its features (see
tests.test_design_features for the lifting itself).

Run (web env, repo root):  python -m unittest tests_web.test_design_genbank_portal -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import io
import random
import unittest
from pathlib import Path

from plasvalidate import app as webapp
from plasvalidate import jobs, references, refreport

from tests_web.harness import PortalTest

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord
except ImportError:                                 # pragma: no cover
    SeqIO = None


def _gb(name: str, seq: str) -> str:
    rec = SeqRecord(Seq(seq), id=name, name=name, description=name,
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features.append(SeqFeature(FeatureLocation(100, 400, strand=1), type="CDS",
                                   qualifiers={"label": ["myGene"]}))
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    return buf.getvalue()


@unittest.skipIf(SeqIO is None, "needs Biopython")
class StoredTest(PortalTest):
    def setUp(self):
        super().setUp()
        rng = random.Random(1)
        self.a = "".join(rng.choice("ACGT") for _ in range(1200))
        self.b = "".join(rng.choice("ACGT") for _ in range(1200))
        self.run_, _ = self.make_run(1)

    def test_each_genbank_record_is_kept_and_a_fasta_has_none(self):
        rs = references.create_set(self.db, self.run_.owner_id, "s", None,
                                   [_gb("pA", self.a) + _gb("pB", self.b), ">pC\nACGTACGT\n"])
        by = {r.name: r for r in rs.references}
        self.assertTrue(Path(by["pA"].genbank_path).read_text().startswith("LOCUS       pA"))
        self.assertIn("myGene", Path(by["pB"].genbank_path).read_text())
        self.assertIsNone(by["pC"].genbank_path)

    def test_added_designs_keep_theirs_too(self):
        rs = references.create_set(self.db, self.run_.owner_id, "s2", None, ">pC\nACGTACGT\n")
        references.add_records(self.db, rs, [_gb("pA", self.a)])
        self.db.refresh(rs)
        pa = next(r for r in rs.references if r.name == "pA")
        self.assertTrue(Path(pa.genbank_path).is_file())

    def test_the_marked_genbank_carries_the_designs_features(self):
        import tempfile
        d = Path(tempfile.mkdtemp(prefix="pv-test-"))
        (d / "x.annotations.gbk").write_text(_gb("clone", self.a))
        out = jobs._marked_genbank(d / "x.final.fasta", self.a, "clone", [],
                                   design_features=[("myGene", "CDS", 101, 400, 1, None, "design"),
                                                    ("wrap", "promoter", 1150, 20, -1, None, "design")])
        rec = next(SeqIO.parse(io.StringIO(out), "genbank"))
        notes = [f.qualifiers.get("note", [""])[0] for f in rec.features]
        self.assertEqual(sum("from the reference's own GenBank" in n for n in notes), 2)
        # pLannotate's on a FASTA design aren't added: the clone's record has pLannotate's own
        out = jobs._marked_genbank(d / "x.final.fasta", self.a, "clone", [], design_features=[
            ("ori", "rep_origin", 101, 400, 1, None, "design-pLannotate")])
        rec = next(SeqIO.parse(io.StringIO(out), "genbank"))
        self.assertFalse(any("own GenBank" in f.qualifiers.get("note", [""])[0] for f in rec.features))

    def test_a_runs_genbank_designs_reach_the_pipeline_with_their_features(self):
        from plasvalidate import models
        from validation_engine.design_features import DesignAnnotator
        rs = references.create_set(self.db, self.run_.owner_id, "s3", None,
                                   [_gb("pA", self.a), ">pC\n" + self.b + "\n"])
        self.run_.ref_set_id = rs.id
        self.db.commit()
        import tempfile
        sub = Path(tempfile.mkdtemp(prefix="pv-test-"))
        path, mode, _ = jobs._sample_references(self.run_.samples[0], sub)
        self.assertEqual(mode, "closest")
        ann = DesignAnnotator(path, out_dir=sub / "d", plannotate=False)
        self.assertEqual(ann("pA", self.a)[0][:4], ("myGene", "CDS", 101, 400))
        self.assertEqual(ann("pC", self.b), [])          # a FASTA one: pLannotate's, in the run

    def test_the_download_and_the_report_name_it(self):
        self.assertEqual(webapp._REF_DOWNLOADS["design.gbk"][0], ".design.gbk")
        self.assertIn(".design.gbk", refreport.VALIDATION_SUFFIXES)
        html = refreport._places({"features": [{"name": "myGene", "role": "a gene",
                                                "source": "design"}]})
        self.assertIn("as your reference's GenBank names it", html)
        # pLannotate's on a FASTA design: named plainly, where it came from on hover
        html = refreport._places({"features": [{"name": "AmpR", "role": "a gene",
                                                "source": "design-pLannotate"}]})
        self.assertIn('title="pLannotate\'s annotation of your reference">AmpR</b>', html)
        self.assertNotIn("GenBank", html)


if __name__ == "__main__":
    unittest.main()

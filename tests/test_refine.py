"""Unit tests for the read-anchored consensus step (steps/refine.py).

``refine_barcode`` realigns every full-length-window read to the reconciled draft and takes
the per-position majority *with indels*, so the plasmid can grow or shrink to match the
reads. The only external dependency is ``mappy``, imported lazily inside the function; these
tests inject a fake ``mappy`` module (scoped per-test via ``mock.patch.dict`` so it does not
collide with the fake registered by tests.test_support_threading) whose ``Aligner.map`` emits
crafted ``FakeHit`` objects. Because ``best_alignment`` walks the CIGAR against the actual
read bases, the *votes* are controlled by the reads written to disk (real FASTQ read by
``iter_records``) while the *geometry* comes from the fake hits. The pure helpers
``_write_track`` and ``_load_single_fasta`` are exercised directly, and the no-draft /
no-reads status branches need no aligner at all.

Run:  python -m unittest tests.test_refine -v
"""

from __future__ import annotations

import random
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

from validation_engine.steps import refine
from validation_engine.steps.refine import RefineResult


# A fixed, non-periodic 40-mer. A repetitive draft (e.g. "ACGT"*10) would have a 20 bp
# terminal overlap and get seam-trimmed by recover_circularity, so a random draft is used
# to keep the refined length equal to the draft length when the reads make no edits.
_RND = random.Random(20240722)
DRAFT40 = "".join(_RND.choice("ACGT") for _ in range(40))


def _draft_with(pos: int, base: str) -> str:
    """DRAFT40 with a single position forced to *base* (so tests know its exact value)."""
    chars = list(DRAFT40)
    chars[pos] = base
    return "".join(chars)


# ---- fake mappy ---------------------------------------------------------------------------
class FakeHit:
    """A crafted minimap2-style hit (same shape as FakeHit in tests/test_align.py)."""

    def __init__(self, strand, r_st, q_st, q_en, cigar, mapq=60, mlen=None, blen=None):
        self.strand, self.r_st, self.q_st, self.q_en = strand, r_st, q_st, q_en
        self.cigar = cigar
        self.mapq = mapq
        span = q_en - q_st
        self.mlen = span if mlen is None else mlen
        self.blen = span if blen is None else blen


def _fake_mappy(mapper):
    """Build a fake ``mappy`` module whose Aligner.map delegates to *mapper(q0, L)*."""
    mod = types.ModuleType("mappy")

    class Aligner:
        def __init__(self, seq=None, preset=None):
            self._L = (len(seq) // 2) if seq else 0   # refine doubles the reference (seq+seq)

        def __bool__(self):
            return self._L > 0

        def map(self, q0, buf=None):
            return mapper(q0, self._L)

    mod.Aligner = Aligner
    mod.ThreadBuffer = type("ThreadBuffer", (), {})
    return mod


def _plain(q0, _L):
    """Every read aligns forward, full length, all-match at r_st=0."""
    n = len(q0)
    return [FakeHit(1, 0, 0, n, [(n, 0)])]


def _none(_q0, _L):
    return []


def _insertion(q0, _L):
    """42 bp reads carry a 2 bp insertion before ref position 20; 40 bp reads match fully."""
    n = len(q0)
    if n == 42:
        return [FakeHit(1, 0, 0, 42, [(20, 0), (2, 1), (20, 0)])]
    return [FakeHit(1, 0, 0, n, [(n, 0)])]


def _deletion(q0, _L):
    """39 bp reads delete ref position 20; 40 bp reads match fully."""
    n = len(q0)
    if n == 39:
        return [FakeHit(1, 0, 0, 39, [(20, 0), (1, 2), (19, 0)])]
    return [FakeHit(1, 0, 0, n, [(n, 0)])]


def _seam(q0, _L):
    """60 bp reads insert a 20 bp copy of the draft's tail (draft[20:40]) BEFORE ref
    position 0 (CIGAR I(20) then M(40)), so the refined molecule grows across the origin
    and repeats its own tail at the head; 40 bp reads match fully. This is what makes
    recover_circularity find a nonzero terminal overlap to trim."""
    n = len(q0)
    if n == 60:
        return [FakeHit(1, 0, 0, 60, [(20, 1), (40, 0)])]
    return [FakeHit(1, 0, 0, n, [(n, 0)])]


# ---- disk helpers -------------------------------------------------------------------------
def _write_fasta(path: Path, seq: str, header: str = ">barcode01") -> None:
    lines = [header]
    for i in range(0, len(seq), 60):
        lines.append(seq[i:i + 60])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_fastq(path: Path, seqs: list[str]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for i, s in enumerate(seqs):
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


class _RefineHarness(unittest.TestCase):
    """Common helper: write draft + reads, run refine_barcode under a fake mappy."""

    def _refine(self, mapper, draft_seq, read_seqs, **kw):
        d = Path(tempfile.mkdtemp())
        draft = d / "barcode01.fasta"
        reads = d / "barcode01.fastq"
        out = d / "out"
        _write_fasta(draft, draft_seq)
        _write_fastq(reads, read_seqs)
        with mock.patch.dict(sys.modules, {"mappy": _fake_mappy(mapper)}):
            res = refine.refine_barcode("barcode01", draft, reads, out, **kw)
        return res, out

    def _out_seq(self, out: Path) -> str:
        _header, seq = refine._load_single_fasta(out / "barcode01.fasta")
        return seq


class TestCleanPileup(_RefineHarness):
    def test_identical_reads_reproduce_draft(self):
        reads = [DRAFT40] * 10
        res, out = self._refine(_plain, DRAFT40, reads)
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.draft_length, 40)
        self.assertEqual(res.length, 40)
        self.assertEqual(res.trimmed, 0)               # non-periodic draft: no seam trim
        self.assertEqual(res.reads_in_window, 10)
        self.assertEqual(res.reads_used, 10)
        self.assertEqual(res.subs, 0)
        self.assertEqual(res.inserted_bp, 0)
        self.assertEqual(res.deleted_bp, 0)
        self.assertEqual(res.covered, 40)
        self.assertEqual(res.low_agreement, 0)
        self.assertEqual(res.mean_agreement, 1.0)
        self.assertEqual(res.min_agreement, 1.0)
        self.assertEqual(res.mean_depth, 10.0)
        self.assertEqual(self._out_seq(out), DRAFT40)  # written FASTA equals the draft


class TestThreadBufferReused(unittest.TestCase):
    def test_single_buffer_reused_across_all_reads(self):
        # The per-read realignment loop must allocate ONE mappy.ThreadBuffer and reuse it for
        # every read (not a fresh scratch pool per read). Build a fake mappy whose Aligner.map
        # records the buf it receives, run refine over 5 reads, and assert every call got the
        # same non-None ThreadBuffer instance.
        received: list = []
        mod = types.ModuleType("mappy")
        ThreadBuffer = type("ThreadBuffer", (), {})

        class Aligner:
            def __init__(self, seq=None, preset=None):
                self._L = (len(seq) // 2) if seq else 0

            def __bool__(self):
                return self._L > 0

            def map(self, q0, buf=None):
                received.append(buf)
                n = len(q0)
                return [FakeHit(1, 0, 0, n, [(n, 0)])]

        mod.Aligner = Aligner
        mod.ThreadBuffer = ThreadBuffer

        d = Path(tempfile.mkdtemp())
        draft = d / "barcode01.fasta"
        reads = d / "barcode01.fastq"
        _write_fasta(draft, DRAFT40)
        _write_fastq(reads, [DRAFT40] * 5)
        with mock.patch.dict(sys.modules, {"mappy": mod}):
            res = refine.refine_barcode("barcode01", draft, reads, d / "out")

        self.assertEqual(res.reads_used, 5)
        self.assertEqual(len(received), 5)                       # one map() per read
        self.assertTrue(all(b is not None for b in received))    # buf actually plumbed through
        self.assertIsInstance(received[0], ThreadBuffer)
        # every read reused the SAME buffer object (not a per-read allocation)
        self.assertEqual(len(set(id(b) for b in received)), 1)


class TestDimerNotDoubleCounted(_RefineHarness):
    def test_tandem_dimer_read_counts_one_pass_over_the_circle(self):
        # Reference is doubled (draft+draft) for circular wrap. A tandem-dimer read (~2L)
        # aligns across the whole doubled reference; without a one-pass cap every draft
        # position would be counted twice, inflating depth (6 reads -> depth 12) and
        # agreement. The cap must count each dimer once (depth 6) and still reproduce L.
        def _dimer(q0, _L):
            return [FakeHit(1, 0, 0, len(q0), [(len(q0), 0)])]

        dimers = [DRAFT40 + DRAFT40] * 6
        res, out = self._refine(_dimer, DRAFT40, dimers)
        self.assertEqual(res.status, "ok")
        self.assertEqual(res.reads_used, 6)
        self.assertEqual(res.draft_length, 40)
        self.assertEqual(res.length, 40)                  # one pass, not doubled
        self.assertEqual(res.mean_depth, 6.0)             # 6, not 12 (no double-count)
        self.assertEqual(res.covered, 40)                 # every position, once
        self.assertEqual(self._out_seq(out), DRAFT40)


class TestSubstitution(_RefineHarness):
    def test_majority_substitution_and_negative_contrast(self):
        draft = _draft_with(20, "A")
        # 8/10 reads carry 'C' at position 20 (>= min_frac 0.6) -> substitution wins
        majority = [_draft_with(20, "C")] * 8 + [draft] * 2
        res, out = self._refine(_plain, draft, majority)
        self.assertEqual(res.subs, 1)
        self.assertEqual(res.covered, 40)
        self.assertEqual(self._out_seq(out)[20], "C")

        # 3/10 reads carry 'C' (0.3 < 0.6) -> the draft base is kept
        minority = [_draft_with(20, "C")] * 3 + [draft] * 7
        res2, out2 = self._refine(_plain, draft, minority)
        self.assertEqual(res2.subs, 0)
        self.assertEqual(self._out_seq(out2)[20], "A")

    def test_substitution_at_exact_min_frac_boundary(self):
        # Winning base at EXACTLY min_frac (6/10 == 0.6): the comparison is `>= min_frac`,
        # so the substitution IS applied. Pins the inclusive edge (a `>` mutation drops it).
        draft = _draft_with(20, "A")
        reads = [_draft_with(20, "C")] * 6 + [draft] * 4      # C wins 6-4; 6/10 == 0.6
        res, out = self._refine(_plain, draft, reads)
        self.assertEqual(res.subs, 1)
        self.assertEqual(self._out_seq(out)[20], "C")


class TestInsertion(_RefineHarness):
    def test_majority_insertion_grows_plasmid(self):
        draft = DRAFT40
        ins_read = draft[:20] + "GG" + draft[20:]      # 42 bp with a 2 bp insertion
        reads = [ins_read] * 8 + [draft] * 2
        res, out = self._refine(_insertion, draft, reads)
        self.assertEqual(res.inserted_bp, 2)
        self.assertEqual(res.deleted_bp, 0)
        self.assertEqual(res.subs, 0)
        self.assertEqual(res.length, 42)               # refined length (no seam trim)
        self.assertEqual(res.trimmed, 0)
        self.assertEqual(self._out_seq(out), draft[:20] + "GG" + draft[20:])

    def test_minority_insertion_not_applied(self):
        draft = DRAFT40
        ins_read = draft[:20] + "GG" + draft[20:]
        reads = [ins_read] * 3 + [draft] * 7           # 3/10 < indel_frac 0.6
        res, out = self._refine(_insertion, draft, reads)
        self.assertEqual(res.inserted_bp, 0)
        self.assertEqual(res.length, 40)
        self.assertEqual(self._out_seq(out), draft)

    def test_insertion_at_exact_indel_frac_boundary(self):
        # Insertion supported by EXACTLY indel_frac (6/10 == 0.6): the comparison is
        # `>= indel_frac`, so the insertion IS applied. Pins the inclusive edge.
        draft = DRAFT40
        ins_read = draft[:20] + "GG" + draft[20:]
        reads = [ins_read] * 6 + [draft] * 4           # 6/10 == 0.6 == indel_frac
        res, out = self._refine(_insertion, draft, reads)
        self.assertEqual(res.inserted_bp, 2)
        self.assertEqual(res.length, 42)
        self.assertEqual(self._out_seq(out), draft[:20] + "GG" + draft[20:])


class TestCircularSeamTrim(_RefineHarness):
    def test_growth_across_origin_retrims_seam(self):
        # 8/10 reads duplicate the draft's tail (draft[20:40]) before the origin, growing the
        # molecule across the circular seam. The refined 60-mer then starts and ends with the
        # same 20 bp, so recover_circularity trims k == 20 and final_len == 60 - 20 == 40.
        # This is the only test where trimmed > 0, exercising `final_len = len(seq) - trimmed`.
        draft = DRAFT40
        ins_read = draft[20:40] + draft                # 60 bp: 20 bp seam copy + full draft
        reads = [ins_read] * 8 + [draft] * 2
        res, out = self._refine(_seam, draft, reads)
        self.assertEqual(res.inserted_bp, 20)
        self.assertEqual(res.deleted_bp, 0)
        self.assertEqual(res.subs, 0)
        self.assertEqual(res.draft_length, 40)
        self.assertEqual(res.trimmed, 20)              # duplicated seam re-trimmed
        self.assertEqual(res.length, 40)               # len(refined 60) - trimmed 20
        # written FASTA has the seam removed -> a clean rotation of the draft
        self.assertEqual(self._out_seq(out), draft[20:40] + draft[0:20])


class TestDeletion(_RefineHarness):
    def test_majority_deletion_shrinks_plasmid(self):
        draft = DRAFT40
        del_read = draft[:20] + draft[21:]             # 39 bp, ref position 20 skipped
        reads = [del_read] * 8 + [draft] * 2
        res, out = self._refine(_deletion, draft, reads)
        self.assertEqual(res.deleted_bp, 1)
        self.assertEqual(res.inserted_bp, 0)
        self.assertEqual(res.subs, 0)
        self.assertEqual(res.length, 39)
        self.assertEqual(res.trimmed, 0)
        self.assertEqual(self._out_seq(out), draft[:20] + draft[21:])


class TestLowDepth(_RefineHarness):
    def test_low_depth_region_kept_as_draft(self):
        reads = [DRAFT40] * 3                           # depth 3 < min_depth 5 everywhere
        res, out = self._refine(_plain, DRAFT40, reads)
        self.assertEqual(res.status, "ok")             # reads_used == 3 > 0
        self.assertEqual(res.reads_in_window, 3)
        self.assertEqual(res.reads_used, 3)
        self.assertEqual(res.covered, 0)
        self.assertEqual(res.mean_agreement, 0.0)
        self.assertEqual(res.min_agreement, 0.0)
        self.assertEqual(res.mean_depth, 0.0)
        self.assertEqual(res.length, 40)
        self.assertEqual(self._out_seq(out), DRAFT40)  # draft carried through
        # agreement track: every column blank (no covered column produced an agreement)
        track = (out / f"barcode01.{refine.TRACK_SUFFIX}").read_text().splitlines()
        self.assertEqual(track[0], "pos\tdepth\tagreement")
        rows = track[1:]
        self.assertEqual(len(rows), 40)                # bins clamped to length 40
        for row in rows:
            pos, depth, agree = row.split("\t")
            self.assertEqual(depth, "3.0")
            self.assertEqual(agree, "")


class TestNoDraft(_RefineHarness):
    def test_missing_draft_file(self):
        d = Path(tempfile.mkdtemp())
        draft = d / "missing.fasta"                    # never created
        reads = d / "barcode01.fastq"                  # never read
        res = refine.refine_barcode("bc", draft, reads, d / "out")
        self.assertEqual(res.status, "no_draft")
        self.assertEqual(res.barcode, "bc")
        self.assertIsNone(res.draft_length)
        self.assertIsNone(res.length)
        self.assertIsNone(res.output)

    def test_empty_draft_sequence(self):
        d = Path(tempfile.mkdtemp())
        draft = d / "barcode01.fasta"
        draft.write_text(">barcode01\n", encoding="utf-8")   # header only, L == 0
        res = refine.refine_barcode("barcode01", draft, d / "reads.fastq", d / "out")
        self.assertEqual(res.status, "no_draft")
        self.assertIsNone(res.draft_length)
        self.assertIsNone(res.length)
        self.assertIsNone(res.output)


class TestNoReadsAlign(_RefineHarness):
    def test_reads_present_but_none_align(self):
        reads = [DRAFT40] * 10
        res, out = self._refine(_none, DRAFT40, reads)
        self.assertEqual(res.status, "no_reads")
        self.assertEqual(res.reads_in_window, 10)      # use_all_reads default True
        self.assertEqual(res.reads_used, 0)
        self.assertEqual(res.covered, 0)
        self.assertEqual(res.draft_length, 40)
        self.assertEqual(res.length, 40)
        self.assertEqual(self._out_seq(out), DRAFT40)  # FASTA still written, equals draft


class TestReadWindow(_RefineHarness):
    def test_out_of_window_reads_excluded_when_not_use_all(self):
        # With use_all_reads=False the read-length window is exercised: L=40 -> window is
        # [0.8*40, 1.5*40] == [32, 60]. Only the 40 bp reads are in-window; the 20 bp reads
        # (too short) and 80 bp reads (too long) are dropped BEFORE mapping, so an aberrant
        # base carried by the 20 bp reads never enters the pileup.
        draft = _draft_with(0, "A")
        short = "C" + DRAFT40[1:20]                     # 20 bp, aberrant 'C' at position 0
        long = DRAFT40 + DRAFT40                         # 80 bp, above the window
        reads = [draft] * 6 + [short] * 5 + [long] * 2
        res, out = self._refine(_plain, draft, reads, use_all_reads=False)
        self.assertEqual(res.reads_in_window, 6)         # only the 6 in-window 40 bp reads
        self.assertEqual(res.reads_used, 6)
        self.assertEqual(res.covered, 40)
        self.assertEqual(res.mean_depth, 6.0)            # depth from the in-window reads only
        self.assertEqual(res.subs, 0)
        self.assertEqual(self._out_seq(out)[0], "A")     # aberrant 'C' from short reads excluded
        self.assertEqual(self._out_seq(out), draft)

        # Same reads, use_all_reads=True: now every read enters the window (both bounds lifted).
        res2, _ = self._refine(_plain, draft, reads, use_all_reads=True)
        self.assertEqual(res2.reads_in_window, 13)
        self.assertEqual(res2.reads_used, 13)


class TestCoverageCap(_RefineHarness):
    def test_cap_stops_pileup_early(self):
        # cap_bp = max_coverage * L = 6.0 * 40 = 240. Each 40 bp read adds 40 to covered_bp,
        # so the loop breaks right after the 6th read (covered_bp == 240 >= 240): the cap is
        # inclusive, and reads 7..10 never enter the pileup.
        reads = [DRAFT40] * 10
        res, out = self._refine(_plain, DRAFT40, reads, max_coverage=6.0)
        self.assertEqual(res.reads_in_window, 6)
        self.assertEqual(res.reads_used, 6)              # stopped at the depth budget, not 10
        self.assertEqual(res.mean_depth, 6.0)
        self.assertEqual(res.covered, 40)
        self.assertEqual(self._out_seq(out), DRAFT40)

    def test_zero_max_coverage_disables_cap(self):
        # max_coverage == 0 -> cap_bp is None -> the cap is disabled and every read is used.
        reads = [DRAFT40] * 10
        res, out = self._refine(_plain, DRAFT40, reads, max_coverage=0)
        self.assertEqual(res.reads_used, 10)
        self.assertEqual(res.mean_depth, 10.0)
        self.assertEqual(res.covered, 40)
        self.assertEqual(self._out_seq(out), DRAFT40)


class TestLowAgreement(_RefineHarness):
    def test_near_even_pileup_flags_low_agreement(self):
        draft = _draft_with(20, "A")
        # 9 reads cover every column (depth 9 >= min_depth); at position 20, 5 vote the draft
        # base 'A' and 4 vote 'C' -> winning agreement 5/9 == 0.5556 < low_agree 0.7.
        reads = [draft] * 5 + [_draft_with(20, "C")] * 4
        res, _out = self._refine(_plain, draft, reads)
        self.assertEqual(res.reads_used, 9)
        self.assertEqual(res.covered, 40)
        self.assertEqual(res.subs, 0)                  # 'A' (5) still beats 'C' (4)
        self.assertEqual(res.low_agreement, 1)         # exactly one sub-floor column
        self.assertEqual(res.min_agreement, round(5 / 9, 4))
        self.assertEqual(res.min_agreement, 0.5556)

    def test_agreement_exactly_at_floor_not_flagged(self):
        # Winning agreement EXACTLY at the floor (7/10 == 0.7 == low_agree) is NOT counted as
        # low_agreement: the test is `ag < low_agree` (strict). 'A' wins 7-3 at position 20;
        # every other column is unanimous (agreement 1.0). Pins the exclusive edge.
        draft = _draft_with(20, "A")
        reads = [draft] * 7 + [_draft_with(20, "C")] * 3
        res, _out = self._refine(_plain, draft, reads)
        self.assertEqual(res.reads_used, 10)
        self.assertEqual(res.covered, 40)
        self.assertEqual(res.subs, 0)                  # 'A' (7) still beats 'C' (3)
        self.assertEqual(res.low_agreement, 0)         # 0.7 is not < 0.7 -> not flagged
        self.assertEqual(res.min_agreement, 0.7)


class TestWriteTrackPure(unittest.TestCase):
    def test_downsample_bins_depth_mean_and_blank_agreement(self):
        # 100 columns: depth == index; agreement None for the first 10, else 1/3.
        track = [(i, i, (None if i < 10 else 1 / 3)) for i in range(100)]
        d = Path(tempfile.mkdtemp())
        path = d / "track.tsv"
        refine._write_track(path, track, length=100, bins=10)
        lines = path.read_text().splitlines()
        self.assertEqual(lines[0], "pos\tdepth\tagreement")
        rows = lines[1:]
        self.assertEqual(len(rows), 10)                # exactly `bins` data rows
        expected = [
            "5\t4.5\t",                                 # bin 0: agreements all None -> blank
            "15\t14.5\t0.3333",                         # bin 1..9: mean 1/3 rounded to 4 dp
            "25\t24.5\t0.3333",
            "35\t34.5\t0.3333",
            "45\t44.5\t0.3333",
            "55\t54.5\t0.3333",
            "65\t64.5\t0.3333",
            "75\t74.5\t0.3333",
            "85\t84.5\t0.3333",
            "95\t94.5\t0.3333",
        ]
        self.assertEqual(rows, expected)

    def test_bins_clamped_to_length(self):
        track = [(i, 7, 0.5) for i in range(100)]
        d = Path(tempfile.mkdtemp())
        path = d / "track.tsv"
        refine._write_track(path, track, length=100, bins=250)   # bins > length
        rows = path.read_text().splitlines()[1:]
        self.assertEqual(len(rows), 100)               # clamped to exactly `length` rows


class TestLoadSingleFastaPure(unittest.TestCase):
    def test_reads_and_uppercases_multiline_fasta(self):
        d = Path(tempfile.mkdtemp())
        path = d / "seq.fasta"
        path.write_text(">myheader\nacgtACGT\nttttcccc\n", encoding="utf-8")
        header, seq = refine._load_single_fasta(path)
        self.assertEqual(header, ">myheader")
        self.assertEqual(seq, "ACGTACGTTTTTCCCC")      # concatenated and upper-cased


class TestRefineResult(unittest.TestCase):
    def test_defaults_and_corrections_property(self):
        r = RefineResult("bc")
        self.assertEqual(r.status, "ok")
        self.assertEqual(r.corrections, 0)
        r2 = RefineResult("bc", subs=2, inserted_bp=3, deleted_bp=1)
        self.assertEqual(r2.corrections, 6)


class TestWriteSummary(unittest.TestCase):
    def test_summary_header_and_rows(self):
        d = Path(tempfile.mkdtemp())
        path = d / "summary.tsv"
        results = [
            RefineResult("bcOK", draft_length=40, length=42, reads_in_window=10,
                         reads_used=10, mean_agreement=1.0, min_agreement=1.0,
                         mean_depth=10.0, subs=1, inserted_bp=2, deleted_bp=0,
                         trimmed=0, low_agreement=0, covered=40, status="ok"),
            RefineResult("bcNone", status="no_draft"),
        ]
        refine.write_summary(path, results)
        lines = path.read_text().splitlines()
        self.assertEqual(
            lines[0],
            "barcode\tdraft_length\tlength\treads_in_window\treads_used\tmean_agreement\t"
            "min_agreement\tmean_depth\tsubs\tinserted_bp\tdeleted_bp\ttrimmed\t"
            "low_agreement\tcovered\tstatus",
        )
        self.assertEqual(lines[1], "bcOK\t40\t42\t10\t10\t1.0\t1.0\t10.0\t1\t2\t0\t0\t0\t40\tok")
        # None draft_length/length render as empty fields
        self.assertEqual(lines[2], "bcNone\t\t\t0\t0\t0.0\t0.0\t0.0\t0\t0\t0\t0\t0\t0\tno_draft")


class TestRun(unittest.TestCase):
    def test_run_refines_matched_barcode_and_flags_missing_reads(self):
        d = Path(tempfile.mkdtemp())
        draft_dir = d / "draft"
        reads_dir = d / "reads"
        predict_dir = d / "predict"          # left empty -> no predicted_sizes.tsv
        out_dir = d / "out"
        draft_dir.mkdir()
        reads_dir.mkdir()
        predict_dir.mkdir()
        _write_fasta(draft_dir / "barcode01.fasta", DRAFT40, header=">barcode01")
        _write_fasta(draft_dir / "barcode02.fasta", DRAFT40, header=">barcode02")
        _write_fastq(reads_dir / "barcode01.fastq", [DRAFT40] * 10)   # no reads for barcode02

        with mock.patch.dict(sys.modules, {"mappy": _fake_mappy(_plain)}):
            results = refine.run(draft_dir, reads_dir, out_dir, predict_dir)

        self.assertEqual(len(results), 2)
        by_bc = {r.barcode: r for r in results}
        self.assertEqual(by_bc["barcode01"].status, "ok")
        self.assertEqual(by_bc["barcode01"].reads_used, 10)
        self.assertEqual(by_bc["barcode02"].status, "no_reads")   # no matching reads file
        self.assertTrue((out_dir / "barcode01.fasta").exists())
        self.assertTrue((out_dir / refine.SUMMARY_FILENAME).exists())


class TestLongInsertionConsensus(_RefineHarness):
    """A long block most reads carry, but as slightly different strings (nanopore errors),
    must be inserted as a consensus; the exact-string majority alone never fires on it."""

    BLOCK = "GATTACAGATTACAGATTACAGATTACAGA"      # 30 bp

    def _noisy(self, i):
        b = list(self.BLOCK)
        b[i % len(b)] = "C" if b[i % len(b)] != "C" else "T"   # one distinct error per read
        return "".join(b)

    def _run(self, read_specs, n_plain, poa_ret=None):
        """read_specs: list of (insert_pos, insert_seq). Returns (result, out_seq, poa_calls)."""
        cig = {}
        reads = []
        for pos, ins in read_specs:
            q = DRAFT40[:pos] + ins + DRAFT40[pos:]
            cig[q] = [(pos, 0), (len(ins), 1), (40 - pos, 0)]
            reads.append(q)
        reads += [DRAFT40] * n_plain

        def mapper(q0, _L):
            if q0 in cig:
                return [FakeHit(1, 0, 0, len(q0), cig[q0])]
            return [FakeHit(1, 0, 0, len(q0), [(len(q0), 0)])]

        calls = []

        def poa(segs):
            calls.append(list(segs))
            return self.BLOCK if poa_ret is None else poa_ret

        res, out = self._refine(mapper, DRAFT40, reads, poa=poa)
        return res, self._out_seq(out), calls

    def test_noisy_majority_block_is_inserted(self):
        res, seq, calls = self._run([(20, self._noisy(i)) for i in range(8)], n_plain=2)
        self.assertEqual(seq, DRAFT40[:20] + self.BLOCK + DRAFT40[20:])
        self.assertEqual(res.inserted_bp, 30)
        self.assertEqual(len(calls), 1)
        self.assertEqual(len(calls[0]), 8)

    def test_minority_block_is_not_inserted(self):
        res, seq, calls = self._run([(20, self._noisy(i)) for i in range(4)], n_plain=6)
        self.assertEqual(seq, DRAFT40)
        self.assertEqual(calls, [])

    def test_block_placed_a_few_bp_apart_is_pooled_once(self):
        specs = [(19 + (i % 3), self._noisy(i)) for i in range(9)]   # positions 19, 20, 21
        res, seq, calls = self._run(specs, n_plain=1)
        self.assertEqual(len(calls), 1)                   # one site, not three
        self.assertEqual(len(calls[0]), 9)                # all nine segments pooled
        self.assertEqual(res.inserted_bp, 30)

    def test_short_noisy_insertions_keep_exact_rule(self):
        # 2 bp insertions below _LONG_INS_MIN: distinct strings, no exact majority -> no edit
        res, seq, calls = self._run([(20, ["AC", "GT", "CA", "TG", "AG"][i % 5]) for i in range(8)],
                                    n_plain=2)
        self.assertEqual(seq, DRAFT40)
        self.assertEqual(calls, [])

    def test_identical_long_block_uses_exact_rule_not_poa(self):
        res, seq, calls = self._run([(20, self.BLOCK)] * 8, n_plain=2)
        self.assertEqual(seq, DRAFT40[:20] + self.BLOCK + DRAFT40[20:])
        self.assertEqual(calls, [])

    def test_empty_consensus_leaves_draft(self):
        res, seq, calls = self._run([(20, self._noisy(i)) for i in range(8)], n_plain=2, poa_ret="")
        self.assertEqual(seq, DRAFT40)


if __name__ == "__main__":
    unittest.main(verbosity=2)

"""The pLannotate output cache (validation_engine/annotate_cache.py) and its use in the annotate
step.

pLannotate is never run: ``subprocess.Popen`` is faked the way tests/test_annotate.py fakes it
(the fake writes the files pLannotate would), and the pLannotate identity (its version, install
and databases) is patched to a fixed string except in the tests of the identity itself, which
build a fake install in a temp directory.

Run:  python -m unittest tests.test_annotate_cache -v
"""

from __future__ import annotations

import contextlib
import datetime as dt
import hashlib
import io
import json
import multiprocessing as mp
import os
import shutil
import subprocess
import sys
import time
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

from validation_engine import annotate_cache as ac
from validation_engine.config import PipelineConfig
from validation_engine.steps import annotate

from tests._support import temp_dir

SEQ = "ACGTTGCAAGGCTTAACCGGTTAAGCTAGCTAGGATCCAAGCTT" * 20


def _gbk(n_features: int, date: str = "05-MAR-2020") -> str:
    lines = [f"LOCUS       construct               {len(SEQ)} bp    DNA     circular SYN {date}",
             "FEATURES             Location/Qualifiers",
             "     source          1..100"]
    for i in range(n_features):
        lines += [f"     CDS             {i * 10 + 1}..{i * 10 + 9}", f"                     /label=g{i}"]
    return "\n".join(lines + ["ORIGIN", "        1 acgt", "//"]) + "\n"


def _writer(n_features=2, html="<html>map</html>", date="05-MAR-2020"):
    """A Popen fake that writes pLannotate's three outputs for the barcode in the argv."""
    calls = []

    class _P:
        pid, returncode = 4242, 0

        def __init__(self, cmd, *a, **k):
            calls.append(cmd)
            bc = cmd[cmd.index("--file_name") + 1]
            out = Path(cmd[cmd.index("--output") + 1])
            (out / f"{bc}_pLann.gbk").write_text(_gbk(n_features, date), encoding="utf-8")
            (out / f"{bc}_pLann.html").write_text(html, encoding="utf-8")
            (out / f"{bc}_pLann.csv").write_text(f"sseqid,start\nf,{n_features}\n", encoding="utf-8")

        def communicate(self, timeout=None):
            return "", None
    _P.calls = calls
    return _P


def _must_not_run(*a, **k):
    raise AssertionError("pLannotate must not run on a cache hit")


class _CacheCase(unittest.TestCase):
    def setUp(self):
        self.tmp = temp_dir(self)
        self.cache = ac.AnnotateCache(self.tmp / "cache")
        self.fasta = self.tmp / "in" / "bc01.fasta"
        self.fasta.parent.mkdir()
        self.fasta.write_text(f">bc01\n{SEQ}\n", encoding="utf-8")
        p = mock.patch.object(ac, "plannotate_identity", return_value="plannotate-identity-1")
        p.start()
        self.addCleanup(p.stop)

    def annotate(self, popen, *, barcode="bc01", fasta=None, out=None, cache="default"):
        out = out or self.tmp / f"out_{barcode}"
        with mock.patch.object(annotate.subprocess, "Popen", side_effect=popen):
            return annotate.annotate_barcode(barcode, fasta or self.fasta, out,
                                             cache=self.cache if cache == "default" else cache)

    def entries(self):
        return sorted(p.parent for p in (self.tmp / "cache").rglob(ac.MANIFEST))


class TestKey(unittest.TestCase):
    def test_the_key_changes_with_each_input_and_only_then(self):
        base = ("seqdigest", "ident", ("--html", "--csv"), "")
        k = ac.entry_key(*base)
        self.assertEqual(k, ac.entry_key(*base))
        self.assertNotEqual(k, ac.entry_key("otherseq", *base[1:]))
        self.assertNotEqual(k, ac.entry_key(base[0], "ident2", *base[2:]))
        self.assertNotEqual(k, ac.entry_key(base[0], base[1], ("--html", "--csv", "--detailed"), ""))
        self.assertNotEqual(k, ac.entry_key(*base[:3], "17"))      # a per-user cache

    def test_the_sequence_digest_ignores_header_wrapping_and_case_but_not_bases(self):
        d = temp_dir(self)
        a, b, c, e = (d / n for n in ("a.fa", "b.fa", "c.fa", "e.fa"))
        a.write_text(f">barcode01 some header\n{SEQ}\n")
        b.write_text(">barcode55\n" + "\n".join(SEQ.lower()[i:i + 60]
                                                 for i in range(0, len(SEQ), 60)) + "\n")
        c.write_text(f">barcode01\n{SEQ[:-1]}G\n")
        e.write_text(f">barcode01\n{SEQ}A\n")
        self.assertEqual(ac.sequence_digest(a), ac.sequence_digest(b))
        self.assertNotEqual(ac.sequence_digest(a), ac.sequence_digest(c))
        self.assertNotEqual(ac.sequence_digest(a), ac.sequence_digest(e))

    def test_two_records_are_not_the_same_as_their_concatenation(self):
        d = temp_dir(self)
        (d / "one.fa").write_text(">x\nACGTACGT\n")
        (d / "two.fa").write_text(">x\nACGT\n>y\nACGT\n")
        self.assertNotEqual(ac.sequence_digest(d / "one.fa"), ac.sequence_digest(d / "two.fa"))
        # the same names and bases, split between the records at another place
        (d / "moved.fa").write_text(">x\nACG\n>y\nTACGT\n")
        self.assertNotEqual(ac.sequence_digest(d / "two.fa"), ac.sequence_digest(d / "moved.fa"))

    def test_a_single_records_digest_is_its_bases_alone(self):
        # entries stored before record names counted for several records still hit
        d = temp_dir(self)
        (d / "a.fa").write_text(f">anything at all\n{SEQ.lower()}\n")
        self.assertEqual(ac.sequence_digest(d / "a.fa"),
                         hashlib.sha256(SEQ.encode()).hexdigest())

    def test_several_records_under_other_names_differ(self):
        # pLannotate names each record of a multi-record file in its GenBank (LOCUS
        # sampleA_contig1), so a hit gave sample B sample A's record names (1.0 re-scan P2)
        d = temp_dir(self)
        (d / "a.fa").write_text(f">sampleA_contig1\n{SEQ}\n>sampleA_contig2\nACGTTGCA\n")
        (d / "b.fa").write_text(f">sampleB_contig1\n{SEQ}\n>sampleB_contig2\nACGTTGCA\n")
        (d / "c.fa").write_bytes(f">sampleA_contig1\r\n{SEQ.lower()}\r\n>sampleA_contig2\r\n"
                                 f"ACGT\r\nTGCA\r\n".encode())          # Windows line ends
        self.assertNotEqual(ac.sequence_digest(d / "a.fa"), ac.sequence_digest(d / "b.fa"))
        self.assertEqual(ac.sequence_digest(d / "a.fa"), ac.sequence_digest(d / "c.fa"))

    def test_the_options_pLannotate_runs_with_are_in_the_key(self):
        d = temp_dir(self)
        (d / "a.fa").write_text(f">a\n{SEQ}\n")
        cache = ac.AnnotateCache(d / "c")
        with mock.patch.object(ac, "plannotate_identity", return_value="i"):
            k1 = ac.key_for(cache, d / "a.fa", annotate.PLANNOTATE_OPTIONS)
            with mock.patch.object(annotate, "PLANNOTATE_OPTIONS",
                                   annotate.PLANNOTATE_OPTIONS + ("--detailed",)):
                k2 = ac.key_for(cache, d / "a.fa", annotate.PLANNOTATE_OPTIONS)
        self.assertNotEqual(k1, k2)

    def test_the_options_in_the_key_are_the_ones_on_the_command_line(self):
        d = temp_dir(self)
        (d / "bc01.fasta").write_text(f">bc01\n{SEQ}\n")
        popen = _writer()
        seen = []
        real = ac.key_for

        def spy(cache, fasta, options):
            seen.append(tuple(options))
            return real(cache, fasta, options)
        with mock.patch.object(ac, "plannotate_identity", return_value="i"), \
                mock.patch.object(ac, "key_for", side_effect=spy), \
                mock.patch.object(annotate, "PLANNOTATE_OPTIONS", ("--html", "--csv", "--detailed")), \
                mock.patch.object(annotate.subprocess, "Popen", side_effect=popen):
            annotate.annotate_barcode("bc01", d / "bc01.fasta", d / "out",
                                      cache=ac.AnnotateCache(d / "c"))
        cmd = popen.calls[0]
        self.assertIn("--detailed", cmd)
        self.assertEqual(seen, [("--html", "--csv", "--detailed", annotate.NO_RFAM)])

    def test_the_scope_reaches_the_key(self):
        d = temp_dir(self)
        (d / "a.fa").write_text(f">a\n{SEQ}\n")
        with mock.patch.object(ac, "plannotate_identity", return_value="i"):
            shared = ac.key_for(ac.AnnotateCache(d / "c"), d / "a.fa", ("--html",))
            mine = ac.key_for(ac.AnnotateCache(d / "c", scope="7"), d / "a.fa", ("--html",))
            yours = ac.key_for(ac.AnnotateCache(d / "c", scope="8"), d / "a.fa", ("--html",))
        self.assertEqual(len({shared, mine, yours}), 3)

    def test_no_identity_means_no_key(self):
        d = temp_dir(self)
        (d / "a.fa").write_text(f">a\n{SEQ}\n")
        with mock.patch.object(ac, "plannotate_identity", return_value=None):
            self.assertIsNone(ac.key_for(ac.AnnotateCache(d / "c"), d / "a.fa", ("--html",)))


class TestIdentity(unittest.TestCase):
    """The pLannotate identity: its --version text, a fingerprint of its install and database
    folders, the packages beside it and the search tools it runs."""

    def setUp(self):
        self.tmp = temp_dir(self)
        self.site = self.tmp / "site-packages"
        self.install = self.site / "plannotate"
        self.db = self.install / "data"
        (self.db / "infernal_dbs").mkdir(parents=True)
        (self.install / "annotate.py").write_text("print('pLannotate')\n")
        (self.db / "database-manifest.json").write_text('{"version": 2}')
        self.big = self.db / "infernal_dbs" / "Rfam.cm"
        self.big.write_bytes(b"x" * (ac._HASH_CONTENT_BELOW + 10))
        (self.site / "bokeh-3.9.1.dist-info").mkdir()
        self.version = "pLannotate 2.0.0"
        self.tool = self.tmp / "bin" / "cmscan"
        self.tool.parent.mkdir()
        self.tool.write_text("v1")

    def identity(self):
        text = (f"{self.version}\ninstall: {self.install}\ndatabase path: {self.db}\n"
                "database: plannotate-databases-v2\n")

        def which(name):
            return {"plannotate": "/fake/bin/plannotate", "cmscan": str(self.tool)}.get(name)
        with mock.patch.object(ac.shutil, "which", side_effect=which), \
                mock.patch.object(ac.subprocess, "run",
                                  return_value=SimpleNamespace(returncode=0, stdout=text,
                                                               stderr="")):
            return ac._compute_identity()

    def test_stable_when_nothing_changes(self):
        first = self.identity()
        self.assertIsNotNone(first)
        self.assertEqual(first, self.identity())

    def test_changes_with_the_version(self):
        first = self.identity()
        self.version = "pLannotate 2.0.1"
        self.assertNotEqual(first, self.identity())

    def test_changes_with_a_database_file_size_or_mtime(self):
        first = self.identity()
        os.utime(self.big, ns=(1, 1))                         # same size, new mtime
        second = self.identity()
        self.assertNotEqual(first, second)
        with open(self.big, "ab") as fh:
            fh.write(b"y")
        os.utime(self.big, ns=(1, 1))                         # new size, same mtime
        self.assertNotEqual(second, self.identity())

    def test_changes_with_a_small_file_content_even_at_the_same_size_and_mtime(self):
        manifest = self.db / "database-manifest.json"
        st = manifest.stat()
        first = self.identity()
        manifest.write_text('{"version": 3}')                 # same length
        os.utime(manifest, ns=(st.st_atime_ns, st.st_mtime_ns))
        self.assertNotEqual(first, self.identity())

    def test_changes_with_an_added_database_file(self):
        first = self.identity()
        (self.db / "infernal_dbs" / "Rfam.clanin").write_text("clan")
        self.assertNotEqual(first, self.identity())

    def test_changes_with_a_package_beside_it(self):
        first = self.identity()
        (self.site / "bokeh-3.9.1.dist-info").rename(self.site / "bokeh-3.10.0.dist-info")
        self.assertNotEqual(first, self.identity())

    def test_changes_with_a_search_tool(self):
        first = self.identity()
        self.tool.write_text("version 2")
        self.assertNotEqual(first, self.identity())

    def test_compiled_python_files_do_not_change_it(self):
        first = self.identity()
        (self.install / "__pycache__").mkdir()
        (self.install / "__pycache__" / "annotate.cpython-310.pyc").write_bytes(b"\0" * 50)
        self.assertEqual(first, self.identity())

    def test_none_when_a_named_folder_is_missing(self):
        self.db = self.tmp / "no-such-folder"
        self.assertIsNone(self.identity())

    def test_none_without_plannotate_or_when_it_fails(self):
        with mock.patch.object(ac.shutil, "which", return_value=None):
            self.assertIsNone(ac._compute_identity())
        text = f"pLannotate 2.0.0\ninstall: {self.install}\ndatabase path: {self.db}\n"
        with mock.patch.object(ac.shutil, "which", return_value="/fake/plannotate"), \
                mock.patch.object(ac.subprocess, "run",
                                  return_value=SimpleNamespace(returncode=1, stdout=text,
                                                               stderr="")):
            self.assertIsNone(ac._compute_identity())          # it printed, then failed
        with mock.patch.object(ac.shutil, "which", return_value="/fake/plannotate"), \
                mock.patch.object(ac.subprocess, "run",
                                  return_value=SimpleNamespace(returncode=0, stdout="",
                                                               stderr="")):
            self.assertIsNone(ac._compute_identity())          # it said nothing
        with mock.patch.object(ac.shutil, "which", return_value="/fake/plannotate"), \
                mock.patch.object(ac.subprocess, "run",
                                  side_effect=subprocess.TimeoutExpired("plannotate", 1)):
            self.assertIsNone(ac._compute_identity())

    def _script(self, interpreter: str, conda_style: bool) -> Path:
        exe = self.tmp / "bin" / "plannotate"
        if conda_style:      # how conda writes a console script whose path is too long for #!
            exe.write_text(f"#!/bin/sh\n'''exec' {interpreter} \"$0\" \"$@\"\n' '''\n"
                           "from plannotate.main import main\n")
        else:
            exe.write_text(f"#!{interpreter}\nfrom plannotate.main import main\n")
        return exe

    def in_process_identity(self, exe: Path):
        spec = SimpleNamespace(origin=str(self.install / "__init__.py"))

        def which(name):
            return {"plannotate": str(exe), "cmscan": str(self.tool)}.get(name)
        with mock.patch.object(ac.shutil, "which", side_effect=which), \
                mock.patch.object(ac.importlib.util, "find_spec", return_value=spec), \
                mock.patch.object(ac.subprocess, "run",
                                  side_effect=AssertionError("no subprocess needed")):
            return ac._compute_identity()

    def test_a_script_run_by_this_python_is_identified_without_a_subprocess(self):
        for n, conda_style in enumerate((False, True)):
            (self.install / "__init__.py").write_text("__version__ = '2.0.0'\n")
            exe = self._script(sys.executable, conda_style)
            first = self.in_process_identity(exe)
            self.assertIsNotNone(first)
            os.utime(self.big, ns=(5 + n, 5 + n))             # a database changes
            second = self.in_process_identity(exe)
            self.assertNotEqual(first, second)
            (self.install / "__init__.py").write_text("__version__ = '2.0.1'\n")   # a new version
            self.assertNotEqual(second, self.in_process_identity(exe))

    def test_a_script_run_by_another_python_is_asked_for_its_version(self):
        exe = self._script(str(self.tmp / "other-env" / "bin" / "python"), conda_style=True)
        text = f"pLannotate 2.0.0\ninstall: {self.install}\ndatabase path: {self.db}\n"
        ran = []

        def run(cmd, **kw):
            ran.append(cmd)
            return SimpleNamespace(returncode=0, stdout=text, stderr="")
        with mock.patch.object(ac.shutil, "which",
                               side_effect=lambda n: str(exe) if n == "plannotate" else None), \
                mock.patch.object(ac.subprocess, "run", side_effect=run):
            self.assertIsNotNone(ac._compute_identity())
        self.assertEqual(ran, [[str(exe), "--version"]])

    def test_computed_once_per_process(self):
        ac._IDENTITY.clear()
        self.addCleanup(ac._IDENTITY.clear)
        with mock.patch.object(ac, "_compute_identity", return_value="x") as compute:
            self.assertEqual(ac.plannotate_identity(), "x")
            self.assertEqual(ac.plannotate_identity(), "x")
        self.assertEqual(compute.call_count, 1)


class TestHitAndMiss(_CacheCase):
    def test_a_miss_runs_pLannotate_and_stores_its_outputs(self):
        popen = _writer(n_features=3)
        with self.assertNoLogs(ac.log, level="WARNING"):        # a plain miss is not news
            r = self.annotate(popen)
        self.assertEqual((r.status, r.n_features, r.source), ("ok", 3, "plannotate"))
        self.assertEqual(len(popen.calls), 1)
        (entry,) = self.entries()
        manifest = json.loads((entry / ac.MANIFEST).read_text())
        self.assertEqual(sorted(f["suffix"] for f in manifest["files"]),
                         ["_pLann.csv", "_pLann.gbk", "_pLann.html"])

    def test_a_hit_copies_byte_identical_files_and_skips_pLannotate(self):
        today = dt.date.today().strftime("%d-%b-%Y").upper()
        first = self.annotate(_writer(n_features=3, date=today), barcode="bc01")
        want = {p.name.replace("bc01", "bcXX"): p.read_bytes()
                for p in (self.tmp / "out_bc01").glob("bc01_pLann.*")}
        # the same sequence under another barcode name and FASTA header
        other = self.tmp / "in" / "bcXX.fasta"
        other.write_text(">bcXX different header\n" + SEQ.lower() + "\n")
        with mock.patch.object(ac, "store", side_effect=AssertionError("a hit is not stored")):
            r = self.annotate(_must_not_run, barcode="bcXX", fasta=other)
        got = {p.name: p.read_bytes() for p in (self.tmp / "out_bcXX").glob("bcXX_pLann.*")}
        self.assertEqual(got, want)
        self.assertEqual((r.status, r.n_features, r.source), ("ok", first.n_features, "cache"))
        self.assertEqual(r.gbk, self.tmp / "out_bcXX" / "bcXX_pLann.gbk")
        self.assertEqual(r.html, self.tmp / "out_bcXX" / "bcXX_pLann.html")

    def test_a_hit_restamps_the_genbank_date_as_pLannotate_would_today(self):
        self.annotate(_writer(date="05-MAR-2020"))
        self.annotate(_must_not_run, out=self.tmp / "again")
        today = dt.date.today().strftime("%d-%b-%Y").upper()
        first_line = (self.tmp / "again" / "bc01_pLann.gbk").read_text().splitlines()[0]
        self.assertTrue(first_line.endswith(" " + today), first_line)
        self.assertNotIn("05-MAR-2020", (self.tmp / "again" / "bc01_pLann.gbk").read_text())
        # the rest of the file is untouched
        self.assertEqual((self.tmp / "again" / "bc01_pLann.gbk").read_text().splitlines()[1:],
                         _gbk(2).splitlines()[1:])

    def test_a_different_sequence_misses(self):
        self.annotate(_writer())
        other = self.tmp / "in" / "bc02.fasta"
        other.write_text(f">bc02\n{SEQ}T\n")
        popen = _writer()
        r = self.annotate(popen, barcode="bc02", fasta=other)
        self.assertEqual((len(popen.calls), r.source), (1, "plannotate"))
        self.assertEqual(len(self.entries()), 2)

    def test_several_records_under_other_names_miss(self):
        two = self.tmp / "in" / "sampleA.fasta"
        two.write_text(f">sampleA_contig1\n{SEQ}\n>sampleA_contig2\nACGTTGCA\n")
        self.annotate(_writer(), barcode="sampleA", fasta=two)
        other = self.tmp / "in" / "sampleB.fasta"
        other.write_text(f">sampleB_contig1\n{SEQ}\n>sampleB_contig2\nACGTTGCA\n")
        popen = _writer()
        r = self.annotate(popen, barcode="sampleB", fasta=other)
        self.assertEqual((len(popen.calls), r.source), (1, "plannotate"))
        # under the same names it is a hit
        again = self.tmp / "in" / "sampleC.fasta"
        again.write_text(two.read_text())
        r = self.annotate(_must_not_run, barcode="sampleC", fasta=again)
        self.assertEqual(r.source, "cache")

    def test_a_failed_run_is_not_stored(self):
        class _Fail(_writer()):
            returncode = 1
        r = self.annotate(_Fail)
        self.assertEqual(r.status, "failed")
        self.assertEqual(self.entries(), [])

    def test_no_gbk_is_not_stored(self):
        class _NoFiles:
            pid, returncode = 1, 0

            def __init__(self, *a, **k):
                pass

            def communicate(self, timeout=None):
                return "", None
        self.annotate(_NoFiles)
        self.assertEqual(self.entries(), [])

    def test_the_summary_says_where_each_result_came_from(self):
        self.annotate(_writer(), out=self.tmp / "seed")
        out = self.tmp / "run_out"
        with mock.patch.object(annotate.subprocess, "Popen", side_effect=_must_not_run):
            annotate.run(self.fasta.parent, out, cache=self.cache)
        rows = (out / annotate.SUMMARY_FILENAME).read_text().splitlines()
        self.assertEqual(rows[0].split("\t")[-1], "source")
        self.assertEqual(rows[1].split("\t")[-1], "cache")

    def test_a_prefix_sharing_barcodes_files_are_not_stored_with_it(self):
        # the annotate command writes every barcode into one folder: bc1's entry must not
        # pick up bc10's files
        out = self.tmp / "shared"
        out.mkdir()
        for bc in ("bc10", "bc1"):
            (out / f"{bc}_pLann.gbk").write_text(_gbk(1))
            (out / f"{bc}_pLann.html").write_text(bc)
        self.assertTrue(ac.store(self.cache, "cd" * 32, out, "bc1"))
        (entry,) = self.entries()
        self.assertEqual(sorted(p.name for p in entry.iterdir()),
                         [ac.MANIFEST, "file_pLann.gbk", "file_pLann.html"])
        self.assertEqual((entry / "file_pLann.html").read_text(), "bc1")

    def test_files_named_by_the_barcode_alone_round_trip(self):
        out = self.tmp / "plain"
        out.mkdir()
        (out / "bc01.gbk").write_text(_gbk(1))
        (out / "bc01.html").write_text("map")
        self.assertTrue(ac.store(self.cache, "12" * 32, out, "bc01"))
        dest = self.tmp / "dest"
        dest.mkdir()
        self.assertTrue(ac.fetch(self.cache, "12" * 32, dest, "bc07"))
        self.assertEqual(sorted(p.name for p in dest.iterdir()), ["bc07.gbk", "bc07.html"])

    def test_outputs_without_a_genbank_are_not_stored(self):
        out = self.tmp / "nogbk"
        out.mkdir()
        (out / "bc01_pLann.html").write_text("map")
        ac.store(self.cache, "ef" * 32, out, "bc01")
        self.assertEqual(self.entries(), [])

    def test_storing_a_key_another_worker_stored_first_is_quietly_fine(self):
        out = self.tmp / "o"
        out.mkdir()
        (out / "bc01_pLann.gbk").write_text(_gbk(1))
        self.assertTrue(ac.store(self.cache, "aa" * 32, out, "bc01"))
        with self.assertNoLogs(ac.log, level="WARNING"):
            self.assertTrue(ac.store(self.cache, "aa" * 32, out, "bc01"))
        self.assertEqual(len(self.entries()), 1)

    def test_a_failed_rename_for_another_reason_is_reported(self):
        out = self.tmp / "o"
        out.mkdir()
        (out / "bc01_pLann.gbk").write_text(_gbk(1))
        with mock.patch.object(ac.os, "rename", side_effect=PermissionError(13, "denied")), \
                self.assertLogs(ac.log, level="WARNING"):
            self.assertFalse(ac.store(self.cache, "aa" * 32, out, "bc01"))
        self.assertEqual(self.entries(), [])

    def test_parallel_workers_use_the_cache_too(self):
        self.annotate(_writer(), out=self.tmp / "seed")
        second = self.tmp / "in" / "bc02.fasta"
        second.write_text(f">bc02\n{SEQ}\n")
        out = self.tmp / "pool_out"
        with mock.patch.object(annotate.subprocess, "Popen", side_effect=_must_not_run):
            results = annotate.run(self.fasta.parent, out, processes=2, cache=self.cache)
        self.assertEqual([(r.barcode, r.status, r.source) for r in results],
                         [("bc01", "ok", "cache"), ("bc02", "ok", "cache")])

    def test_identical_samples_have_one_source_whichever_ran_first(self):
        # #57: with the entry made in this run, both read "plannotate" in either order; with
        # it in the cache before the run began, both read "cache"
        second = self.tmp / "in" / "bc02.fasta"
        second.write_text(f">bc02\n{SEQ}\n")

        def run_in(order, started, popen=None):
            out = {}
            for bc in order:
                with mock.patch.object(annotate.subprocess, "Popen", side_effect=popen or _writer()):
                    out[bc] = annotate.annotate_barcode(
                        bc, self.tmp / "in" / f"{bc}.fasta", self.tmp / f"o_{started}_{bc}",
                        cache=self.cache, run_started=started).source
            return out

        t0 = time.time() - 1
        self.assertEqual(run_in(["bc01", "bc02"], t0), {"bc01": "plannotate", "bc02": "plannotate"})
        for p in self.entries():
            shutil.rmtree(p)
        self.assertEqual(run_in(["bc02", "bc01"], t0), {"bc01": "plannotate", "bc02": "plannotate"})
        # a later run, the entry now held from before it began
        later = time.time() + 1
        self.assertEqual(run_in(["bc02", "bc01"], later, _must_not_run),
                         {"bc01": "cache", "bc02": "cache"})

    def test_a_hit_on_an_entry_made_in_this_run_is_not_stored_again(self):
        started = time.time() - 1
        self.annotate(_writer(), out=self.tmp / "seed")
        with mock.patch.object(ac, "store", side_effect=AssertionError("a hit is not stored")), \
                mock.patch.object(annotate.subprocess, "Popen", side_effect=_must_not_run):
            r = annotate.annotate_barcode("bc01", self.fasta, self.tmp / "again", cache=self.cache,
                                          run_started=started)
        self.assertEqual((r.status, r.source), ("ok", "plannotate"))

    def test_an_entry_without_its_stored_time_counts_as_cached(self):
        self.annotate(_writer(), out=self.tmp / "seed")
        (entry,) = self.entries()
        m = json.loads((entry / ac.MANIFEST).read_text())
        del m["stored"]
        (entry / ac.MANIFEST).write_text(json.dumps(m))
        self.assertIsNone(ac.stored_at(self.cache, entry.name))
        with mock.patch.object(annotate.subprocess, "Popen", side_effect=_must_not_run):
            r = annotate.annotate_barcode("bc01", self.fasta, self.tmp / "again", cache=self.cache,
                                          run_started=1e12)
        self.assertEqual(r.source, "cache")

    def test_the_summary_with_the_run_start(self):
        second = self.tmp / "in" / "bc02.fasta"
        second.write_text(f">bc02\n{SEQ}\n")
        out = self.tmp / "run_out"
        with mock.patch.object(annotate.subprocess, "Popen", side_effect=_writer()):
            annotate.run(self.fasta.parent, out, cache=self.cache, run_started=time.time() - 1)
        rows = [r.split("\t") for r in (out / annotate.SUMMARY_FILENAME).read_text().splitlines()]
        self.assertEqual([(r[0], r[-1]) for r in rows[1:]],
                         [("bc01", "plannotate"), ("bc02", "plannotate")])

    def test_a_hit_is_logged(self):
        self.annotate(_writer())
        with self.assertLogs(annotate.log, level="INFO") as logs:
            self.annotate(_must_not_run, out=self.tmp / "again")
        self.assertTrue(any("cache" in m for m in logs.output), logs.output)


class TestDamagedEntries(_CacheCase):
    def _seed(self):
        self.annotate(_writer(n_features=3))
        (entry,) = self.entries()
        return entry

    def _rerun(self):
        popen = _writer(n_features=3)
        with self.assertLogs(ac.log, level="WARNING"):
            r = self.annotate(popen, out=self.tmp / "again")
        self.assertEqual((len(popen.calls), r.status, r.source), (1, "ok", "plannotate"))
        (entry,) = self.entries()                                 # rebuilt, and whole again
        self.assertTrue(ac._read_entry(entry, self._key()))
        return r

    def _key(self):
        return ac.key_for(self.cache, self.fasta, annotate.plannotate_options())

    def test_a_changed_byte_is_ignored_and_rebuilt(self):
        entry = self._seed()
        f = next(entry.glob("*.html"))
        data = bytearray(f.read_bytes())
        data[3] ^= 1
        f.write_bytes(bytes(data))
        self._rerun()

    def test_a_missing_file_is_ignored_and_rebuilt(self):
        entry = self._seed()
        next(entry.glob("*.csv")).unlink()
        self._rerun()

    def test_a_truncated_file_is_ignored_and_rebuilt(self):
        entry = self._seed()
        f = next(entry.glob("*.gbk"))
        f.write_bytes(f.read_bytes()[:20])
        self._rerun()

    def test_a_garbled_manifest_is_ignored_and_rebuilt(self):
        entry = self._seed()
        (entry / ac.MANIFEST).write_text("{not json")
        self._rerun()

    def test_an_entry_without_a_manifest_is_ignored_and_rebuilt(self):
        entry = self._seed()
        (entry / ac.MANIFEST).unlink()
        popen = _writer(n_features=3)
        r = self.annotate(popen, out=self.tmp / "again")
        self.assertEqual((len(popen.calls), r.source), (1, "plannotate"))
        (entry,) = self.entries()
        self.assertTrue(ac._read_entry(entry, self._key()))

    def test_a_manifest_for_another_key_is_not_used(self):
        entry = self._seed()
        m = json.loads((entry / ac.MANIFEST).read_text())
        m["key"] = "0" * 64
        (entry / ac.MANIFEST).write_text(json.dumps(m))
        self._rerun()

    def test_a_manifest_without_a_genbank_is_ignored_and_rebuilt(self):
        entry = self._seed()
        m = json.loads((entry / ac.MANIFEST).read_text())
        m["files"] = [f for f in m["files"] if not f["suffix"].endswith(".gbk")]
        (entry / ac.MANIFEST).write_text(json.dumps(m))
        self._rerun()

    def test_a_suffix_that_leaves_the_output_folder_is_refused(self):
        # an entry naming "/../../escaped.gbk", with every folder it needs in place, would
        # read from beside the entry and write beside the output folder
        entry = self._seed()
        key = self._key()
        m = json.loads((entry / ac.MANIFEST).read_text())
        payload = _gbk(1).encode()
        (entry / "file").mkdir()
        (entry.parent / "escaped.gbk").write_bytes(payload)
        m["files"] = [{"suffix": "/../../escaped.gbk",
                       "sha256": hashlib.sha256(payload).hexdigest()}]
        (entry / ac.MANIFEST).write_text(json.dumps(m))
        dest = self.tmp / "dest" / "out"
        (dest / "bcZ").mkdir(parents=True)
        with self.assertLogs(ac.log, level="WARNING"):
            self.assertFalse(ac.fetch(self.cache, key, dest, "bcZ"))
        self.assertFalse((self.tmp / "dest" / "escaped.gbk").exists())

    def test_a_hit_that_fails_part_way_leaves_nothing_when_pLannotate_then_fails(self):
        self._seed()
        out = self.tmp / "again"
        real = Path.write_bytes
        n = {"calls": 0}

        def flaky(path, data):
            n["calls"] += 1
            if n["calls"] == 2:
                raise OSError(28, "No space left on device")
            return real(path, data)

        class _Fail(_writer()):
            returncode = 1

            def __init__(self, cmd, *a, **k):          # fails without writing anything
                pass
        with mock.patch.object(Path, "write_bytes", flaky), self.assertLogs(ac.log, "WARNING"):
            r = self.annotate(_Fail, out=out)
        self.assertEqual(r.status, "failed")
        self.assertEqual(list(out.iterdir()), [])     # no half of a cached annotation

    def test_nothing_is_left_in_the_output_folder_when_a_hit_fails_part_way(self):
        self._seed()
        out = self.tmp / "again"
        real = Path.write_bytes
        n = {"calls": 0}

        def flaky(path, data):
            n["calls"] += 1
            if n["calls"] == 2:
                raise OSError(28, "No space left on device")
            return real(path, data)
        popen = _writer(n_features=3)
        with mock.patch.object(Path, "write_bytes", flaky), self.assertLogs(ac.log, "WARNING"):
            r = self.annotate(popen, out=out)
        # fell back to pLannotate, whose files are the only ones there (with the key of the
        # entry it stored)
        self.assertEqual((len(popen.calls), r.status, r.source), (1, "ok", "plannotate"))
        self.assertEqual(sorted(p.name for p in out.iterdir()),
                         ["bc01.cache_key", "bc01_pLann.csv", "bc01_pLann.gbk", "bc01_pLann.html"])


class TestCacheKeyRecorded(_CacheCase):
    """The step records which entry it used or made (11_annotate/<barcode>.cache_key), so the
    portal can remove the entry once the last sample that used it is deleted (1.3.1)."""

    def _key(self, fasta=None):
        return ac.key_for(self.cache, fasta or self.fasta, annotate.plannotate_options())

    def test_a_miss_and_a_hit_both_record_the_key(self):
        self.annotate(_writer())
        self.assertEqual((self.tmp / "out_bc01" / "bc01.cache_key").read_text().strip(),
                         self._key())
        self.annotate(_must_not_run, out=self.tmp / "hit")
        self.assertEqual((self.tmp / "hit" / "bc01.cache_key").read_text().strip(), self._key())

    def test_no_key_without_a_cache_or_after_a_failure(self):
        self.annotate(_writer(), cache=None)
        self.assertFalse((self.tmp / "out_bc01" / "bc01.cache_key").exists())

        class _Fail(_writer()):
            returncode = 1

            def __init__(self, cmd, *a, **k):
                pass
        out = self.tmp / "failed"
        out.mkdir()
        (out / "bc01.cache_key").write_text("stale\n")       # an earlier run's
        self.annotate(_Fail, out=out)
        self.assertFalse((out / "bc01.cache_key").exists())

    def test_remove_takes_the_entry_out(self):
        self.annotate(_writer())
        key = self._key()
        self.assertTrue(self.entries())
        self.assertTrue(ac.remove(self.cache, key))
        self.assertEqual(self.entries(), [])
        self.assertFalse(ac.remove(self.cache, key))            # gone already
        self.assertFalse(ac.remove(self.cache, "../../etc"))    # not a key: nothing touched
        self.assertFalse(ac.remove(self.cache, "A" * 64))


class TestCacheErrorsNeverFailASample(_CacheCase):
    def test_an_unwritable_cache_folder_still_annotates(self):
        self.cache = ac.AnnotateCache(self.tmp / "a_file")
        (self.tmp / "a_file").write_text("not a folder")
        popen = _writer()
        with self.assertLogs(ac.log, level="WARNING"):
            r = self.annotate(popen)
        self.assertEqual((r.status, r.source, len(popen.calls)), ("ok", "plannotate", 1))

    def test_an_unexpected_error_in_the_lookup_still_annotates(self):
        popen = _writer()
        with mock.patch.object(ac, "_read_entry", side_effect=RuntimeError("boom")), \
                self.assertLogs(ac.log, level="WARNING"):
            r = self.annotate(popen)
        self.assertEqual((r.status, len(popen.calls)), ("ok", 1))

    def test_an_unexpected_error_in_the_key_still_annotates(self):
        popen = _writer()
        with mock.patch.object(ac, "sequence_digest", side_effect=RuntimeError("boom")), \
                self.assertLogs(ac.log, level="WARNING"):
            r = self.annotate(popen)
        self.assertEqual((r.status, len(popen.calls)), ("ok", 1))

    def test_an_unexpected_error_in_the_store_still_annotates(self):
        popen = _writer()
        with mock.patch.object(ac, "_write_entry", side_effect=RuntimeError("boom")), \
                self.assertLogs(ac.log, level="WARNING"):
            r = self.annotate(popen)
        self.assertEqual((r.status, r.n_features, len(popen.calls)), ("ok", 2, 1))
        self.assertEqual(self.entries(), [])

    def test_an_unexpected_error_in_pruning_still_annotates(self):
        popen = _writer()
        with mock.patch.object(ac, "_remove", side_effect=RuntimeError("boom")), \
                self.assertLogs(ac.log, level="WARNING"):
            self.cache = ac.AnnotateCache(self.tmp / "cache", max_bytes=1)
            r = self.annotate(popen)
        self.assertEqual((r.status, r.n_features, len(popen.calls)), ("ok", 2, 1))

    def test_unknown_pLannotate_identity_runs_without_the_cache(self):
        popen = _writer()
        with mock.patch.object(ac, "plannotate_identity", return_value=None):
            r = self.annotate(popen)
            r2 = self.annotate(popen, out=self.tmp / "again")
        self.assertEqual((r.source, r2.source, len(popen.calls)), ("plannotate", "plannotate", 2))
        self.assertEqual(self.entries(), [])


class TestEviction(_CacheCase):
    def _store(self, name, html_bytes):
        f = self.tmp / "in" / f"{name}.fasta"
        f.write_text(f">{name}\n{SEQ}{'ACGT' * (len(name) + ord(name[-1]))}\n")
        self.annotate(_writer(html="h" * html_bytes), barcode=name, fasta=f)
        return ac.key_for(self.cache, f, annotate.plannotate_options())

    def _size(self):
        return sum(p.stat().st_size for p in (self.tmp / "cache").rglob("*") if p.is_file()
                   and ac._TMP not in p.parts)

    def test_least_recently_used_entries_go_first_and_the_cache_stays_under_its_cap(self):
        self.cache = ac.AnnotateCache(self.tmp / "cache", max_bytes=25_000)
        ka = self._store("bcA", 10_000)
        kb = self._store("bcB", 10_000)
        # bcA is used again, so bcB is now the least recently used
        time.sleep(0.02)
        self.annotate(_must_not_run, barcode="bcA", fasta=self.tmp / "in" / "bcA.fasta",
                      out=self.tmp / "reuse")
        kc = self._store("bcC", 10_000)
        names = {p.name for p in self.entries()}
        self.assertEqual(names, {ka, kc})
        self.assertNotIn(kb, names)
        self.assertLessEqual(self._size(), 25_000)

    def test_entries_unused_for_longer_than_the_age_limit_go(self):
        self.cache = ac.AnnotateCache(self.tmp / "cache", max_age_days=30)
        ka = self._store("bcA", 100)
        (entry,) = self.entries()
        old = time.time() - 31 * 86400
        os.utime(entry / ac.MANIFEST, (old, old))
        kb = self._store("bcB", 100)
        self.assertEqual({p.name for p in self.entries()}, {kb})
        self.assertNotEqual(ka, kb)

    def test_entries_aged_out_no_longer_count_towards_the_cap(self):
        self.cache = ac.AnnotateCache(self.tmp / "cache", max_bytes=25_000, max_age_days=30)
        self._store("bcA", 20_000)
        (old_entry,) = self.entries()
        old = time.time() - 31 * 86400
        os.utime(old_entry / ac.MANIFEST, (old, old))
        kb = self._store("bcB", 10_000)
        kc = self._store("bcC", 10_000)
        self.assertEqual({p.name for p in self.entries()}, {kb, kc})

    def test_the_order_is_last_use_not_folder_order(self):
        # two entries whatever order the folders list in: the older one goes, both ways round
        for newest in ("00", "ff"):
            root = self.tmp / f"order_{newest}"
            cache = ac.AnnotateCache(root, max_bytes=1500)
            for i, shard in enumerate(("00", "ff")):
                entry = cache.base / shard / (shard * 32)
                entry.mkdir(parents=True)
                (entry / "file_pLann.gbk").write_text("g" * 1000)
                (entry / ac.MANIFEST).write_text("{}")
                t = time.time() - (0 if shard == newest else 100)
                os.utime(entry / ac.MANIFEST, (t, t))
            ac.prune(cache)
            self.assertEqual([p.parent.name[:2] for p in root.rglob(ac.MANIFEST)], [newest])

    def test_a_zero_cap_means_no_size_limit(self):
        self.cache = ac.AnnotateCache(self.tmp / "cache", max_bytes=0)
        self._store("bcA", 10_000)
        self._store("bcB", 10_000)
        self.assertEqual(len(self.entries()), 2)

    def test_prune_clears_abandoned_temporary_folders(self):
        self.cache = ac.AnnotateCache(self.tmp / "cache")
        self._store("bcA", 100)
        stale = self.tmp / "cache" / f"v{ac.CACHE_VERSION}" / ac._TMP / "dead.123.abcd"
        stale.mkdir(parents=True)
        (stale / "x").write_text("half written")
        old = time.time() - 2 * ac._STALE_TMP_SECONDS
        os.utime(stale, (old, old))
        fresh = stale.with_name("live.456.ef01")
        fresh.mkdir()
        ac.prune(self.cache)
        self.assertFalse(stale.exists())
        self.assertTrue(fresh.exists())                 # another worker may be writing it

    def test_prune_never_takes_an_entry_still_being_written(self):
        # a worker writes the manifest last and then renames the folder into place; until
        # then it is not the cache's to evict, however small the cap
        self.cache = ac.AnnotateCache(self.tmp / "cache", max_bytes=1)
        writing = self.tmp / "cache" / f"v{ac.CACHE_VERSION}" / ac._TMP / ("ab" * 32 + ".1.x")
        writing.mkdir(parents=True)
        (writing / "file_pLann.gbk").write_text("g" * 1000)
        (writing / ac.MANIFEST).write_text("{}")
        ac.prune(self.cache)
        self.assertTrue((writing / ac.MANIFEST).exists())


def _store_many(root: str, key: str, out_dir: str, barcode: str, barrier, n: int) -> None:
    cache = ac.AnnotateCache(Path(root))
    barrier.wait()
    for _ in range(n):
        ac.store(cache, key, Path(out_dir), barcode)


class TestConcurrentWriters(unittest.TestCase):
    def test_two_processes_storing_the_same_key_leave_one_whole_entry(self):
        tmp = temp_dir(self)
        outs = []
        for i, bc in enumerate(("bcP", "bcQ")):
            out = tmp / f"out{i}"
            out.mkdir()
            (out / f"{bc}_pLann.gbk").write_text(_gbk(4))
            (out / f"{bc}_pLann.html").write_text("m" * 200_000)    # big enough to interleave
            (out / f"{bc}_pLann.csv").write_text("a,b\n")
            outs.append((str(out), bc))
        key = "ab" * 32
        ctx = mp.get_context("fork")
        barrier = ctx.Barrier(2)
        procs = [ctx.Process(target=_store_many,
                             args=(str(tmp / "cache"), key, out, bc, barrier, 15))
                 for out, bc in outs]
        for p in procs:
            p.start()
        for p in procs:
            p.join(60)
            self.assertEqual(p.exitcode, 0)
        cache = ac.AnnotateCache(tmp / "cache")
        dest = tmp / "fetched"
        dest.mkdir()
        self.assertTrue(ac.fetch(cache, key, dest, "bcZ"))
        self.assertEqual((dest / "bcZ_pLann.html").read_text(), "m" * 200_000)
        self.assertEqual(len(list((tmp / "cache").rglob(ac.MANIFEST))), 1)
        leftovers = list((tmp / "cache" / f"v{ac.CACHE_VERSION}" / ac._TMP).iterdir())
        self.assertEqual(leftovers, [])


class TestSwitches(unittest.TestCase):
    def test_no_cache_means_no_cache_folder(self):
        tmp = temp_dir(self)
        (tmp / "in").mkdir()
        (tmp / "in" / "bc01.fasta").write_text(f">bc01\n{SEQ}\n")
        popen = _writer()
        with mock.patch.object(annotate.subprocess, "Popen", side_effect=popen), \
                mock.patch.object(ac, "key_for",
                                  side_effect=AssertionError("no key without a cache")):
            annotate.run(tmp / "in", tmp / "out")
            annotate.run(tmp / "in", tmp / "out2", cache=None)
        self.assertEqual(len(popen.calls), 2)

    def test_from_config(self):
        self.assertIsNone(ac.from_config(PipelineConfig(annotate_cache=False)))
        c = ac.from_config(PipelineConfig(annotate_cache_dir="/x/y", annotate_cache_max_gb=0.5,
                                          annotate_cache_scope="7",
                                          annotate_cache_max_days=30))
        self.assertEqual((c.root, c.max_bytes, c.scope, c.max_age_days),
                         (Path("/x/y"), int(0.5 * 1024 ** 3), "7", 30))

    def test_the_default_folder_is_in_the_users_cache(self):
        c = ac.from_config(PipelineConfig())
        self.assertEqual(c.root, Path.home() / ".cache" / "plasvalidate" / "plannotate")
        self.assertEqual(c.max_bytes, 2 * 1024 ** 3)
        self.assertEqual((c.scope, c.max_age_days), ("", 0))

    def test_the_command_line_flags_reach_the_config(self):
        from validation_engine import cli
        p = cli.build_parser()
        for sub in (["auto", "r", "-o", "o"], ["run-barcode", "barcode01", "-o", "o"]):
            cfg = PipelineConfig.from_args(p.parse_args(sub))
            self.assertTrue(cfg.annotate_cache)
            cfg = PipelineConfig.from_args(p.parse_args(
                sub + ["--no-annotate-cache", "--annotate-cache-dir", "/c",
                       "--annotate-cache-gb", "1.5"]))
            self.assertEqual((cfg.annotate_cache, cfg.annotate_cache_dir,
                              cfg.annotate_cache_max_gb), (False, "/c", 1.5))

    def test_the_annotate_command_uses_the_cache_unless_told_not_to(self):
        from validation_engine import cli
        tmp = temp_dir(self)
        seen = []

        def fake_run(input_dir, output_dir, **kw):
            seen.append(kw.get("cache"))
            return []
        with mock.patch.object(cli.annotate_step, "run", side_effect=fake_run), \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(["annotate", "-i", str(tmp), "-o", str(tmp / "o"), "--no-progress",
                      "--annotate-cache-dir", str(tmp / "c")])
            cli.main(["annotate", "-i", str(tmp), "-o", str(tmp / "o"), "--no-progress",
                      "--no-annotate-cache"])
        self.assertEqual(seen[0].root, tmp / "c")
        self.assertIsNone(seen[1])

    def test_the_annotate_command_takes_the_age_limit(self):
        from validation_engine import cli
        tmp = temp_dir(self)
        seen = []

        def fake_run(input_dir, output_dir, **kw):
            seen.append(kw.get("cache"))
            return []
        with mock.patch.object(cli.annotate_step, "run", side_effect=fake_run), \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(["annotate", "-i", str(tmp), "-o", str(tmp / "o"), "--no-progress",
                      "--annotate-cache-dir", str(tmp / "c"), "--annotate-cache-days", "30"])
        self.assertEqual(seen[0].max_age_days, 30.0)


class TestPipelineWiring(unittest.TestCase):
    def test_the_pipeline_hands_annotate_the_configured_cache(self):
        from tests.test_wsb_pipeline_wiring import FakeStages, run_barcode
        tmp = temp_dir(self)
        seen = []

        class F(FakeStages):
            def annotate_run(self, final_dir, output_dir, **kw):
                seen.append(kw.get("cache"))
                super().annotate_run(final_dir, output_dir, **kw)
        run_barcode(F(), tmp / "a", PipelineConfig(annotate_cache_dir=str(tmp / "c"),
                                                   annotate_cache_scope="9"))
        run_barcode(F(), tmp / "b", PipelineConfig(annotate_cache=False))
        self.assertEqual((seen[0].root, seen[0].scope), (tmp / "c", "9"))
        self.assertIsNone(seen[1])


if __name__ == "__main__":
    unittest.main(verbosity=2)

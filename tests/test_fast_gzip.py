"""Every gzip read and write goes through one helper, which uses ISA-L when it is installed.

python-isal's igzip writes the same gzip format about 2.5x faster than the stdlib at level 1
and reads it about 2.6x faster (409 MB of FASTQ: 6.6 s -> 2.6 s to write, 2.2 s -> 0.83 s
to read). The helper in validation_engine/fastq.py picks it when it imports and falls back to
the stdlib when it doesn't, so nothing else needs to know. ISA-L offers levels 0-3 only, so a
stdlib level above 3 maps to 3. Corrupt compressed data raises ISA-L's own error, which is
not a zlib.error, so every place that caught zlib.error must catch both.

Run:  python -m unittest tests.test_fast_gzip -v
"""

from __future__ import annotations

import ast
import gzip
import io
import random
import sys
import unittest
import zlib
from pathlib import Path
from unittest import mock

from tests._support import has_module, requires, temp_dir
from validation_engine import fastq
from validation_engine.fastq import FastqRecord, iter_records, open_text, write_record

ROOT = Path(__file__).resolve().parents[1]
SAMPLE = ROOT / "plasvalidate" / "example_data" / "sample" / "barcode01.sample.fastq.gz"
requires_isal = requires("isal")


def _reads(n: int = 200, seed: int = 1) -> list[FastqRecord]:
    rng = random.Random(seed)
    out = []
    for i in range(n):
        k = rng.randint(50, 3000)
        out.append(FastqRecord(f"@read{i} runid=x ch={i}", "".join(rng.choices("ACGT", k=k)),
                               "+", "".join(chr(33 + rng.randint(2, 50)) for _ in range(k))))
    return out


def _corrupt(gz: bytes) -> bytes:
    """A gzip stream whose first deflate byte is broken: an invalid block type."""
    bad = bytearray(gz)
    bad[10] = 0xFF
    return bytes(bad)


class TestBackendChoice(unittest.TestCase):
    @requires_isal
    def test_isal_is_used_when_it_is_installed(self):
        from isal import igzip, isal_zlib
        self.assertEqual(fastq._gzip_backend(), (igzip, isal_zlib))
        self.assertIs(fastq._gzip, igzip)
        self.assertIs(fastq._zlib, isal_zlib)

    def test_the_stdlib_is_used_when_isal_is_missing(self):
        with mock.patch.dict(sys.modules, {"isal": None, "isal.igzip": None,
                                           "isal.isal_zlib": None}):
            self.assertEqual(fastq._gzip_backend(), (gzip, zlib))

    def test_the_fallback_reads_and_writes(self):
        out = temp_dir(self) / "r.fastq.gz"
        recs = _reads(20)
        with mock.patch.object(fastq, "_gzip", gzip), mock.patch.object(fastq, "_zlib", zlib):
            with open_text(out, "wt") as fh:
                for r in recs:
                    write_record(fh, r)
            self.assertEqual(list(iter_records(out)), recs)
            with fastq.gzip_open(out, "rb", compresslevel=9) as fh:
                self.assertTrue(fh.read().startswith(b"@read0"))


class TestLevels(unittest.TestCase):
    @requires_isal
    def test_isal_levels_above_3_map_to_3(self):
        self.assertEqual([fastq._level(n) for n in (0, 1, 2, 3, 4, 6, 9)],
                         [0, 1, 2, 3, 3, 3, 3])

    def test_stdlib_levels_pass_through(self):
        with mock.patch.object(fastq, "_gzip", gzip):
            self.assertEqual([fastq._level(n) for n in (1, 4, 6, 9)], [1, 4, 6, 9])

    def test_the_mapped_level_reaches_the_backend(self):
        seen = []
        real = fastq._gzip.open

        def spy(*a, **kw):
            seen.append(kw.get("compresslevel"))
            return real(*a, **kw)

        out = temp_dir(self) / "x.gz"
        with mock.patch.object(fastq._gzip, "open", spy):
            for level in (1, 4, 6):
                with fastq.gzip_open(out, "wb", compresslevel=level) as fh:
                    fh.write(b"x")
        self.assertEqual(seen, [fastq._level(1), fastq._level(4), fastq._level(6)])

    def test_each_engine_call_site_keeps_its_level(self):
        # the stdlib level each writer asked for before still reaches the helper: 1 for the
        # transient read files, 6 for the cross-check's kept reads
        from validation_engine import crosscheck
        from validation_engine.steps import concat
        tmp = temp_dir(self)
        seen = []
        real = fastq._level

        def spy(level):
            seen.append(level)
            return real(level)

        chunk = tmp / "c.fastq"
        chunk.write_text("@r\nACGT\n+\nIIII\n", encoding="utf-8")
        with mock.patch.object(fastq, "_level", spy):
            with open_text(tmp / "t.fastq.gz", "wt") as fh:
                fh.write("@r\nACGT\n+\nIIII\n")
            self.assertEqual(seen, [1])
            concat._append_chunk(chunk, io.BytesIO(), True)
            self.assertEqual(seen, [1, 1])
            crosscheck.write_sample(tmp, "bc01", ["ACGT"], unexplained=1, informative=1)
            self.assertEqual(seen, [1, 1, 6])

    def test_a_stdlib_level_above_3_writes_with_either_backend(self):
        out = temp_dir(self) / "x.gz"
        with fastq.gzip_open(out, "wb", compresslevel=6) as fh:
            fh.write(b"@r\nACGT\n+\nIIII\n")
        self.assertEqual(gzip.decompress(out.read_bytes()), b"@r\nACGT\n+\nIIII\n")


class TestFormat(unittest.TestCase):
    def test_output_is_readable_by_the_stdlib(self):
        out = temp_dir(self) / "r.fastq.gz"
        recs = _reads()
        with open_text(out, "wt") as fh:
            for r in recs:
                write_record(fh, r)
        with gzip.open(out, "rt", encoding="utf-8") as fh:
            text = fh.read()
        self.assertEqual(text, "".join(f"{r.header}\n{r.seq}\n{r.plus}\n{r.qual}\n" for r in recs))

    def test_a_fastq_round_trips_byte_for_byte(self):
        # the bundled sample is real ONT reads: decompress, write through the helper, read
        # back through the helper, and the plain bytes are unchanged
        tmp = temp_dir(self)
        plain = gzip.decompress(SAMPLE.read_bytes())
        src = tmp / "in.fastq"
        src.write_bytes(plain)
        gz = tmp / "mid.fastq.gz"
        with open_text(gz, "wt") as fh:
            for r in iter_records(src):
                write_record(fh, r)
        back = tmp / "out.fastq"
        with open_text(back, "wt") as fh:
            for r in iter_records(gz):
                write_record(fh, r)
        self.assertEqual(back.read_bytes(), plain)
        self.assertEqual(gzip.decompress(gz.read_bytes()), plain)
        with fastq.gzip_open(gz, "rb") as fh:
            self.assertEqual(fh.read(), plain)

    def test_a_stdlib_file_is_read(self):
        out = temp_dir(self) / "s.fastq.gz"
        out.write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n", 9))
        self.assertEqual([r.seq for r in iter_records(out)], ["ACGT"])

    def test_a_writer_on_a_file_object_makes_one_member(self):
        buf = io.BytesIO()
        with fastq.gzip_open(buf, "wb", compresslevel=1) as gz:
            gz.write(b"@a\nAC\n+\nII\n")
        with fastq.gzip_open(buf, "wb", compresslevel=1) as gz:
            gz.write(b"@b\nGT\n+\nII\n")
        self.assertFalse(buf.closed)        # the caller's file stays open for the next member
        self.assertEqual(gzip.decompress(buf.getvalue()), b"@a\nAC\n+\nII\n@b\nGT\n+\nII\n")

    def test_the_decompressor_comes_from_the_backend(self):
        self.assertIsInstance(fastq.gzip_decompressor(), type(fastq._zlib.decompressobj(31)))
        with mock.patch.object(fastq, "_zlib", zlib):
            self.assertIsInstance(fastq.gzip_decompressor(), type(zlib.decompressobj(31)))

    @requires_isal
    def test_with_isal_the_decompressor_is_isal(self):
        self.assertEqual(type(fastq.gzip_decompressor()).__module__, "isal_zlib")

    def test_a_streaming_decompressor_follows_members(self):
        data = b"@r\nACGT\n+\nIIII\n" * 5000
        gz = gzip.compress(data[:30000]) + gzip.compress(data[30000:])
        d, out, buf = fastq.gzip_decompressor(), b"", gz
        while buf:
            out += d.decompress(buf)
            buf = d.unused_data if d.eof else b""
            if buf:
                d = fastq.gzip_decompressor()
        self.assertEqual(out, data)


class TestCorruptData(unittest.TestCase):
    def test_zlib_errors_catch_what_the_backend_raises(self):
        with self.assertRaises(fastq.ZLIB_ERRORS):
            fastq.gzip_decompressor().decompress(_corrupt(gzip.compress(b"A" * 10000)))
        with self.assertRaises(fastq.ZLIB_ERRORS):
            with fastq.gzip_open(io.BytesIO(_corrupt(gzip.compress(b"A" * 10000))), "rb") as fh:
                fh.read()
        self.assertIn(zlib.error, fastq.ZLIB_ERRORS)

    def test_concat_and_polish_catch_a_corrupt_stream(self):
        from validation_engine.steps import concat, polish
        path = temp_dir(self) / "bad.fastq.gz"
        path.write_bytes(_corrupt(gzip.compress(b"@r\nACGT\n+\nIIII\n" * 2000)))
        with self.assertRaises(concat.READ_ERRORS):
            list(iter_records(path))
        with self.assertRaises(polish._READ_ERRORS):
            list(iter_records(path))

    def _damaged_chunks(self):
        """(name, bytes) for a truncated .gz chunk and one whose second member has broken
        deflate data (ISA-L's own error, not zlib.error): both damaged after 1500 complete
        reads, so salvage has something to keep."""
        data = b"".join(b"@r%d\nACGTACGTAC\n+\nIIIIIIIIII\n" % i for i in range(3000))
        half = len(data) // 2
        gz = gzip.compress(data, 1)
        return [("truncated", gz[: len(gz) // 2]),
                ("corrupt", gzip.compress(data[:half], 1) + _corrupt(gzip.compress(data[half:], 1)))]

    def test_a_damaged_chunk_still_goes_to_salvage(self):
        # trim's salvage (pipeline.py) and concat's both key on READ_ERRORS: whatever the
        # backend raises for a damaged chunk must be in it, or the barcode fails outright
        from validation_engine.steps import concat
        tmp = temp_dir(self)
        for name, body in self._damaged_chunks():
            chunk = tmp / f"{name}.fastq.gz"
            chunk.write_bytes(body)
            with self.assertRaises(concat.READ_ERRORS, msg=name) as caught:
                list(iter_records(chunk))
            self.assertIsInstance(caught.exception,
                                  fastq.ZLIB_ERRORS if name == "corrupt" else EOFError)
            with open_text(tmp / f"{name}.out.fastq", "wt") as out:
                kept, err = concat._salvage_chunk(chunk, out)
            self.assertGreater(kept, 0, name)
            self.assertLess(kept, 3000, name)
            self.assertIsNotNone(err, name)

    def test_a_damaged_chunk_fails_the_byte_level_concat_by_name(self):
        # gz chunks into a plain output are decompressed by concat itself
        from validation_engine.steps import concat
        for name, body in self._damaged_chunks():
            bc = temp_dir(self) / "barcode01"
            bc.mkdir()
            (bc / "a.fastq.gz").write_bytes(gzip.compress(b"@ok\nACGT\n+\nIIII\n"))
            (bc / f"b_{name}.fastq.gz").write_bytes(body)
            with self.assertRaisesRegex(concat.ChunkReadError, f"b_{name}.fastq.gz"):
                concat.concat_barcode(bc, bc.parent / "out.fastq", compress=False)
            res = concat.concat_barcode(bc, bc.parent / "out.fastq", compress=False, salvage=True)
            self.assertEqual([s[0] for s in res.salvaged], [f"b_{name}.fastq.gz"])

    def test_a_corrupt_gzip_reference_is_a_reference_error(self):
        from validation_engine.steps import reorient
        path = temp_dir(self) / "ref.fasta.gz"
        path.write_bytes(_corrupt(gzip.compress(b">ref\n" + b"ACGT" * 5000 + b"\n")))
        with self.assertRaises(reorient.ReferenceError):
            reorient._reference_records(path)


class TestOneHelper(unittest.TestCase):
    """No module outside fastq.py opens gzip or zlib streams itself."""

    BANNED = {("gzip", "open"), ("gzip", "GzipFile"), ("zlib", "decompressobj"),
              ("zlib", "compressobj"), ("zlib", "error"), ("gzip", "compress"),
              ("gzip", "decompress")}

    def test_every_gzip_stream_goes_through_the_helper(self):
        found = []
        for package in ("validation_engine", "plasvalidate"):
            for f in sorted((ROOT / package).rglob("*.py")):
                if f == ROOT / "validation_engine" / "fastq.py":
                    continue
                for node in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
                    if (isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name)
                            and (node.value.id, node.attr) in self.BANNED):
                        found.append(f"{f.relative_to(ROOT)}:{node.lineno} "
                                     f"{node.value.id}.{node.attr}")
                    # self._zlib = zlib, then self._zlib.decompressobj(...)
                    if (isinstance(node, ast.Assign) and isinstance(node.value, ast.Name)
                            and node.value.id in ("gzip", "zlib")):
                        found.append(f"{f.relative_to(ROOT)}:{node.lineno} alias of "
                                     f"{node.value.id}")
        self.assertEqual(found, [])

    def test_the_scan_sees_a_direct_use(self):
        tree = ast.parse("import gzip\nwith gzip.open('x') as fh: pass\n")
        hits = [n for n in ast.walk(tree) if isinstance(n, ast.Attribute)
                and isinstance(n.value, ast.Name) and (n.value.id, n.attr) in self.BANNED]
        self.assertEqual(len(hits), 1)


@unittest.skipUnless(has_module("isal"), "needs isal")
class TestIsalIsDeclared(unittest.TestCase):
    def test_declared_in_pyproject_and_conda(self):
        self.assertRegex((ROOT / "pyproject.toml").read_text(encoding="utf-8"), r'"isal>=')
        self.assertRegex((ROOT / "environment.yml").read_text(encoding="utf-8"),
                         r"(?m)^\s*- python-isal>=")
        self.assertRegex((ROOT / "environment.lock.yml").read_text(encoding="utf-8"),
                         r"(?m)^\s*- python-isal=")
        self.assertIn("python-isal", (ROOT / "THIRD-PARTY-NOTICES.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()

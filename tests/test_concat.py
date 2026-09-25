"""Unit tests for Step 1 — per-barcode FASTQ concatenation (validation_engine.steps.concat).

These tests are fully tool-free: they use only the standard library (gzip, pathlib,
tempfile) plus the module under test. The core seam is ``_append_chunk``, which is
exercised directly with real ``.gz``/``.fastq`` chunk files and an open output handle
to prove all four transcode branches (gz->gz, plain->plain, gz->plain, plain->gz).
The directory-walking helpers (``concat_barcode``, ``find_barcode_dirs``,
``resolve_input_dir``, ``run``) are driven against real directory trees built in a
``TemporaryDirectory``. ``BarcodeProgress`` is avoided by passing ``progress=None`` or a
tiny recording fake, so no bio stack is required.

Run:  python -m unittest tests.test_concat -v
"""

from __future__ import annotations

import gzip
import random
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from validation_engine.steps.concat import (
    BarcodeConcat,
    NoReadsError,
    _append_chunk,
    concat_barcode,
    find_barcode_dirs,
    resolve_input_dir,
    run,
)


def _fastq_bytes(rng: random.Random, n_reads: int, tag: str) -> bytes:
    """Build a deterministic multi-record FASTQ payload as raw bytes."""
    lines: list[str] = []
    for i in range(n_reads):
        length = rng.randint(4, 12)
        seq = "".join(rng.choice("ACGT") for _ in range(length))
        qual = "".join(rng.choice("!#$%&'()*+,-./") for _ in range(length))
        lines.append(f"@{tag}_read{i}")
        lines.append(seq)
        lines.append("+")
        lines.append(qual)
    return ("\n".join(lines) + "\n").encode("ascii")


def _write_plain(path: Path, payload: bytes) -> Path:
    path.write_bytes(payload)
    return path


def _write_gz(path: Path, payload: bytes) -> Path:
    # mtime=0 keeps the compressed bytes deterministic across runs (not asserted on,
    # but avoids incidental nondeterminism in the compressed container).
    path.write_bytes(gzip.compress(payload, mtime=0))
    return path


class FakeProgress:
    """Records the BarcodeProgress calls concat_barcode makes, nothing more."""

    def __init__(self) -> None:
        self.started: tuple[str, int] | None = None
        self.updates: list[int] = []
        self.finished: int = 0

    def start(self, name: str, total: int) -> None:
        self.started = (name, total)

    def update(self, i: int) -> None:
        self.updates.append(i)

    def finish(self) -> None:
        self.finished += 1


class ParallelFakeProgress:
    """Records the parallel-path completion hook run() calls (complete).

    Distinct from the serial BarcodeProgress hooks: run() only touches this when
    processes > 1. The object lives in the parent process (workers get
    progress=None), so recording here is safe and needs no pickling.
    """

    def __init__(self) -> None:
        # (barcode, n_chunks) per completion; seconds is wall-clock and
        # deliberately dropped to keep assertions deterministic.
        self.completions: list[tuple[str, int]] = []

    def complete(self, barcode: str, n_chunks: int, seconds: float) -> None:
        self.completions.append((barcode, n_chunks))


class TestAppendChunk(unittest.TestCase):
    """The four transcode branches of the private core helper _append_chunk."""

    PAYLOAD = b"@r1\nACGT\n+\n!!!!\n"

    def test_gz_to_gz_yields_valid_multimember_stream(self):
        # gz input + out_compressed=True -> raw byte copy; two members concatenate
        # into one valid gzip stream (the `cat a.gz b.gz` trick).
        with TemporaryDirectory() as d:
            tmp = Path(d)
            p1 = _fastq_bytes(random.Random(1), 2, "a")
            p2 = _fastq_bytes(random.Random(2), 3, "b")
            c1 = _write_gz(tmp / "c1.fastq.gz", p1)
            c2 = _write_gz(tmp / "c2.fastq.gz", p2)
            out_path = tmp / "out.gz"
            with open(out_path, "wb") as out:
                _append_chunk(c1, out, True)
                _append_chunk(c2, out, True)
            with gzip.open(out_path, "rb") as fh:
                self.assertEqual(fh.read(), p1 + p2)

    def test_plain_to_plain_is_byte_for_byte_copy(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            payload = _fastq_bytes(random.Random(3), 4, "x")
            chunk = _write_plain(tmp / "c.fastq", payload)
            out_path = tmp / "out.fastq"
            with open(out_path, "wb") as out:
                _append_chunk(chunk, out, False)
            self.assertEqual(out_path.read_bytes(), payload)

    def test_gz_to_plain_decompresses(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            payload = _fastq_bytes(random.Random(4), 3, "g")
            chunk = _write_gz(tmp / "c.fastq.gz", payload)
            out_path = tmp / "out.fastq"
            with open(out_path, "wb") as out:
                _append_chunk(chunk, out, False)
            # Output holds the DECOMPRESSED bytes verbatim (plain read, not gzip).
            self.assertEqual(out_path.read_bytes(), payload)

    def test_plain_to_gz_produces_valid_gzip_member(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            payload = _fastq_bytes(random.Random(5), 3, "p")
            chunk = _write_plain(tmp / "c.fastq", payload)
            out_path = tmp / "out.gz"
            with open(out_path, "wb") as out:
                _append_chunk(chunk, out, True)
            with gzip.open(out_path, "rb") as fh:
                self.assertEqual(fh.read(), payload)


class TestConcatBarcode(unittest.TestCase):
    def test_round_trip_sorted_and_metadata(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            bdir = tmp / "barcode07"
            bdir.mkdir()
            # Create in scrambled order; concat must process in sorted filename order.
            rng = random.Random(11)
            payloads = {
                "part0.fastq.gz": _fastq_bytes(rng, 2, "p0"),
                "part1.fastq.gz": _fastq_bytes(rng, 3, "p1"),
                "part2.fastq.gz": _fastq_bytes(rng, 1, "p2"),
            }
            for name in ("part2.fastq.gz", "part0.fastq.gz", "part1.fastq.gz"):
                _write_gz(bdir / name, payloads[name])

            out_path = tmp / "barcode07.fastq.gz"
            progress = FakeProgress()
            result = concat_barcode(bdir, out_path, compress=True, progress=progress)

            self.assertIsInstance(result, BarcodeConcat)
            self.assertEqual(result.barcode, "barcode07")
            self.assertEqual(result.n_chunks, 3)
            self.assertEqual(result.output, out_path)
            self.assertEqual(result.n_bytes, out_path.stat().st_size)

            expected = payloads["part0.fastq.gz"] + payloads["part1.fastq.gz"] + payloads["part2.fastq.gz"]
            with gzip.open(out_path, "rb") as fh:
                self.assertEqual(fh.read(), expected)

            # Progress hooks fired exactly as concat_barcode drives them.
            self.assertEqual(progress.started, ("barcode07", 3))
            self.assertEqual(progress.updates, [1, 2, 3])
            self.assertEqual(progress.finished, 1)

    def test_ignores_non_fastq_files(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            bdir = tmp / "barcode01"
            bdir.mkdir()
            payload = _fastq_bytes(random.Random(21), 2, "only")
            _write_gz(bdir / "reads.fastq.gz", payload)
            readme = b"this is a stray readme, not a fastq file\n"
            (bdir / "README.txt").write_bytes(readme)

            out_path = tmp / "barcode01.fastq.gz"
            result = concat_barcode(bdir, out_path, compress=True, progress=None)

            self.assertEqual(result.n_chunks, 1)
            with gzip.open(out_path, "rb") as fh:
                decompressed = fh.read()
            self.assertEqual(decompressed, payload)
            self.assertNotIn(b"readme", decompressed)

    def test_a_barcode_dir_with_no_fastq_is_a_clear_error(self):
        # Zero-chunk boundary: a stray non-FASTQ file is not a chunk. A folder with no FASTQ
        # used to give an empty output and later a bare "no assembly produced"; it now says
        # what the folder holds instead, before writing anything or starting progress.
        with TemporaryDirectory() as d:
            tmp = Path(d)
            bdir = tmp / "barcode09"
            bdir.mkdir()
            (bdir / "notes.txt").write_bytes(b"not a fastq file\n")

            out_path = tmp / "barcode09.fastq.gz"
            progress = FakeProgress()
            with self.assertRaisesRegex(NoReadsError, r"1 \.txt file"):
                concat_barcode(bdir, out_path, compress=True, progress=progress)
            self.assertFalse(out_path.exists())
            self.assertIsNone(progress.started)


class TestFindBarcodeDirs(unittest.TestCase):
    def _build(self, tmp: Path) -> None:
        (tmp / "barcode01").mkdir()
        (tmp / "barcode02").mkdir()
        (tmp / "Barcode03").mkdir()  # mixed case still recognised (case-insensitive)
        (tmp / "unclassified").mkdir()
        (tmp / "notes.log").write_text("loose file, not a directory\n")

    def test_default_excludes_unclassified_and_sorts(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            self._build(tmp)
            dirs = find_barcode_dirs(tmp)
            # find_barcode_dirs matches case-insensitively (name.lower().startswith)
            # but sorts by raw Path, which is ASCII: 'B'(66) < 'b'(98). So the
            # case-sensitive ordering (Barcode03 leads) is the module's deliberate,
            # documented "sorted by name" behaviour, not an accidental quirk; this
            # assertion pins that intended contract exactly.
            self.assertEqual([p.name for p in dirs], ["Barcode03", "barcode01", "barcode02"])

    def test_include_unclassified_adds_it(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            self._build(tmp)
            dirs = find_barcode_dirs(tmp, include_unclassified=True)
            self.assertEqual(
                [p.name for p in dirs],
                ["Barcode03", "barcode01", "barcode02", "unclassified"],
            )


class TestResolveInputDir(unittest.TestCase):
    def test_direct_barcode_dirs_returned_unchanged(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            (tmp / "barcode01").mkdir()
            self.assertEqual(resolve_input_dir(tmp), tmp)

    def test_descends_into_fastq_pass(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            fastq_pass = tmp / "fastq_pass"
            fastq_pass.mkdir()
            (fastq_pass / "barcode01").mkdir()
            self.assertEqual(resolve_input_dir(tmp), fastq_pass)

    def test_neither_returns_input_unchanged(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            (tmp / "misc").mkdir()
            (tmp / "run.txt").write_text("no barcodes here\n")
            self.assertEqual(resolve_input_dir(tmp), tmp)


class TestRun(unittest.TestCase):
    def test_no_barcode_dirs_raises(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            input_dir = tmp / "in"
            input_dir.mkdir()
            (input_dir / "stray.txt").write_text("nothing useful\n")
            output_dir = tmp / "out"
            with self.assertRaises(FileNotFoundError):
                run(input_dir, output_dir, progress=None)

    def test_extension_and_content_for_both_compress_modes(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            input_dir = tmp / "in"
            bdir = input_dir / "barcode01"
            bdir.mkdir(parents=True)
            payload = _fastq_bytes(random.Random(31), 3, "run")
            _write_plain(bdir / "reads.fastq", payload)

            # compress=False -> plain .fastq output, byte-identical to the chunk.
            out_plain = tmp / "plain"
            res_plain = run(input_dir, out_plain, compress=False, progress=None)
            self.assertEqual(len(res_plain), 1)
            plain_out = out_plain / "barcode01.fastq"
            self.assertTrue(plain_out.exists())
            self.assertFalse((out_plain / "barcode01.fastq.gz").exists())
            self.assertEqual(plain_out.read_bytes(), payload)
            self.assertEqual(res_plain[0].barcode, "barcode01")
            self.assertEqual(res_plain[0].n_chunks, 1)

            # compress=True with that single plain chunk -> linked as plain .fastq: a link
            # takes no disk, so gzipping it would only cost CPU.
            out_link = tmp / "link"
            res_link = run(input_dir, out_link, compress=True, progress=None)
            self.assertEqual(res_link[0].output, out_link / "barcode01.fastq")
            self.assertFalse((out_link / "barcode01.fastq.gz").exists())
            self.assertEqual((out_link / "barcode01.fastq").read_bytes(), payload)

            # compress=True with several chunks -> .fastq.gz that decompresses to them all.
            payload2 = _fastq_bytes(random.Random(32), 2, "run2")
            _write_plain(bdir / "reads2.fastq", payload2)
            out_gz = tmp / "gz"
            res_gz = run(input_dir, out_gz, compress=True, progress=None)
            self.assertEqual(len(res_gz), 1)
            gz_out = out_gz / "barcode01.fastq.gz"
            self.assertTrue(gz_out.exists())
            self.assertFalse((out_gz / "barcode01.fastq").exists())
            with gzip.open(gz_out, "rb") as fh:
                self.assertEqual(fh.read(), payload + payload2)

    def test_parallel_restores_barcode_order_and_reports_completion(self):
        # Drives the processes>1 branch: mp.Pool/imap_unordered dispatch through
        # _concat_worker, the complete() progress protocol, and the final
        # results.sort(key=lambda r: r.barcode) that restores order. Stays
        # stdlib-only (multiprocessing) and is deterministic after the sort.
        with TemporaryDirectory() as d:
            tmp = Path(d)
            input_dir = tmp / "in"
            rng = random.Random(41)
            chunk_counts = {"barcode01": 1, "barcode02": 2, "barcode03": 3}
            payloads: dict[str, bytes] = {}
            for name, count in chunk_counts.items():
                bdir = input_dir / name
                bdir.mkdir(parents=True)
                parts: list[bytes] = []
                for j in range(count):
                    part = _fastq_bytes(rng, 2, f"{name}_{j}")
                    _write_gz(bdir / f"part{j}.fastq.gz", part)
                    parts.append(part)
                payloads[name] = b"".join(parts)

            out_dir = tmp / "out"
            progress = ParallelFakeProgress()
            results = run(
                input_dir, out_dir, processes=2, compress=True, progress=progress
            )

            # results.sort restores barcode order despite imap_unordered completion.
            self.assertEqual(len(results), 3)
            self.assertEqual(
                [r.barcode for r in results],
                ["barcode01", "barcode02", "barcode03"],
            )

            # Each output decompresses to its own barcode's concatenated payload,
            # proving no cross-barcode mixups through the pool.
            for r in results:
                self.assertEqual(r.output, out_dir / f"{r.barcode}.fastq.gz")
                self.assertEqual(r.n_chunks, chunk_counts[r.barcode])
                with gzip.open(r.output, "rb") as fh:
                    self.assertEqual(fh.read(), payloads[r.barcode])

            # Parallel progress protocol fired: one completion per barcode.
            # Completion ORDER is nondeterministic under imap_unordered, so every
            # assertion below is order-independent.
            self.assertEqual(len(progress.completions), 3)
            reported_chunks = {c[0]: c[1] for c in progress.completions}
            self.assertEqual(
                reported_chunks, {"barcode01": 1, "barcode02": 2, "barcode03": 3}
            )


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestSingleChunkHardlink(unittest.TestCase):
    """A barcode with one chunk already in the wanted container is hardlinked, not copied:
    the usual web upload is a single FASTQ of hundreds of MB."""

    def setUp(self):
        self._tmp = TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        self.bc = self.tmp / "barcode01"
        self.bc.mkdir()

    def _reads(self, name, body=b"@r1\nACGT\n+\nIIII\n"):
        (self.bc / name).write_bytes(body)

    def test_single_plain_chunk_is_linked(self):
        self._reads("reads.fastq")
        out = self.tmp / "barcode01.fastq"
        res = concat_barcode(self.bc, out, compress=False)
        self.assertEqual(res.n_chunks, 1)
        self.assertEqual(out.read_bytes(), (self.bc / "reads.fastq").read_bytes())
        self.assertEqual(out.stat().st_ino, (self.bc / "reads.fastq").stat().st_ino)

    def test_single_gz_chunk_is_linked(self):
        with gzip.open(self.bc / "reads.fastq.gz", "wb") as fh:
            fh.write(b"@r1\nACGT\n+\nIIII\n")
        out = self.tmp / "barcode01.fastq.gz"
        concat_barcode(self.bc, out, compress=True)
        self.assertEqual(out.stat().st_ino, (self.bc / "reads.fastq.gz").stat().st_ino)
        with gzip.open(out, "rb") as fh:
            self.assertEqual(fh.read(), b"@r1\nACGT\n+\nIIII\n")

    def test_unlinking_the_copy_keeps_the_upload(self):
        self._reads("reads.fastq")
        out = self.tmp / "barcode01.fastq"
        concat_barcode(self.bc, out, compress=False)
        out.unlink()                                   # what free_consumed_reads does
        self.assertTrue((self.bc / "reads.fastq").exists())

    def test_container_mismatch_still_converts(self):
        with gzip.open(self.bc / "reads.fastq.gz", "wb") as fh:
            fh.write(b"@r1\nACGT\n+\nIIII\n")
        out = self.tmp / "barcode01.fastq"
        concat_barcode(self.bc, out, compress=False)   # gz in, plain out -> must decompress
        self.assertEqual(out.read_bytes(), b"@r1\nACGT\n+\nIIII\n")
        self.assertNotEqual(out.stat().st_ino, (self.bc / "reads.fastq.gz").stat().st_ino)

    def test_two_chunks_are_concatenated(self):
        self._reads("a.fastq", b"@r1\nAC\n+\nII\n")
        self._reads("b.fastq", b"@r2\nGT\n+\nII\n")
        out = self.tmp / "barcode01.fastq"
        res = concat_barcode(self.bc, out, compress=False)
        self.assertEqual(res.n_chunks, 2)
        self.assertEqual(out.read_bytes(), b"@r1\nAC\n+\nII\n@r2\nGT\n+\nII\n")

    def test_existing_output_is_replaced(self):
        self._reads("reads.fastq")
        out = self.tmp / "barcode01.fastq"
        out.write_bytes(b"stale")
        concat_barcode(self.bc, out, compress=False)
        self.assertEqual(out.read_bytes(), (self.bc / "reads.fastq").read_bytes())



    def test_a_rerun_after_a_new_chunk_leaves_the_raw_chunk_alone(self):
        # the first run links the output to the user's chunk; the second, with two chunks,
        # opened that name for writing and so truncated the raw file through the link
        self._reads("a.fastq", b"@r1\nAC\n+\nII\n")
        out = self.tmp / "barcode01.fastq"
        concat_barcode(self.bc, out, compress=False)
        self._reads("b.fastq", b"@r2\nGT\n+\nII\n")
        concat_barcode(self.bc, out, compress=False)
        self.assertEqual((self.bc / "a.fastq").read_bytes(), b"@r1\nAC\n+\nII\n")
        self.assertEqual(out.read_bytes(), b"@r1\nAC\n+\nII\n@r2\nGT\n+\nII\n")

    def test_a_linked_chunk_that_sorts_last_does_not_grow_forever(self):
        self._reads("b.fastq", b"@r2\nGT\n+\nII\n")
        out = self.tmp / "barcode01.fastq"
        concat_barcode(self.bc, out, compress=False)
        self._reads("a.fastq", b"@r1\nAC\n+\nII\n")
        concat_barcode(self.bc, out, compress=False)
        self.assertEqual((self.bc / "b.fastq").read_bytes(), b"@r2\nGT\n+\nII\n")
        self.assertEqual(out.read_bytes(), b"@r1\nAC\n+\nII\n@r2\nGT\n+\nII\n")

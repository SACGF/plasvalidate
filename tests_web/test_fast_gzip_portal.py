"""The portal's gzip goes through the engine's helper (ISA-L when installed), at its old levels.

Uploads compressed on arrival keep level 1 (fast, off the event loop), and raw reads gzipped
in place after a report keep level 4, which ISA-L maps to its best, 3. The upload check
decompresses with the same backend, and still refuses corrupt data, which ISA-L reports with
its own error rather than zlib.error."""

from __future__ import annotations

import gzip
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from plasvalidate import app as webapp, jobs
from validation_engine import fastq

_READS = b"".join(b"@r%d\nACGTTGCAACGT\n+\nIIIIIIIIIIII\n" % i for i in range(200))


class PortalGzipTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="pv-test-"))
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.seen = []
        real = fastq._level

        def spy(level):
            self.seen.append(level)
            return real(level)

        patcher = mock.patch.object(fastq, "_level", spy)
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_raw_reads_are_gzipped_in_place_at_level_4(self):
        (self.tmp / "a.fastq").write_bytes(_READS)
        jobs._gzip_input_reads(self.tmp)
        self.assertEqual(self.seen, [4])
        self.assertEqual(gzip.decompress((self.tmp / "a.fastq.gz").read_bytes()), _READS)
        self.assertFalse((self.tmp / "a.fastq").exists())

    def test_an_upload_compressed_on_arrival_uses_level_1(self):
        dest = self.tmp / "reads.fastq.gz"
        sink = webapp._UploadSink(dest, compress=True)
        sink._write(_READS[:1000])
        sink._write(_READS[1000:])
        sink._finish()
        self.assertEqual(self.seen, [1])
        self.assertEqual(gzip.decompress(dest.read_bytes()), _READS)

    def test_the_upload_check_uses_the_helper_backend(self):
        chk = webapp._GzipCheck()
        self.assertIsInstance(chk._d, type(fastq.gzip_decompressor()))
        self.assertEqual(chk.feed(gzip.compress(_READS)), _READS[:4])   # enough for a BAM's magic
        chk.finish()

    def test_corrupt_data_from_the_backend_is_refused(self):
        bad = bytearray(gzip.compress(_READS * 20))
        bad[10] = 0xFF
        with self.assertRaises(webapp._UploadRejected):
            webapp._GzipCheck().feed(bytes(bad))


if __name__ == "__main__":
    unittest.main()

"""A resent upload is safe: each attempt writes its own part file and commits it whole.

The upload pages retry a dropped connection (static/dropfiles.js, pvSendFile). On 16 Oct 2026 a
live upload's connection dropped mid-file three files at a time; the server aborted each
attempt. A retry must not be undone by a late abort from the cut-off attempt, and a cut-off or
refused attempt must leave nothing behind that could be read as reads.

Run:  python -m unittest tests_web.test_upload_retry_safe -v
"""

from __future__ import annotations

import tests_web  # noqa: F401  (first: the throwaway test environment before plasvalidate loads)

import shutil
import tempfile
import unittest
from pathlib import Path

from plasvalidate import app as webapp

_READS = b"".join(b"@r%d\nACGTTGCAACGT\n+\nIIIIIIIIIIII\n" % i for i in range(200))


class RetrySafeTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="pv-test-"))
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.dest = self.tmp / "fastq_pass" / "barcode01" / "reads.fastq"

    def leftovers(self):
        return sorted(p.name for p in self.dest.parent.iterdir()) if self.dest.parent.exists() else []

    def test_a_cut_off_attempt_leaves_nothing(self):
        sink = webapp._UploadSink(self.dest, require_first=b"@")
        sink._write(_READS[:500])
        sink.abort()
        self.assertEqual(self.leftovers(), [])

    def test_nothing_appears_at_the_destination_until_the_file_is_complete(self):
        sink = webapp._UploadSink(self.dest, require_first=b"@")
        sink._write(_READS[:500])
        self.assertFalse(self.dest.exists())
        sink._write(_READS[500:])
        sink._finish()
        self.assertEqual(self.dest.read_bytes(), _READS)
        self.assertEqual(self.leftovers(), ["reads.fastq"])

    def test_a_late_abort_from_the_cut_off_attempt_keeps_the_retry(self):
        first = webapp._UploadSink(self.dest, require_first=b"@")
        first._write(_READS[:500])                 # connection drops here
        retry = webapp._UploadSink(self.dest, require_first=b"@")
        retry._write(_READS)
        retry._finish()
        first.abort()                              # the old attempt's cleanup runs late
        self.assertEqual(self.dest.read_bytes(), _READS)
        self.assertEqual(self.leftovers(), ["reads.fastq"])

    def test_a_resend_after_a_lost_reply_replaces_the_file_whole(self):
        for _ in range(2):
            sink = webapp._UploadSink(self.dest, require_first=b"@")
            sink._write(_READS)
            sink._finish()
        self.assertEqual(self.dest.read_bytes(), _READS)
        self.assertEqual(self.leftovers(), ["reads.fastq"])

    def test_a_refused_file_leaves_nothing(self):
        sink = webapp._UploadSink(self.dest, require_first=b"@")
        with self.assertRaises(webapp._UploadRejected):
            sink._write(b">not a fastq\n")
        sink.abort()
        self.assertEqual(self.leftovers(), [])


if __name__ == "__main__":
    unittest.main()

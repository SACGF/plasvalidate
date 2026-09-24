"""Sample-sheet sizes are read the way the engine reads them, and a bad one is reported.

"inf" or "1e400" as an approx_size raised OverflowError out of the sheet reader, which the
upload routes only catch as ValueError, so registering the run was a 500. "3,000" was
silently dropped as no size here while the engine accepts it, so the same sheet meant
different things to the portal and the pipeline."""

from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

from fastapi.testclient import TestClient

from tests_web.harness import PortalTest

from plasvalidate import app as webapp, auth, models, services
from plasvalidate.config import settings


def _sheet(rows: list[tuple[str, str]]) -> Path:
    d = Path(tempfile.mkdtemp())
    p = d / "sheet.csv"
    # spreadsheets quote a cell that contains a comma ("3,000")
    p.write_text("barcode,alias,approx_size\n" + "".join(f'{b},{b}_a,"{s}"\n' for b, s in rows))
    return p


class SheetSizeParsingTest(PortalTest):
    def test_sizes_read_like_the_engine(self):
        rows = services._read_sheet(_sheet([("barcode01", "3,000"), ("barcode02", "3000.0"),
                                            ("barcode03", ""), ("barcode04", "predict"),
                                            ("barcode05", "6361")]))
        self.assertEqual({b: r["approx_size"] for b, r in rows.items()},
                         {"barcode01": 3000, "barcode02": 3000, "barcode03": None,
                          "barcode04": None, "barcode05": 6361})

    def test_a_size_that_is_not_a_whole_number_of_bp_is_reported(self):
        for bad in ("inf", "1e400", "nan", "-5", "30.5", "5kb"):
            with self.assertRaises(ValueError, msg=bad) as ctx:
                services._read_sheet(_sheet([("barcode07", bad)]))
            self.assertIn("barcode07", str(ctx.exception))
            self.assertIn(bad, str(ctx.exception))


class SheetSizeUploadTest(PortalTest):
    def setUp(self):
        super().setUp()
        shutil.rmtree(settings.data_dir / "user", ignore_errors=True)
        self.user = models.User(email="sheet@t.test", password_hash="x")
        self.db.add(self.user)
        self.db.commit()
        webapp.app.dependency_overrides[auth.current_user] = lambda: self.user
        self.addCleanup(webapp.app.dependency_overrides.clear)
        self._patch(webapp, "_storage_full", lambda: False)
        self.client = TestClient(webapp.app, follow_redirects=False)
        self.addCleanup(self.client.close)

    def test_an_infinite_size_is_a_400_with_a_reason_not_a_500(self):
        token = self.client.post("/runs/upload").json()["token"]
        base = settings.user_uploads_dir(self.user.id) / f"session-{token}"
        (base / "fastq_pass" / "barcode01").mkdir(parents=True, exist_ok=True)
        (base / "fastq_pass" / "barcode01" / "r.fastq").write_text("@r\nACGT\n+\nIIII\n")
        (base / "sample_sheet.csv").write_text("barcode,alias,approx_size\nbarcode01,x,1e400\n")
        r = self.client.post(f"/runs/upload/{token}/finalize", data={"name": "x"})
        self.assertEqual(r.status_code, 400)
        self.assertIn("1e400", r.json()["error"])

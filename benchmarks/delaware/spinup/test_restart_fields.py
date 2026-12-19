import struct
import tempfile
import unittest
from pathlib import Path

from restart_fields import DATES, differences, paired_catalogs


def snapshot(folder, date, cell=2, sat=0):
    data = b"".join(struct.pack("<I10f", i, *([0]*7 + [sat if i else 0, 0, 0])) for i in (0, cell))
    (folder / f"fields-{date}-r000000.bin").write_bytes(data)


class RestartFieldsTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.mask = Path(tmp.name) / "mask"
        self.mask.write_bytes(bytes([1, 0, 1]))
        self.base, self.spin, self.restart, self.wet = (
            Path(tmp.name) / name for name in ("base", "spin", "restart", "wet"))
        for folder in (self.base, self.spin, self.restart, self.wet):
            folder.mkdir()
        for date in DATES:
            snapshot(self.base, date)
            snapshot(self.spin if date == DATES[0] else self.restart, date,
                     sat=-0.5 if date == DATES[1] else 0)
            snapshot(self.wet, date, sat=0.25)

    def compare(self):
        return list(differences(self.mask, self.base, spin=self.spin, restart=self.restart,
                                wet=self.wet, shape=(1, 3)))

    def test_stitched_dates(self):
        rows = self.compare()
        self.assertEqual(len(rows), 120)
        self.assertEqual(sum(r["run"] == "spin" for r in rows), 10)
        altered = [r for r in rows if r["max_abs_error"] and r["run"] != "wet"]
        self.assertEqual(len(altered), 1)
        row = altered[0]
        self.assertEqual((row["field"], row["timestamp"], row["max_cell"],
                          row["actual_at_max"]), ("satflow", DATES[1], 2, -0.5))

    def test_incomplete_and_misaligned(self):
        with self.assertRaises(ValueError):
            paired_catalogs(self.base, spin=self.spin)
        with self.assertRaises(ValueError):
            paired_catalogs(self.base, wet=self.base)
        snapshot(self.restart, DATES[0])
        with self.assertRaises(ValueError):
            self.compare()

    def test_wrong_active_cell(self):
        snapshot(self.restart, DATES[1], cell=1)
        with self.assertRaisesRegex(ValueError, "inactive"):
            self.compare()

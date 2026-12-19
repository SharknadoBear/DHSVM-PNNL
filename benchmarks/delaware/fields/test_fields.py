"""Small rank-fragment fixtures independent of the model and its parallel runtime."""

import csv
import json
import struct
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import fields as f

T0 = "2013040100"
T1 = "2013040121"
ACTIVE = [1, 2, 3, 5]


class FieldChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.mask = self.root / "mask.bin"
        self.mask.write_bytes(bytes([0, 1, 1, 1, 0, 1]))
        self.base = self.root / "reference"
        self.case = self.root / "case"
        self.spec = self.root / "manual.json"
        self.manual()
        self.emit(self.base, [ACTIVE])

    def manual(self, atol=0.0, rtol=0.0):
        limits = {field: {"atol": atol, "rtol": rtol} for field in f.FIELDS}
        self.spec.write_text(json.dumps(dict(limits=limits)))

    def emit(self, directory, groups, time=T0, changed=None):
        directory.mkdir(exist_ok=True)
        for rank, cells in enumerate(groups):
            path = directory / f"fields-{time}-r{rank:06d}.bin"
            with path.open("wb") as stream:
                for cell in cells:
                    values = [float(cell + i) for i in range(10)]
                    values[4] = 0.0
                    for field, value in (changed or {}).get(cell, {}).items():
                        values[f.FIELDS.index(field)] = value
                    stream.write(struct.pack("<I10f", cell, *values))
        return path

    def compare(self, output="run", expected=None):
        return f.evaluate(self.mask, self.base, {"tile": self.case}, self.root / output,
                          shape=(2, 3), limit_file=self.spec, expected=expected)

    def test_permutations_and_multiple_snapshots(self):
        self.assertEqual(f.RECORD.itemsize, 44)
        self.emit(self.base, [ACTIVE], time=T1)
        for stamp in [T0, T1]:
            self.emit(self.case, [[5, 2], [1], [3]], time=stamp)
        self.assertTrue(self.compare(expected=[T1, T0]))
        with (self.root / "run/fields.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 20)
        self.assertTrue(all(r["cells"] == "4" and r["failed_cells"] == "0" for r in rows))

    def test_absolute_plus_relative_and_dry_values(self):
        self.manual(atol=.25, rtol=.5)
        self.emit(self.case, [ACTIVE], changed={1: {"moist0": 1.75, "swe": .25}})
        self.assertTrue(self.compare())
        self.emit(self.case, [ACTIVE], changed={1: {"moist0": 1.76, "swe": .26}})
        self.assertFalse(self.compare("failed"))
        outcome = json.loads((self.root / "failed/comparison.json").read_text())
        self.assertEqual(outcome["failed_field_samples"], 2)

    def test_bad_cells(self):
        for groups, label in [([[1, 2, 3]], "missing"), ([[1, 2, 3, 3]], "duplicate"),
                              ([[1, 2, 3, 0]], "inactive"), ([[1, 2, 3, 6]], "outside"),
                              ([[1, 2], [2, 5]], "duplicate")]:
            with self.subTest(groups=groups):
                self.emit(self.case, groups)
                with self.assertRaisesRegex(ValueError, label):
                    self.compare()

    def test_duplicate_across_chunks(self):
        self.emit(self.case, [[1, 2, 3, 1]])
        with patch.object(f, "CHUNK", 2), self.assertRaisesRegex(ValueError, "duplicate"):
            self.compare()

    def test_nonfinite_truncated_and_missing_records(self):
        path = self.emit(self.case, [ACTIVE], changed={1: {"satflow": np.nan}})
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            self.compare()
        path.write_bytes(path.read_bytes()[:-1])
        with self.assertRaisesRegex(ValueError, "Truncated"):
            self.compare()
        self.emit(self.case, [ACTIVE])
        with self.assertRaisesRegex(ValueError, "Expected snapshot"):
            self.compare(expected=[T0, T1])
        self.emit(self.base, [ACTIVE], time=T1)
        with self.assertRaisesRegex(ValueError, "missing or extra"):
            self.compare()

    def test_bad_reference_or_mask(self):
        self.emit(self.case, [ACTIVE])
        self.emit(self.base, [ACTIVE], changed={3: {"moist2": np.inf}})
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            self.compare()
        self.mask.write_bytes(b"\x00" * 6)
        with self.assertRaisesRegex(ValueError, "Mask"):
            self.compare()

    def test_conditions_for_manual_limits(self):
        self.emit(self.case, [ACTIVE])
        self.manual(atol=-1)
        with self.assertRaisesRegex(ValueError, "atol"):
            self.compare()
        self.spec.write_text('{"limits": {}}')
        with self.assertRaisesRegex(ValueError, "ten"):
            self.compare()

    def test_calibration_floor_spread_and_fingerprint(self):
        self.emit(self.case, [[1, 2], [5, 3]], changed={1: {"swe": .125}, 5: {"moist0": 5.5}})
        output = self.root / "calibration"
        self.assertTrue(f.evaluate(self.mask, self.base, {"repeat": self.case}, output,
                                   shape=(2, 3)))
        self.spec = output / "limits.json"
        limits = json.loads(self.spec.read_text())["limits"]
        self.assertEqual(limits["swe"]["atol"], .25)
        self.assertAlmostEqual(limits["moist0"]["rtol"], .2)
        self.assertAlmostEqual(limits["detention"]["rtol"], 8 * np.finfo(np.float32).eps)
        self.assertTrue(self.compare())
        self.emit(self.base, [list(reversed(ACTIVE))])
        self.assertTrue(self.compare("permuted"))
        self.emit(self.base, [ACTIVE], changed={1: {"runoff": 8}})
        with self.assertRaisesRegex(ValueError, "differ from calibration"):
            self.compare("mutated")


if __name__ == "__main__":
    unittest.main()

"""Small completed-run fixtures, independent of MPI, Slurm and NumPy."""
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

from collate_snapshots import collate, parse_dates

DATES = "2013040100,2014033121"
SCRIPT = Path(__file__).with_name("collate_snapshots.py")


class SnapshotTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.run_dir = Path(tmp.name)
        self.output = self.run_dir / "output"
        self.replica = self.run_dir / "replicas/1/output"
        self.output.mkdir()
        self.replica.mkdir(parents=True)
        self.files = {}
        for index, date in enumerate(DATES.split(",")):
            for rank, folder in enumerate((self.output, self.replica)):
                path = folder / f"fields-{date}-r{rank:06d}.bin"
                records = [struct.pack("<I10f", i, *([float(index)] * 10))
                           for i in ([0] if not rank else [1, 2])]
                path.write_bytes(b"".join(records))
                self.files[index, rank] = path
        (self.replica / "Mass.Balance").write_text("leave this file alone")

    def collect(self):
        return collate(self.run_dir, 2, DATES, 3)

    def test_link_and_rerun(self):
        line = self.collect()
        self.assertEqual(line, "DHSVM_SNAPSHOTS_OK dates=2 ranks=2 cells=3 files=4 linked=2")
        for source in self.files.values():
            self.assertTrue(source.samefile(self.output / source.name))
        self.assertFalse((self.output / "Mass.Balance").exists())
        self.assertIn("linked=0", self.collect())

    def test_in_place_inventory_without_replica_tree(self):
        for key, source in self.files.items():
            if key[1]:
                source.rename(self.output / source.name)
        (self.replica / "Mass.Balance").unlink()
        self.replica.rmdir()
        self.replica.parent.rmdir()
        self.replica.parent.parent.rmdir()
        self.assertIn("linked=0", self.collect())

    def test_valid_existing_copy_preserved_and_mismatch_rejected(self):
        source = self.files[1, 1]
        target = self.output / source.name
        payload = source.read_bytes()
        target.write_bytes(b"x" * len(payload))
        with self.assertRaisesRegex(ValueError, "differs"):
            self.collect()
        self.assertEqual(target.read_bytes(), b"x" * len(payload))
        self.assertFalse((self.output / self.files[0, 1].name).exists())
        target.write_bytes(payload)
        self.assertIn("linked=1", self.collect())
        self.assertFalse(target.samefile(source))

    def test_missing_unexpected_and_wrong_rank(self):
        path = self.files[1, 1]
        path.unlink()
        with self.assertRaisesRegex(ValueError, "missing"):
            self.collect()
        self.assertFalse((self.output / self.files[0, 1].name).exists())
        self.assertRaisesRegex(ValueError, "unexpected", collate, self.run_dir, 2, "2013040100", 3)
        (self.replica / self.files[1, 0].name).write_bytes(bytes(44))
        with self.assertRaisesRegex(ValueError, "another rank"):
            self.collect()

    def test_bad_size_empty_and_changed_count(self):
        path = self.files[1, 1]
        for size, message in [(0, "empty"), (87, "truncated"), (132, "changed")]:
            path.write_bytes(bytes(size))
            with self.subTest(size=size), self.assertRaisesRegex(ValueError, message):
                self.collect()
            self.assertFalse((self.output / self.files[0, 1].name).exists())
        path.write_bytes(bytes(88))
        self.assertRaisesRegex(ValueError, "expected 4 cells", collate, self.run_dir, 2, DATES, 4)

    def test_malformed(self):
        for dates in ["", "2013022900", "2013040124", "2013040100,2013040100", "20130401"]:
            self.assertRaises(ValueError, parse_dates, dates)
        (self.replica / "fields-invalid.bin").write_bytes(bytes(88))
        with self.assertRaisesRegex(ValueError, "invalid snapshot"):
            self.collect()

    def test_cli_one_rank(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "output"
            output.mkdir()
            source = self.files[0, 0]
            (output / source.name).write_bytes(source.read_bytes())
            line = subprocess.check_output([sys.executable, "-B", str(SCRIPT), tmp,
                                            "--ranks", "1", "--dates", "2013040100",
                                            "--cells", "1"], text=True)
            self.assertIn("ranks=1 cells=1 files=1 linked=0", line)


if __name__ == "__main__":
    unittest.main()

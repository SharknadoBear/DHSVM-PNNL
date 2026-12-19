"""Test exact round trips and reject incomplete or unsafe archives."""

import contextlib
import io
import json
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import pack as p

DATES = ["2013040100", "2014021512"]


class ArchiveTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.enterContext(contextlib.redirect_stderr(io.StringIO()))
        self.mask = self.root / "mask.bin"
        self.mask.write_bytes(bytes([0, 1, 1, 1, 0, 1]))
        self.archive = self.root / "fields.zip"
        self.runs = {name: self.root / name for name in ("reference", "b1", "p2")}
        for directory in self.runs.values():
            directory.mkdir()
        self.emit("reference", [[1, 2, 3], [5]])
        self.emit("b1", [[2, 5], [], [1, 3]])
        self.emit("p2", [[2, 5], [], [1, 3]], change=True)

    def emit(self, name, groups, change=False):
        for date, when in enumerate(DATES):
            for rank, cells in enumerate(groups):
                path = self.runs[name] / f"fields-{when}-r{rank:06d}.bin"
                with path.open("wb") as out:
                    for cell in cells:
                        # One-ULP changes, subnormals and negative zero.
                        words = [0x3f800000 + cell + date, 1, 0x80000000] + [0] * 7
                        if change and cell == 5:
                            words[0] += 1
                            words[2] = 0
                        out.write(struct.pack("<11I", cell, *words))

    def create(self):
        p.pack(self.mask, self.archive, self.runs, shape=(2, 3), expect=DATES)

    def edit(self, modify):
        changed = self.root / "changed.zip"
        with ZipFile(self.archive) as source, ZipFile(changed, "w") as dest:
            for key in source.namelist():
                data = source.read(key)
                if key == "manifest.json":
                    info = json.loads(data)
                    modify(info)
                    data = json.dumps(info).encode()
                dest.writestr(key, data)
        return changed

    def test_roundtrip(self):
        with patch.object(p.f, "CHUNK", 2), patch.object(p, "BLOCK", 3):
            self.create()
            with ZipFile(self.archive) as z:
                keys = z.namelist()
                self.assertEqual(sum(k.startswith("ids/") for k in keys), 2)
                self.assertEqual(sum(k.startswith("words/") for k in keys), 5)
                self.assertNotIn(str(self.root).encode(), z.read("manifest.json"))
            p.reconstruct(self.archive)
            out = self.root / "full"
            p.reconstruct(self.archive, out)
            self.assertEqual((out / "mask.bin").read_bytes(), self.mask.read_bytes())
            for name, directory in self.runs.items():
                for path in directory.iterdir():
                    self.assertEqual(path.read_bytes(), (out / name / path.name).read_bytes())
            selected = self.root / "one"
            p.reconstruct(self.archive, selected, ["p2"])
            self.assertEqual(sorted(f.name for f in selected.iterdir()), ["mask.bin", "p2"])
            self.assertEqual(len(list((selected / "p2").iterdir())), 6)

    def test_verify_selection_and_hash(self):
        self.create()

        def corrupt(info):
            info["runs"]["p2"][DATES[1]]["sha256"][1] = "0" * 64

        modified = self.edit(corrupt)
        p.reconstruct(modified, selected=["b1"])
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            p.reconstruct(modified)
        with self.assertRaisesRegex(ValueError, "Unknown"):
            p.reconstruct(modified, selected=["other"])

    def test_changed_map_even_with_valid_zip_crc(self):
        self.create()
        modified = self.root / "words.zip"
        with ZipFile(self.archive) as source, ZipFile(modified, "w") as dest:
            for key in source.namelist():
                data = source.read(key)
                if key.startswith("words/"):
                    data = bytes([data[0] ^ 1]) + data[1:]
                dest.writestr(key, data)
        with self.assertRaisesRegex(ValueError, "Incorrect SHA-256"):
            p.reconstruct(modified)

    def test_unsafe_labels_and_overwrites(self):
        for names in (["../out"], ["CON"], ["a/b"], ["a\\b"], ["Run", "run"], [""]):
            with self.assertRaises(ValueError):
                p.labels(names)
        self.create()
        with self.assertRaises(FileExistsError):
            self.create()
        with self.assertRaises(FileExistsError):
            p.reconstruct(self.archive, self.root)
        modified = self.edit(lambda info: info["runs"].update({"../escape": {}}))
        with self.assertRaisesRegex(ValueError, "Unsafe"):
            p.reconstruct(modified, self.root / "unsafe")

    def test_coverage_and_order(self):
        for groups, error in [([[2, 5], [], [1, 2]], "duplicate"),
                              ([[2, 5], [], [1]], "Missing"),
                              ([[2, 5], [], [1, 4]], "inactive"),
                              ([[2, 5], [], [1, 6]], "outside"),
                              ([[2, 5], [], [3, 1]], "increasing")]:
            self.emit("p2", groups)
            with self.subTest(groups=groups), self.assertRaisesRegex(ValueError, error):
                with patch.object(p.f, "CHUNK", 1):
                    p.pack(self.mask, self.root / f"{error}.zip", self.runs, shape=(2, 3))

    def test_missing_date(self):
        for path in self.runs["p2"].glob(f"fields-{DATES[0]}-*"):
            path.unlink()
        with self.assertRaisesRegex(ValueError, "dates"):
            self.create()


if __name__ == "__main__":
    unittest.main()

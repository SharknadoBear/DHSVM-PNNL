"""Exercise the Delaware assembler without downloads or full-sized rasters."""

import hashlib
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

spec = spec_from_file_location("assemble", Path(__file__).resolve().parents[1] / "assemble.py")
assemble = module_from_spec(spec)
spec.loader.exec_module(assemble)


def fixture_deck():
    options = """[OPTIONS]
Plastics = TRUE
Point Source = TRUE
[TIME]
Model Start = 01/01/2013-00
Model End = 12/31/2014-21
[CONSTANTS]
Fresh Snow Albedo = old.map
Rain Threshold = old.map
Snow Threshold = old.map
Albedo Melting Min = old.map
Albedo Accumulation Min = old.map
[METEOROLOGY]
Met File Path = old/
[ROUTING]
Stream Network File = old/net
Stream Class File = old/class
[SOILS]
"""
    profiles = "".join(
        f"Field Capacity {k} = 0.1 0.2 {0.25 + k / 1000}\n"
        f"Porosity {k} = 0.5 0.5 0.5\n" for k in range(1, 39))
    return options + profiles + """[PLASTIC]
legacy = 1
[POINTSOURCE]
legacy = 2
[OUTPUT]
Output Directory = old/
[END]
"""


class Assembly(unittest.TestCase):
    def test_converted_deck(self):
        deck = assemble.adapt(fixture_deck())
        for token in ("PLASTIC", "Plastics", "POINTSOURCE", "Point Source", "legacy", "old/", "old.map"):
            self.assertNotIn(token, deck)
        for line in ("Model Start = 04/01/2012-00", "Model End = 03/31/2013-21",
                     "Rain Threshold = 0.0", "Snow Threshold = 0.0",
                     "Fresh Snow Albedo = 0.85", "Met File Path = ./gridmet/",
                     "State Date 1 = 04/01/2013-00", "[OUTPUT]", "[END]"):
            self.assertEqual(deck.splitlines().count(line), 1)
        with self.assertRaisesRegex(ValueError, "missing settings"):
            assemble.adapt(fixture_deck().replace("Rain Threshold", "Rain Flag"))

    def test_invalid_parameters(self):
        deck = fixture_deck()
        with self.assertRaisesRegex(ValueError, "incomplete"):
            assemble.soil_table(deck.replace("Porosity 38", "Unknown 38"), "Porosity")
        mask = np.array([True])
        with self.assertRaisesRegex(ValueError, "exceeds porosity"):
            assemble.cold_start(None, deck.replace("= 0.5", "= 0.09"), mask, np.array([1]))

    def test_static_payload_and_manifest(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(assemble, "N", 3), patch.object(assemble, "ACTIVE", 2), \
                patch.object(assemble, "archived_deck", return_value=fixture_deck()):
            root = Path(tmp)
            network = root / "terrain/network"
            for p in (network, root / "land", root / "soils", root / "basin/final"):
                p.mkdir(parents=True)
            for name in ("stream.map.dat", "stream.network.dat", "stream.class.dat",
                         "surface.routing.txt", "Channel.State." + assemble.START):
                (network / name).write_bytes(b"fixture\n")
            np.array([5, -9999, 3], "<f4").tofile(network / "dem_filled002.bin")
            np.array([1, 1, 2], "<f4").tofile(root / "soils/soildepth.bin")
            (root / "basin/final/mask.bin").write_bytes(bytes([1, 0, 1]))
            (root / "soils/soilclass.bin").write_bytes(bytes([1, 0, 38]))
            (root / "land/veg.bin").write_bytes(bytes([2, 0, 15]))
            assemble.build(root, "fixture")
            case = root / "packages/fixture"
            self.assertEqual((case / "input/soilclass.bin").read_bytes(), bytes([1, 1, 38]))
            self.assertEqual((case / "input/veg.bin").read_bytes(), bytes([2, 1, 15]))
            self.assertEqual((root / "land/veg.bin").read_bytes(), bytes([2, 0, 15]))
            for name, count in (("Snow", 8), ("Interception", 5), ("Soil", 10)):
                path = case / f"state/{name}.State.{assemble.START}.bin"
                fields = np.fromfile(path, "<f4").reshape(count, 3)
                expected = np.zeros_like(fields)
                if name == "Soil":
                    expected[:4, 0] = [.1, .2, .251, .251]
                    expected[:4, 2] = [.1, .2, .288, .288]
                    expected[4:8, [0, 2]] = 5
                np.testing.assert_array_equal(fields, expected)
            with tarfile.open(case.with_suffix(".tgz")) as tar:
                entries = [f"{hashlib.sha256(tar.extractfile(f).read()).hexdigest()}  {f.name}\n"
                           for f in tar]
            self.assertEqual(len(entries), 14)
            self.assertEqual(case.with_suffix(".sha256").read_bytes(), "".join(entries).encode())
            with self.assertRaises(FileExistsError):
                assemble.build(root, "fixture")
            (root / "land/veg.bin").write_bytes(bytes([2, 0, 16]))
            with self.assertRaisesRegex(ValueError, "invalid active class"):
                assemble.build(root, "invalid")


if __name__ == "__main__":
    unittest.main()

"""Offline tests for the Delaware NLCD crosswalk and grid checks."""

import unittest
from types import SimpleNamespace

import numpy as np
from rasterio.transform import from_origin

from build_veg import LABELS, classify, verify_grid


class LandCover(unittest.TestCase):
    def test_crosswalk(self):
        source = np.array([11, 21, 22, 23, 24, 31, 41, 42, 43, 52, 71, 81, 82, 90, 95],
                          dtype=np.uint8).reshape(3, 5)
        veg = classify(source, np.ones_like(source, dtype=bool))
        self.assertEqual(veg.dtype, np.uint8)
        self.assertEqual(veg.tobytes(), bytes(range(1, 16)))

    def test_reject_unmapped_inside_basin(self):
        for code in [0, 12, 255]:
            with self.assertRaisesRegex(ValueError, "Unmapped"):
                classify(np.array([code], dtype=np.uint8), np.array([True]))

    def test_outside_always_valid(self):
        source = np.array([[0, 43, 255]], dtype=np.uint8)
        self.assertEqual(classify(source, np.array([[False, True, False]])).tolist(), [[1, 9, 1]])

    def test_grid_and_namelist(self):
        grid = SimpleNamespace(shape=(4681, 1931), crs="EPSG:26918",
                               transform=from_origin(380574.07495199, 4702136.29886, 90, 90))
        namelist = """Number of Rows = 4681
Number of Columns = 1931
Grid spacing = 90
Extreme West = 380574.07495199
Extreme North = 4702136.29886
UTM Zone = 18
Outside Basin Value = 0
Number of Vegetation Types = 15
Vegetation Map File = ./input/veg.bin
"""
        namelist += "\n".join(f"Vegetation Description  {i} = {label} # comment"
                              for i, label in enumerate(LABELS, 1))
        verify_grid(namelist, grid)
        for old, new in [("4681", "4680"), ("18\n", "19\n"), ("Water", "Grassland"),
                         ("380574.", "380619."), ("veg.bin", "veg.asc")]:
            with self.assertRaises(ValueError):
                verify_grid(namelist.replace(old, new), grid)


if __name__ == "__main__":
    unittest.main()

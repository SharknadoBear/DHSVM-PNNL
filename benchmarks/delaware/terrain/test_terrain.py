"""Offline tests of grid registration, tile overlap and coastal NoData handling."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import rasterio as rio
from rasterio.transform import from_origin

from build_dem import (NODATA, SOURCE_CRS, TRANSFORM, mosaic, summarize,
                       verify_grid, warp)


class TerrainTest(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        (self.root / "raw").mkdir()

    def test_archived_outer_edges(self):
        path = self.root / "Delaware.INPUT.MP.2012"
        example = """[AREA] # model area
coordinate system = UTM
extreme west = 380574.07495199
extreme north = 4702136.29886
grid spacing = 90
number of rows = 4681
number of columns = 1931
[METEOROLOGY]
UTM Zone = 18
"""
        path.write_text(example)
        verify_grid(path)
        self.assertAlmostEqual((TRANSFORM * (0.5, 0.5))[0], 380619.07495199)
        self.assertAlmostEqual((TRANSFORM * (0.5, 0.5))[1], 4702091.29886)
        path.write_text(example.replace("4702136", "4702091"))
        with self.assertRaises(ValueError):
            verify_grid(path)

    def tile(self, name, west, data):
        # Two core samples per degree and one duplicate border on all sides.
        path = self.root / "raw" / f"USGS_13_{name}.tif"
        with rio.open(path, "w", driver="GTiff", width=4, height=4, dtype="float32",
                      crs=SOURCE_CRS, count=1, nodata=-999999,
                      transform=from_origin(west - 0.5, 41.5, 0.5, 0.5)) as out:
            values = np.pad(np.array(data, dtype="float32"), 1, constant_values=999)
            out.write(values, 1)

    def test_seam_and_missing_data(self):
        self.tile("n41w076", -76, [[0, 2], [-2, 4]])
        self.tile("n41w075", -75, [[6, -999999], [-999999, -999999]])
        tiles = ["n41w076", "n41w075"]
        dem = mosaic(self.root, samples=2, tiles=tiles)
        valid = mosaic(self.root, samples=2, tiles=tiles, coverage=True)
        grid = from_origin(-76, 41, 0.5, 0.5)
        z = warp(dem, (2, 4), grid, SOURCE_CRS)
        w = warp(valid, (2, 4), grid, SOURCE_CRS)
        np.testing.assert_array_equal(z, [[0, 2, 6, NODATA], [-2, 4, NODATA, NODATA]])
        np.testing.assert_array_equal(w, [[1, 1, 1, 0], [1, 1, 0, 0]])
        self.assertEqual(summarize(z, w)["missing"], 3)
        # The one-cell output straddles both tiles and has one missing contributor.
        centered = from_origin(-75.5, 41, 1, 1)
        self.assertAlmostEqual(warp(dem, (1, 1), centered, SOURCE_CRS).item(), 4)
        self.assertAlmostEqual(warp(valid, (1, 1), centered, SOURCE_CRS).item(), 0.75)

    def test_reject_shift(self):
        self.tile("n41w076", -75.75, [[5, 6], [7, 8]])
        with self.assertRaises(ValueError):
            mosaic(self.root, samples=2, tiles=["n41w076"])


if __name__ == "__main__":
    unittest.main()

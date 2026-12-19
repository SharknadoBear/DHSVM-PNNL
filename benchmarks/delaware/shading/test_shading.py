"""Small offline fixtures using the original DHSVM binary utilities."""

import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

from build_shading import compile_tools, month_file, sky_view, stock, verify_sky


class Shading(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.work = Path(directory.name)
        cls.tools = cls.work / "tools"
        compile_tools(cls.tools, os.environ.get("CC", "cc"))

    def test_sky_matches_stock_with_relief(self):
        rng = np.random.default_rng(345)
        z = rng.uniform(-5, 800, size=(75, 83)).astype("float32")
        verify_sky(self.tools, z, 90, 3)
        a = sky_view(self.tools, z, 90, 1)
        np.testing.assert_array_equal(a, sky_view(self.tools, z, 90, 3))
        self.assertLess(a[z > 0].mean(), 1)
        self.assertTrue((a[z <= 0] == 0).all())

    def test_flat_terrain(self):
        z = np.full((8, 9), 5, dtype="float32")
        np.testing.assert_array_equal(sky_view(self.tools, z, 90, 2), np.ones_like(z))
        z.tofile(self.work / "elev.f32")
        solar = (-75.2476, 40.603, -75.0)
        for month, mean in [(1, [0, 0, 14, 22, 22, 14, 0, 0]),
                            (6, [0, 14, 22, 22, 22, 22, 14, 0])]:
            path = month_file(self.tools, self.work, z.shape, 90, solar, month)
            out = np.fromfile(path, dtype="uint8").reshape(8, *z.shape)
            np.testing.assert_array_equal(out, np.broadcast_to(np.array(mean)[:, None, None], out.shape))

    def test_hourly_grouping_and_truncation(self):
        hourly = np.arange(24 * 2 * 3, dtype=np.uint8).reshape((24, 2, 3))
        hourly[0, 0, 0] = 255
        hourly.tofile(self.work / "input.bin")
        with (self.tools / "average.log").open("w") as log:
            stock(self.tools, self.work, "average_shadow_bin", "input.bin", "output.bin",
                  24, 8, 2, 3, log=log)
        observed = np.fromfile(self.work / "output.bin", dtype=np.uint8).reshape((8, 2, 3))
        expected = np.zeros((8, 2, 3), dtype=np.float32)
        for i in range(3):
            expected += hourly[i::3].astype(np.float32) / np.float32(3)
        np.testing.assert_array_equal(observed, expected.astype(np.uint8))


if __name__ == "__main__":
    unittest.main()

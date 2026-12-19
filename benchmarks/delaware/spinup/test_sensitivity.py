"""Small, self-contained DHSVM state fixtures. No model or network access required."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

import sensitivity as s


def make_case(base):
    state, data = base / "state", base / "input"
    state.mkdir(parents=True)
    data.mkdir()
    settings = ["Number of Columns = 3", "Number of Rows = 2", "Grid spacing = 90",
                "Model Start = 04/01/2012-00", "Temperature Lapse Rate = -0.0065",
                "Max Surface Snow Layer Depth = 0.125"]
    for i in range(1, 39):
        settings += [f"Field Capacity {i} = .25 .25 .25", f"Porosity {i} = .5 .5 .5",
                     f"Wilting Point {i} = .1 .1 .1"]
    for i in range(1, 16):
        settings += [f"Root Zone Depths {i} = .1 .2 .3", f"Overstory Present {i} = FALSE",
                     f"Understory Present {i} = {'FALSE' if i == 1 else 'TRUE'}"]
    (base / "spinup.in").write_text("\n".join(settings))
    np.array([1, 0, 1, 1, 1, 0], "u1").tofile(data / "mask.bin")
    np.array([2, 1, 1, 2, 2, 1], "u1").tofile(data / "veg.bin")
    np.ones(6, "u1").tofile(data / "soilclass.bin")
    np.ones(6, "<f4").tofile(data / "soildepth.bin")
    np.array([850, 900, 1050, 500, 900, 0], "<f4").tofile(data / "dem_filled002.bin")
    (data / "stream.class.dat").write_text("1 2 .5 .03 0\n")
    (data / "stream.network.dat").write_text("1 1 .01 100 1 2\n2 2 .01 80 1 0\n")
    (data / "stream.map.dat").write_text("0 0 1 100 .2 2 0\n0 1 2 80 .3 2 0\n")
    files = s.files(state, s.START)
    for name, n in s.BANDS.items():
        bands = np.zeros((n, 6), "<f4")
        if name == "Soil":
            bands[:4, [0, 2, 3, 4]] = .25
            bands[4:8, [0, 2, 3, 4]] = 5
        bands.tofile(files[name])
    files["Channel"].write_text("2 0\n1 0\n")


class WetStart(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name) / "ordinary"
        self.wet = Path(tmp.name) / "sensitivity"
        make_case(self.base)

    def test_copy_and_perturbations(self):
        before = s.hashes(s.files(self.base / "state", s.START))
        report = s.generate(self.base, self.wet)
        self.assertEqual(before, s.hashes(s.files(self.base / "state", s.START)))
        self.assertEqual(report["ordinary_sha256"]["Interception"], report["wet_sha256"]["Interception"])
        new = s.files(self.wet / "state", s.START)
        snow = np.fromfile(new["Snow"], "<f4").reshape(8, -1)
        soil = np.fromfile(new["Soil"], "<f4").reshape(10, -1)
        self.assertEqual(report["snow_cells"], 2)
        np.testing.assert_array_equal(np.flatnonzero(snow[0]), [0, 4])
        np.testing.assert_allclose(snow[2, [0, 4]], .02)
        np.testing.assert_allclose(snow[7], s.ICE_HEAT * snow[2] * snow[6])
        self.assertTrue((snow[6, [0, 4]] < 0).all())
        self.assertFalse(snow[[1, 3, 4, 5]].any())
        np.testing.assert_allclose(soil[:4, [0, 2, 3, 4]], .275)
        self.assertFalse(soil[:, [1, 5]].any())
        self.assertEqual(report["components"]["channel"]["delta_m3"], 9.0)
        # Pixel volumes less 100×2×0.2 and 80×2×0.3 m³ removed for channels.
        volume = sum(report["components"][f"soil{i}"]["delta_m3"] for i in range(4))
        self.assertAlmostEqual(volume, .025 * (4 * s.AREA - 40 - 48), delta=.001)

    def test_endpoint_comparison(self):
        initial = s.generate(self.base, self.wet)
        path = self.wet / "differences.json"
        path.write_text(json.dumps(initial))
        ordinary, wet = self.base / "state", self.wet / "state"
        result = s.compare(self.base, ordinary, wet, s.START, path)
        self.assertEqual(result["saved_water"]["fraction_of_initial_abs_delta"], 1)
        result = s.compare(self.base, ordinary, ordinary, s.START, path)
        self.assertEqual(result["saved_water"]["fraction_of_initial_abs_delta"], 0)
        self.assertIsNone(result["components"]["surface"]["fraction_of_initial_abs_delta"])

    def test_cancellation_and_invalid_values(self):
        report = s.summary(np.array([1, 0]), np.array([0, 1]), 10)
        self.assertEqual(report["delta_m3"], 0)
        self.assertEqual(report["abs_delta_m3"], 20)
        with self.assertRaises(ValueError):
            s.summary(np.array([0.]), np.array([np.nan]))

    def test_guards(self):
        with self.assertRaises(ValueError):
            s.generate(self.base, self.base / "variant")
        self.wet.mkdir()
        with self.assertRaises(ValueError):
            s.generate(self.base, self.wet)
        grid = s.Grid(self.base)
        channel = s.files(self.base / "state", s.START)["Channel"]
        for malformed in ("1 5\n1 2\n", "1 5\n", "2 8\n1 -1\n"):
            channel.write_text(malformed)
            with self.assertRaises(ValueError):
                s.channel_state(channel, grid.network)


if __name__ == "__main__":
    unittest.main()

"""Synthetic training records. No simulation or study-year timings required."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from train import HEADER, period, train

TILES = "TILE 0 0 0 2 2 3\nTILE 1 2 0 4 2 3\n"
LOG = TILES + "04/01/2012-00:00:00\nDHSVM_WALL steps=8 spin=0 seconds=14 excluded=0\n"
DECK = ("Model Start = 04/01/2012-00\nModel End = 04/01/2012-21\n"
        "State Date 1 = 04/01/2013-00\nDecomposition = BALANCED\n"
        "Stream Temperature = FALSE\nGradient = TOPOGRAPHY\n")
CSV = ",".join(HEADER) + "\n1,0,9,10,2,3,5\n0,1,3,50,7,8,9\n"


class TestTrain(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.mask = self.root / "mask.bin"
        self.veg = self.root / "veg.bin"
        self.mask.write_bytes(bytes([1, 1, 1, 1, 1, 0, 1, 0]))
        self.veg.write_bytes(bytes([1, 1, 2, 2, 1, 255, 2, 0]))
        self.pilot = self.root / "pilot"
        self.pilot.mkdir()
        (self.pilot / "run.log").write_text(LOG)
        (self.pilot / "RankTimings.csv").write_text(CSV)

    def fit(self, name="out", pilots=None, **kwargs):
        return train(self.mask, self.veg, self.root / name, pilots or [self.pilot],
                     shape=(2, 4), **kwargs)

    def test_cli_and_manifest(self):
        (self.pilot / "run.in").write_text(DECK)
        output = self.root / "out"
        result = subprocess.check_output(
            [sys.executable, "-B", str(Path(__file__).with_name("train.py")), str(self.mask),
             str(self.veg), str(output), str(self.pilot), "--shape", "2", "4"], text=True)
        manifest = json.loads((output / "manifest.json").read_text())
        cost = (output / "cost.bin").read_bytes()
        self.assertEqual(cost, bytes([75, 75, 125, 125, 75, 0, 125, 0]))
        self.assertEqual(manifest["weights"], {"1": 75, "2": 125})
        self.assertEqual(manifest["class_counts"], {"1": 3, "2": 3})
        self.assertLess(manifest["diagnostics"]["training_rmse_fit"], .01)
        for name, raw in [("mask", self.mask.read_bytes()), ("veg", self.veg.read_bytes()), ("cost", cost)]:
            self.assertEqual(manifest[f"{name}_sha256"], hashlib.sha256(raw).hexdigest())
        self.assertIn(manifest["cost_sha256"], result)
        self.assertRaises(FileExistsError, self.fit)

    def test_pilot_scaling_and_other_phases_do_not_bias_fit(self):
        a = self.fit()
        second = self.root / "second"
        second.mkdir()
        (second / "run.log").write_text(LOG)
        (second / "RankTimings.csv").write_text(CSV.replace(",9,10,", ",900,2000,")
                                                   .replace(",3,50,", ",300,999999,"))
        b = self.fit("pair", [self.pilot, second])
        self.assertEqual(a["weights"], b["weights"])
        self.assertEqual(b["diagnostics"]["observations"], 4)
        with self.assertRaises(ValueError):
            self.fit("duplicate", [self.pilot, self.pilot])

    def test_damping_clipping_and_poorly_identified_classes(self):
        self.assertEqual(self.fit(damping=1)["weights"], {"1": 100, "2": 100})
        self.assertEqual(self.fit("ridge", ridge=1e6)["weights"], {"1": 100, "2": 100})
        (self.pilot / "RankTimings.csv").write_text(CSV.replace(",3,50,", ",0.01,50,"))
        self.assertEqual(self.fit("clipped", damping=0)["weights"]["1"], 50)
        self.veg.write_bytes(bytes([1] * 8))
        self.assertEqual(self.fit("same")["weights"], {"1": 100})

    def test_bad_dates_and_weighted_runs(self):
        self.assertEqual(period(TILES, DECK)["first_date"], "2012-04-01")
        for log, deck in [(TILES, ""), (LOG.replace("2012", "2013"), ""),
                          (LOG, DECK.replace("2012", "2014")), (LOG + "TILE_COST 0 301\n", ""),
                          (LOG, DECK.replace("BALANCED", "STRIPED")),
                          (LOG, DECK.replace("TOPOGRAPHY", "WATERTABLE")),
                          (LOG, DECK.replace("FALSE", "TRUE")),
                          (LOG.replace("04/01", "12/31").replace("steps=8", "steps=9"), "")]:
            with self.subTest(log=log, deck=deck), self.assertRaises(ValueError):
                period(log, deck)

    def test_bad_geometry_rejected_before_writes(self):
        for bad in ["TILE 1 1 0 4 2 4", "TILE 1 3 0 4 2 1", "TILE 1 2 0 4 2 4",
                    "TILE 1 2 0 5 2 3", "TILE 0 2 0 4 2 3", "TILE 2 2 0 4 2 3"]:
            (self.pilot / "run.log").write_text(LOG.replace("TILE 1 2 0 4 2 3", bad))
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.fit()
            self.assertFalse((self.root / "out").exists())

    def test_bad_timings_and_rasters(self):
        for bad in [CSV.replace(",9,10", ",nan,10"), CSV.replace(",9,10", ",0,10"),
                    CSV.replace("\n0,", "\n1,"), CSV.split("\n0,")[0]]:
            (self.pilot / "RankTimings.csv").write_text(bad)
            self.assertRaises(ValueError, self.fit)
        (self.pilot / "RankTimings.csv").write_text(CSV)
        self.veg.write_bytes(bytes(8))
        self.assertRaises(ValueError, self.fit)
        self.mask.write_bytes(bytes([2] * 8))
        self.assertRaises(ValueError, self.fit)
        self.mask.write_bytes(bytes([1]))
        self.assertRaises(ValueError, self.fit)


if __name__ == "__main__":
    unittest.main()

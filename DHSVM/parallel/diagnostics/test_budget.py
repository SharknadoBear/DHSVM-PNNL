"""Test the diagnostic against the pinned PNNL Aggregate.c without MPI or GA."""
import csv
import ctypes
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
PNNL = Path(os.environ.get("DHSVM_REFERENCE", HERE.parents[3] / "PNNL-reference"))
GA_STUB = """
int GA_Nodeid(void);
void GA_Dgop(double *, int, char *);
void GA_Fgop(float *, int, char *);
void GA_Error(char *, int);
"""


class BudgetTest(unittest.TestCase):
    def test_duplicate_rank_and_replicated_network(self):
        src = PNNL.resolve() / "DHSVM/sourcecode"
        if not (src / "ParallelDHSVM.h").exists():
            self.skipTest("Set DHSVM_REFERENCE to the pristine PNNL parallel source tree")
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            agg = src / "Aggregate.c"
            (work / "ga.h").write_text(GA_STUB)
            cc = os.environ.get("CC", "cc")
            flags = [] if Path(cc).stem == "tcc" else ["-std=c11", "-O2"]
            exe = work / ("check.exe" if os.name == "nt" else "check")
            subprocess.run([cc, *flags, "-I.", "-I" + str(src), "-I" + str(HERE),
                            str(HERE / "fixture.c"), str(agg), "-o", str(exe)],
                           cwd=work, check=True)
            subprocess.run([str(exe)], cwd=work, check=True)
            with (work / "Budget.csv").open(newline="") as f:
                a, b = list(csv.DictReader(f))
            with (work / "Outlets.csv").open(newline="") as f:
                outlet_a, outlet_b = list(csv.DictReader(f))

        self.assertEqual(a["timestamp"], "2013-04-01T00:00:00")
        self.assertEqual(b["timestamp"], "2013-04-01T03:00:00")
        self.assertEqual((a["step"], b["step"]), ("1", "2"))
        self.assertEqual(set(outlet_a), {"timestamp", "step", "reach_20", "reach_30"})
        self.assertEqual(float(outlet_a["reach_20"]), 1.25)
        self.assertEqual(float(outlet_b["reach_30"]), .25)
        expected = dict(dt_s=10800, active_cells=2, area_m2=16, soil_m3=6,
                        satflow_m3=-1, surface_m3=3, detention_m3=1, canopy_m3=3,
                        swe_m3=4, land_storage_m3=16, delta_land_m3=1, precip_m3=5,
                        et_m3=1, snow_vapor_m3=-.5, canopy_vapor_m3=.5,
                        land_to_channel_m3=3, lateral_inflow_m3=3, channel_storage_m3=8,
                        delta_channel_m3=1, outlet_m3=2, land_residual_m3=0,
                        channel_residual_m3=0, transfer_residual_m3=0,
                        combined_residual_m3=0, USGS_01474500=1.25,
                        USGS_01463500=ctypes.c_float(1.2345678).value)
        for k, v in expected.items():
            self.assertAlmostEqual(float(a[k]), v, places=13, msg=k)
        self.assertEqual(float(b["land_to_channel_m3"]), 0)
        self.assertEqual(float(b["land_residual_m3"]), 0)
        self.assertEqual(float(b["channel_residual_m3"]), 0)
        self.assertEqual(float(b["transfer_residual_m3"]), .25)
        self.assertEqual(float(b["combined_residual_m3"]), .25)


if __name__ == "__main__":
    unittest.main()

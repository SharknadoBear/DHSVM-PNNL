"""Synthetic annual projections. These are timing arithmetic tests only."""
import tempfile
import unittest
from pathlib import Path

import forecast as f


def pilot(ranks=1, variant="reference", layout="STRIPED", **changes):
    return dict(variant=variant, layout=layout, ranks=ranks, steps=10, init_s=4,
                loop_s=20, excluded_s=5, launch_s=30) | changes


def cell(report, ranks, variant="reference", layout="STRIPED"):
    return next(r for r in report["configurations"] if
                (r["variant"], r["layout"], r["ranks"]) == (variant, layout, ranks))


class Forecast(unittest.TestCase):
    def test_full_matrix_and_minute_reservations(self):
        rows = [pilot(p, v, l) for (v, l), ranks in f.CONFIGS.items() for p in ranks]
        result = f.forecast(rows, 2920, 1.1)
        self.assertEqual((result["runs"], result["estimated_runs"], result["projected_runs"]), (69, 69, 0))
        self.assertEqual(cell(result, 512)["launch_s"], 7305)
        self.assertAlmostEqual(result["launch_node_hours"], 105 * 7305 / 3600)
        self.assertEqual(result["requested_node_seconds"], 105 * 8040)
        self.assertEqual(result["runs_over_48h"], 0)
        self.assertTrue(result["one_core_time_only"]["reference"]["launch_within_48h"])

    def test_nearest_lower_with_distinct_layouts(self):
        rows = [pilot(8), pilot(64, loop_s=6), pilot(2, "mpi", "BALANCED"),
                pilot(256, "mpi", "STRIPED")]
        result = f.forecast(rows)
        self.assertEqual(cell(result, 32)["anchor_ranks"], 8)
        self.assertEqual(cell(result, 32)["launch_s"], 5 + 5840 * 2.5 / 4)
        self.assertEqual(cell(result, 64)["loop_s_per_step"], .6)
        self.assertEqual(cell(result, 512, "mpi", "BALANCED")["anchor_ranks"], 2)
        self.assertEqual(cell(result, 128, "mpi")["anchor_ranks"], 256)
        self.assertEqual(cell(result, 1)["source"], "provisional_from_higher_rank")
        self.assertEqual(cell(result, 1)["fixed_s"], 8 * 4 + 1)
        self.assertEqual(cell(result, 1)["launch_s"], 33 + 5840 * 2.5 * 8)
        self.assertEqual(cell(result, 4)["fixed_s"], 2 * 4 + 1)
        self.assertEqual(cell(result, 8)["fixed_s"], 5)
        self.assertEqual(result["one_core_time_only"]["reference"]["status"], "provisional")
        self.assertIsNone(result["one_core_time_only"]["reference"]["launch_within_48h"])
        self.assertEqual(result["projected_runs"], 57)

    def test_missing_layout_and_overlong_run(self):
        result = f.forecast([pilot(loop_s=500, launch_s=510)], reserve_factor=1)
        self.assertEqual(result["estimated_runs"], 30)
        self.assertIsNone(result["launch_node_hours"])
        self.assertIsNone(result["requested_node_seconds"])
        self.assertTrue(cell(result, 1)["over_48h"])
        self.assertFalse(result["one_core_time_only"]["reference"]["launch_within_48h"])
        self.assertEqual(result["one_core_time_only"]["mpi"]["status"], "unavailable")

    def test_proxy_and_median(self):
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "pilots.csv"
            path.write_text("variant,layout,ranks,steps,init_s,loop_s,launch_s\n"
                            "mpi,BALANCED,1,10,2,30,37\n"
                            "mpi,BALANCED,1,20,2,40,52\n"
                            "mpi,BALANCED,1,10,2,10,17\n")
            row = cell(f.forecast(f.read(path)), 1, "mpi", "BALANCED")
        self.assertTrue(row["diagnostics_proxy"])
        self.assertEqual(row["fixed_s"], 2)
        self.assertEqual(row["launch_s"], 2 + 5840 * 2.5)

    def test_invalid_inputs(self):
        for changes in (dict(steps=2920), dict(ranks=3), dict(loop_s=-2), dict(launch_s=22),
                        dict(layout="MASKED"), dict(excluded_s=-1), dict(init_s=float("nan")),
                        dict(spin_s=1), dict(spin=1), dict(launch_s=float("inf"))):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                f.forecast([pilot(**changes)])
        for args in (([],), ([pilot()], 617), ([pilot()], 2920, .95)):
            with self.assertRaises(ValueError):
                f.forecast(*args)


if __name__ == "__main__":
    unittest.main()

"""Offline restart checks with synthetic 3-hourly stores and fluxes."""

import csv
import json
from pathlib import Path
import tempfile
import unittest

import continuity as c


def fixture(path, role):
    v = c.v
    steps = v.STEPS * (2 if role == "continuous" else 1)
    start = v.START if role == "restart" else v.START - v.STEPS * v.DT
    with path.open("w", newline="") as src:
        writer = csv.DictWriter(src, fieldnames=v.HEADER + list(c.GAUGES.values()))
        writer.writeheader()
        for i in range(steps):
            restart = role == "restart"
            # The restart loads 1,000 land and 41 channel m³. In step one
            # 3 m³ leave the land and the channel releases another 1 m³.
            soil = {"continuous": 1000, "spinup": 1002, "restart": 997}[role]
            dl, dc = (-3, -1) if restart and not i else (0, 0)
            p = 105 if restart and i == 2 else 100
            row = {field: 0 for field in v.HEADER}
            row.update(timestamp=(start + i * v.DT).isoformat(), step=i + 1, dt_s=10800,
                       area_m2=v.AREA, active_cells=v.CELLS,
                       precip_m3=p, et_m3=40, soil_m3=soil, channel_storage_m3=40,
                       satflow_m3=0 if restart else -20, detention_m3=0 if restart else 5,
                       land_storage_m3=soil if restart else soil - 15,
                       delta_land_m3=dl, delta_channel_m3=dc, land_to_channel_m3=p - 40 - dl,
                       lateral_inflow_m3=p - 40 - dl, outlet_m3=p - 40 - dl - dc)
            row.update({name: 1 + i % 8 for name in c.GAUGES.values()})
            writer.writerow(row)


class RestartChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.base = self.root / "base.csv"
        self.run = self.root / "restart.csv"
        fixture(self.base, "continuous")
        fixture(self.run, "restart")

    def test_inferred_jump_and_first_impact(self):
        output = self.root / "report"
        c.compare(self.base, self.run, output)
        info = json.loads((output / "boundary.json").read_bytes())
        self.assertIn("proxy", info["checkpoint_source"])
        self.assertEqual(info["land"]["jump_from_source_m3"], 15)
        self.assertEqual(info["land"]["remainder_after_reset_m3"], 0)
        self.assertEqual(info["channel"]["jump_from_source_m3"], 1)
        self.assertEqual(info["annual_reconciliation_m3"]["closure_error"], 0)
        with (output / "terms.csv").open() as f:
            terms = {r["term"]: r for r in csv.DictReader(f)}
        self.assertEqual(float(terms["satflow"]["first_diff_m3"]), 20)
        self.assertEqual(terms["soil"]["total_diff_m3"], "")
        self.assertEqual(float(terms["outlet"]["first_diff_m3"]), 4)
        self.assertEqual(float(terms["outlet"]["total_diff_m3"]), 9)
        self.assertEqual(float(terms["total_storage"]["end_diff_m3"]), 12)
        self.assertEqual(terms["outlet"]["interval_start_at_max"], "2013-04-01T06:00:00")
        self.assertEqual(float(terms["precip"]["max_abs_diff_m3"]), 5)
        with (output / "gauges.csv").open() as f:
            self.assertEqual([row["passed"] for row in csv.DictReader(f)], ["True"] * 9)

    def test_separate_checkpoint_and_missing_sidecars(self):
        spin = self.root / "spin.csv"
        fixture(spin, "spinup")
        info = c.compare(self.base, self.run, self.root / "report", spin)
        self.assertEqual(info["land"]["jump_from_source_m3"], 13)
        self.assertEqual(info["land"]["remainder_after_reset_m3"], -2)
        self.assertEqual(info["annual_reconciliation_m3"]["initial_storage_diff"], 16)
        with self.assertRaises(FileNotFoundError):
            c.read(self.run, "restart", check_outputs=True)

    def test_reject_wrong_period_and_gap(self):
        with self.assertRaisesRegex(ValueError, "Expected 2013-04-01"):
            c.read(self.base, "restart")
        with self.assertRaisesRegex(ValueError, "Expected 2012-04-01"):
            c.read(self.run, "continuous")
        lines = self.run.read_text().splitlines()
        self.run.write_text("\n".join(lines[:5] + lines[6:]))
        with self.assertRaisesRegex(ValueError, "missing or extra"):
            c.read(self.run, "restart")


if __name__ == "__main__":
    unittest.main()

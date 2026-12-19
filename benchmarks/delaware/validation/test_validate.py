"""Synthetic tests for residual signs, numerical limits and full annual records."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

import validate as v


RECORDS = {key: f"USGS_{key}" for key in v.SITES}


def row(step):
    # P + snow vapor + canopy vapor = ET + outlet with steady total storage.
    result = {field: 0 for field in v.HEADER}
    result.update(timestamp=(v.START + (step - 1) * v.DT).isoformat(), step=step,
                  dt_s=10800, active_cells=v.CELLS, area_m2=v.AREA,
                  precip_m3=10000, et_m3=4000, snow_vapor_m3=-30, canopy_vapor_m3=5,
                  soil_m3=150, satflow_m3=-20, surface_m3=10, detention_m3=5, canopy_m3=5,
                  swe_m3=40, land_storage_m3=190, channel_storage_m3=25,
                  land_to_channel_m3=5975, lateral_inflow_m3=5975, outlet_m3=5975)
    result.update({name: 100 + step % 7 for name in RECORDS.values()})
    return result


def write_budget(path, count, changes=None):
    with path.open("w", newline="") as stream:
        fields = v.HEADER + list(reversed(RECORDS.values()))
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for step in range(1, count + 1):
            data = row(step)
            if changes and step in changes:
                data.update(changes[step])
            writer.writerow(data)


class BudgetChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_annual_evaluation_and_failed_case(self):
        source = self.root / "ref.csv"
        write_budget(source, v.STEPS)
        name = next(iter(RECORDS.values()))
        failed = self.root / "failed.csv"
        write_budget(failed, v.STEPS, {4: {name: 105}})
        result = self.root / "report"
        self.assertFalse(v.validate(source, {"same": source, "offset": failed}, result))
        manifest = json.loads((result / "validation.json").read_text())
        self.assertEqual(manifest["failed_gauges"], [["offset", next(iter(RECORDS))]])
        self.assertFalse(manifest["failed_budgets"])
        with (result / "discharge.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 27)
        self.assertTrue(all(r["steps"] == "2920" for r in rows))

    def test_baseline_only_is_explicit(self):
        path, result = self.root / "ref.csv", self.root / "checks"
        write_budget(path, v.STEPS)
        with self.assertRaises(ValueError):
            v.validate(path, {}, result)
        with self.assertRaises(ValueError):
            v.validate(path, {"extra":path}, result, baseline_only=True)
        self.assertTrue(v.validate(path, {}, result, baseline_only=True))
        report = json.loads((result / "validation.json").read_text())
        self.assertTrue(report["baseline_only"])
        self.assertEqual(list(report["budget_sha256"]), ["reference"])

    def test_missing_extra_and_duplicate(self):
        source = self.root / "short.csv"
        write_budget(source, 3)
        with self.assertRaisesRegex(ValueError, "2920"):
            v.read_budget(source, RECORDS)
        write_budget(source, v.STEPS + 1)
        with self.assertRaisesRegex(ValueError, "extra"):
            v.read_budget(source, RECORDS)
        write_budget(source, 2, {2: {"timestamp": row(1)["timestamp"]}})
        with self.assertRaisesRegex(ValueError, "missing or extra"):
            v.read_budget(source, RECORDS)

    def test_reject_inconsistent_fields(self):
        first, _ = v.validate_row(row(1), None, RECORDS, v.START, 1)
        for key in ["soil_m3", "delta_channel_m3", "delta_land_m3", "active_cells", "area_m2",
                    "dt_s", "land_residual_m3", "transfer_residual_m3", "channel_residual_m3",
                    "combined_residual_m3", "step", "USGS_01463500"]:
            with self.subTest(key=key):
                data = row(2)
                data[key] = float("nan") if key.startswith("USGS") else data[key] + 1
                with self.assertRaises(ValueError):
                    v.validate_row(data, first, RECORDS, v.START + v.DT, 2)

    def test_stock_streamflow_including_first_step(self):
        source, stream = self.root / "Budget.csv", self.root / "Streamflow.Only"
        write_budget(source, 2, {1: {next(iter(RECORDS.values())): 1234567.8}})
        lines = ["DATE " + " ".join(RECORDS.values()),
                 "04.01.2013-00:00:00 1.2346e+06" + " 101" * 8,
                 "04.01.2013-03:00:00" + " 102" * 9]
        stream.write_text("\n".join(lines))
        v.check_streamflow(source, stream, RECORDS)
        for bad in ([lines[0], lines[2]], [lines[0], lines[1].replace("1.2346e+06", "0"), lines[2]],
                    [lines[0], lines[1], lines[1]], lines[:-1]):
            stream.write_text("\n".join(bad))
            with self.assertRaises(ValueError):
                v.check_streamflow(source, stream, RECORDS)

    def test_terminal_outlets(self):
        source, outlets = self.root / "Budget.csv", self.root / "Outlets.csv"
        write_budget(source, 2)
        header = "timestamp,step," + ",".join(f"reach_{i+1}" for i in range(v.OUTLETS))
        lines = [f"{row(i)['timestamp']},{i},5975" + ",0" * (v.OUTLETS - 1) for i in (1, 2)]
        clean = "\n".join([header] + lines)
        outlets.write_text(clean)
        self.assertEqual(len(v.check_outlets(source, outlets)), 378)
        for bad in [clean.replace("5975", "5976"), clean.replace("reach_2,", "reach_1,"),
                    clean.splitlines()[0] + "\n" + lines[0]]:
            outlets.write_text(bad)
            with self.assertRaises(ValueError):
                v.check_outlets(source, outlets)

    def test_continuous_window(self):
        path = self.root / "continuous.csv"
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=v.HEADER + list(RECORDS.values()))
            writer.writeheader()
            for index in range(1, 2 * v.STEPS + 1):
                record = row(index - v.STEPS)
                record["step"] = index
                writer.writerow(record)
        totals, flow, padding = v.read_budget(path, RECORDS)
        self.assertEqual(totals["precip"], 10000 * v.STEPS)
        self.assertEqual(padding, {key: 100 for key in RECORDS})
        self.assertTrue(all(len(q) == v.STEPS and q[0] == 101 for q in flow.values()))

    def test_warmup_and_bridge(self):
        source = self.root / "spinup.csv"
        write_budget(source, 1, {1: {"timestamp": row(0)["timestamp"]}})
        warmup = v.read_budget(source, RECORDS, spinup=True)
        self.assertEqual(warmup, {k: 101 for k in RECORDS})
        bridge = self.root / "precise.Only"
        series = {k: [10800.] * v.STEPS for k in RECORDS}
        v.write_stream(bridge, RECORDS, warmup, series)
        times = [line.split()[0] for line in bridge.read_text().splitlines()]
        self.assertEqual(len(times), v.STEPS + 2)
        self.assertEqual(times[1], "03.31.2013-21:00:00")
        self.assertEqual(times[-1], "03.31.2014-21:00:00")

    def test_signed_balance_and_threshold(self):
        def budget(value):
            return dict(precip=10000, land_residual=value, combined_residual=value,
                        channel_residual=0, transfer_residual=0)
        self.assertTrue(v.budget_check("edge", budget(10), budget(9))["pass"])
        self.assertFalse(v.budget_check("absolute", budget(11), budget(10))["pass"])
        inflated = dict(budget(11), precip=20000)
        self.assertFalse(v.budget_check("reference denominator", inflated, budget(10))["pass"])
        self.assertFalse(v.budget_check("sign", budget(-1), budget(1))["pass"])
        diagnostic = dict(budget(0), land_residual=12, channel_residual=-12)
        self.assertTrue(v.budget_check("components", diagnostic, budget(0))["pass"])

    def test_maximum_drift_before_cancellation(self):
        path = self.root / "drift.csv"
        changes = {i: dict(precip_m3=10000-x, land_residual_m3=x, combined_residual_m3=x)
                   for i, x in enumerate([2, 2, -3, -1], 1)}
        write_budget(path, v.STEPS, changes)
        totals, _, _ = v.read_budget(path, RECORDS)
        report = v.budget_check("test", totals, totals)
        self.assertEqual(report["combined_residual_m3"], 0.)
        self.assertEqual(report["combined_max_abs_step_m3"], 3.)
        self.assertEqual(report["combined_max_abs_drift_m3"], 4.)
        self.assertAlmostEqual(report["combined_max_abs_drift_mm"], 4000 / v.AREA)

    def test_hydrograph_thresholds(self):
        def check(actual, reference):
            return v.flow_check("case", "id", actual, reference)["passed"]
        ref = [1000.] * 10
        self.assertTrue(check([999] + ref[1:], ref))  # exact volume and step limits
        self.assertFalse(check([999] * 10, ref))  # volume failure alone
        self.assertFalse(check([998, 1002] + ref[2:], ref))  # unchanged total
        self.assertFalse(check([5, 15], [15, 5]))  # same peak, shifted hydrograph
        self.assertTrue(check([0], [0]))
        self.assertFalse(check([1], [0]))


if __name__ == "__main__":
    unittest.main()

"""Exercise the full 69-run evidence join with synthetic report files."""
import csv
from itertools import product
import json
from pathlib import Path
import tempfile
import unittest

import verified as q


def put(path, value):
    path.write_text(json.dumps(value))


def sha(value):
    return q.m.sha(value.encode())


def fixture(timing, validation, cal, comparison):
    usgs = validation / "usgs"
    for folder in (usgs, cal, comparison):
        folder.mkdir(parents=True)
    rows = {}
    for name, (variant, layout, p, repeat) in q.RUNS.items():
        rows[name] = dict(variant=variant, layout=layout, ranks=p, repeat=repeat, mode="continuous",
                          group_shim_sha256="",
                          script_verified=1, bulk_files_verified=3, nodes=(p+127)//128, snapshot_files=4*p,
                          active_cells=q.v.CELLS, budget_rows=5840, steps=2920, seconds=100/p,
                          case_sha256=q.m.sha(q.CASE), state_sha256=sha("state"), input_hash=sha("case"),
                          script_sha256=sha(name), binary_sha256=sha(variant), deck_sha256=sha(layout),
                          budget_sha256=sha("b"+name), outlets_sha256=sha("o"+name), streamflow_sha256=sha("s"+name))
        (validation / f"{name}.Streamflow.Only").write_text(name)
    write = q.v.write_table
    write(timing, list(rows.values()))
    hashes = {k: {n: r[k] for n, r in rows.items()} for k in ("budget_sha256", "outlets_sha256", "streamflow_sha256")}
    put(validation / "validation.json", dict(
        passed=True, baseline_only=False, failed_budgets=[], failed_gauges=[], steps=2920,
        interval_start="2013-04-01T00:00:00", interval_end_exclusive="2014-04-01T00:00:00",
        model_utc_offset_hours=-5, records=q.RECORDS, thresholds_as_fractions=q.v.GATES,
        spinup_steps_in_input=dict.fromkeys(rows, 2920), spinup_sha256=None, **hashes))
    put(usgs / "comparison.json", dict(
        records=q.RECORDS, model_utc_offset_hours=-5, observation_zone="America/New_York",
        timestamp_label="start", timestep_hours=3, exclude_estimated=False, observations_sha256=sha("obs"),
        model_sha256={n: sha(n) for n in rows}))
    write(validation / "budgets.csv", [{"run": n, "pass": True, "combined_signed_pct": 0,
                                         "combined_change_pct": 0} for n in rows])
    stations = [dict(run=n, site_no=k) for n, k in product(rows, q.RECORDS)]
    write(validation / "discharge.csv", [dict(r, steps=2920, passed=True, signed_volume_pct=0,
                                              max_error_pct_of_peak=0) for r in stations])
    write(usgs / "scores.csv", [dict(r, days=365, observed_mean_m3s=1, simulated_mean_m3s=1, bias_m3s=0,
                                     pbias_pct=0, rmse_m3s=1, pearson_r=.5, nse=-1, kge_2009=.3) for r in stations])
    for folder in (cal, comparison):
        ranks = {n: r["ranks"] for n, r in rows.items() if folder == comparison or r["variant"] == "reference"}
        values = {n: {d: sha(n+d) for d in q.DATES} for n in ranks}
        meta = dict(shape=list(q.f.SHAPE), mask_sha256=q.MASK, active_cells=q.v.CELLS,
                    timestamps=q.DATES, rank_counts=ranks, reference_sha256=values.pop("reference"))
        samples = [dict(run=n, timestamp=d, field=k, cells=q.v.CELLS, failed_cells=None if folder == cal else 0,
                        first_failure=None, rmse=0, max_abs_error=0, ref_rms=1., near_abs=0., far_rel=0.)
                   for n, d, k in product(values, q.DATES, q.f.FIELDS)]
        write(folder / "fields.csv", samples)
        if folder == cal:
            put(cal / "limits.json", dict(meta, schema=q.f.SCHEMA, safety=2., precision_multiplier=8.,
                repeat_sha256=values, limits=q.f.proposed_limits(samples, 2., 8.)))
        else:
            put(comparison / "comparison.json", dict(meta, passed=True, failed_field_samples=0,
                limits_sha256=q.v.sha256(cal / "limits.json"), candidate_sha256=values))


class Verified(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.paths = [Path(temp.name) / n for n in ("measured.csv", "validation", "calibration", "comparison")]
        fixture(*cls.paths)

    def test_scaling_compatible(self):
        rows = q.verified(*self.paths)
        self.assertEqual(len(rows), 69)
        path = self.paths[0].with_name("runs.csv")
        with path.open("w", newline="") as stream:
            csv.writer(stream).writerows([q.s.COLUMNS, *rows])
        times, builds, identity = q.s.evidence(path, q.s.TARGETS)
        self.assertEqual(len(times), 69)
        self.assertEqual(builds, {"mpi": sha("mpi"), "reference": sha("reference")})
        self.assertEqual(identity, sha("case"))

    def reject(self, path, modified):
        original = path.read_bytes()
        try:
            path.write_text(modified)
            with self.assertRaises(ValueError):
                q.verified(*self.paths)
        finally:
            path.write_bytes(original)

    def test_tables(self):
        timing, validation, cal, compare = self.paths
        for path, column, bad in ((timing, "script_verified", "0"), (timing, "binary_sha256", sha("wrong")),
                                  (timing, "bulk_files_verified", "2"), (timing, "steps", "984"),
                                  (validation / "usgs/scores.csv", "days", "364"),
                                  (validation / "budgets.csv", "pass", "False"),
                                  (validation / "discharge.csv", "max_error_pct_of_peak", "1"),
                                  (cal / "fields.csv", "near_abs", "4"),
                                  (compare / "fields.csv", "failed_cells", "1")):
            with self.subTest(column=column):
                head, first, *tail = path.read_text().splitlines()
                fields = first.split(",")
                fields[head.split(",").index(column)] = bad
                self.reject(path, "\n".join([head, ",".join(fields), *tail]))
        for path in (timing, compare / "fields.csv"):
            self.reject(path, "\n".join(path.read_text().splitlines()[:-1]))

    def test_group_shim_repeat_policy(self):
        path = self.paths[0].with_name("shimmed.csv")
        rows = q.timings(self.paths[0])
        digest = sha("group")

        def check(changes):
            q.v.write_table(path, [row | dict(group_shim_sha256=changes.get(name, ""))
                                   for name, row in rows.items()])
            return q.timings(path)

        one = dict.fromkeys(("reference", "p1r2", "p1r3"), digest)
        two = dict.fromkeys(("p2r1", "p2r2", "p2r3"), digest)
        for valid in (one, two, one | two):
            self.assertEqual(len(check(valid)), 69)
        for invalid in ({"p2r1": digest}, two | {"b2r2": digest}, two | {"p4r1": digest},
                        two | {"p2r3": "invalid"}, one | dict.fromkeys(two, sha("different"))):
            with self.assertRaisesRegex(ValueError, "group shim"):
                check(invalid)

    def test_provenance(self):
        _, validation, cal, compare = self.paths
        self.reject(validation / "reference.Streamflow.Only", "wrong")
        self.reject(cal / "limits.json", (cal / "limits.json").read_text() + " ")
        for path, key, value in ((validation / "validation.json", "failed_gauges", [["b2r1", "01463500"]]),
                                 (validation / "validation.json", "outlets_sha256", {}),
                                 (compare / "comparison.json", "rank_counts", {}),
                                 (compare / "comparison.json", "failed_field_samples", 1)):
            self.reject(path, json.dumps(q.report(path) | {key: value}))
        path = compare / "comparison.json"
        data = q.report(path)
        data["candidate_sha256"]["p1r2"][q.DATES[0]] = sha("switched")
        self.reject(path, json.dumps(data))


if __name__ == "__main__":
    unittest.main()

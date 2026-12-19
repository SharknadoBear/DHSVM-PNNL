"""Offline checks for USGS daily observations and DHSVM step volumes."""

import json
import tempfile
import unittest
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from unittest.mock import patch

import compare
import fetch

SITE = "01463500"
REQUEST = dict(sites={SITE: "Delaware"}, start="2013-04-01", end="2013-04-03",
               parameter_code="00060", statistic_id="00003")
STEP = timedelta(hours=3)


def series():
    return {
        "sourceInfo": {"siteCode": [{"agencyCode": "USGS", "value": SITE}]},
        "variable": {"variableCode": [{"value": "00060"}],
                     "unit": {"unitCode": "ft3/s"}, "noDataValue": -999999,
                     "options": {"option": [{"name": "Statistic", "optionCode": "00003"}]}},
        "values": [{"value": [
            {"dateTime": "2013-04-01T00:00:00", "qualifiers": ["A"], "value": "1"},
            {"dateTime": "2013-04-02T00:00:00", "qualifiers": ["A", "e"], "value": "2"},
            {"dateTime": "2013-04-03T00:00:00", "qualifiers": ["P"], "value": "3"},
        ]}],
    }


class Observations(unittest.TestCase):
    def test_conversion_and_flags(self):
        key, rows = fetch.parse_series(series(), REQUEST)
        self.assertEqual(SITE, key)
        self.assertAlmostEqual(rows[0]["discharge_m3s"], 0.3048**3)
        self.assertEqual([r["use"] for r in rows], [1, 1, 0])
        self.assertEqual(fetch.summarize(rows)["estimated"], 1)
        self.assertEqual(fetch.summarize(rows)["excluded_dates"], ["2013-04-03"])

    def test_missing_values_are_never_zero(self):
        source = series()
        source["values"][0]["value"].pop(0)
        source["values"][0]["value"][0]["value"] = "-999999"
        _, rows = fetch.parse_series(source, REQUEST)
        self.assertEqual([r["discharge_m3s"] for r in rows[:2]], ["", ""])
        self.assertFalse(any(r["use"] for r in rows))

    def test_reject_bad_source_identity(self):
        for field, wrong in (("unit", {"unitCode": "m3/s"}), ("options", {"option": []}),
                             ("variableCode", [{"value": "00065"}])):
            data = series()
            data["variable"][field] = wrong
            with self.assertRaises(ValueError):
                fetch.parse_series(data, REQUEST)

    def test_reject_duplicate_day(self):
        data = series()
        data["values"].append(data["values"][0])
        with self.assertRaises(ValueError):
            fetch.parse_series(data, REQUEST)

    def test_reject_modified_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "raw").mkdir()
            (root / "raw/daily.json").write_text("changed")
            sources = {"daily.json": {"url": fetch.urls(REQUEST)["daily.json"], "sha256": "abc"}}
            (root / "source_manifest.json").write_text(json.dumps(
                {"request": REQUEST, "sources": sources}))
            with self.assertRaisesRegex(ValueError, "checksum"):
                fetch.get_sources(root, REQUEST, True)


class Simulation(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / "Streamflow.Only"
        self.mapping = {SITE: "Trenton"}

    def make_stream(self, start, rates):
        labels = [start - STEP] + [start + i * STEP for i in range(len(rates))]
        rows = ["DATE dummy Trenton", labels[0].strftime("%m.%d.%Y-%H:%M:%S")]
        rows.extend(f"{t:%m.%d.%Y-%H:%M:%S} 0 {q * 10800}" for t, q in zip(labels[1:], rates))
        self.path.write_text("\n".join(rows), encoding="ascii")

    def test_dst_and_step_volume(self):
        for day, expected in [(date(2013, 11, 3), 25), (date(2014, 3, 9), 23)]:
            edges = compare.boundaries(day, day)
            self.assertEqual((edges[1] - edges[0]).total_seconds(), expected * 3600)
            local = edges[0].astimezone(timezone(timedelta(hours=-5)))
            self.make_stream(local, [2] * 9)
            result = compare.daily_means(self.path, self.mapping, edges, -5, STEP, "start")
            self.assertEqual(result[SITE], [2])

    def test_split_midnight_and_end_labels(self):
        # Local midnight at 04 UTC. Two hours of the first and one of the last step count.
        day = date(2013, 4, 1)
        for label, hour in [("start", 3), ("end", 6)]:
            self.make_stream(datetime(2013, 4, 1, hour), [3] + [0] * 7 + [6])
            result = compare.daily_means(self.path, self.mapping, compare.boundaries(day, day),
                                         0, STEP, label)
            self.assertEqual(result[SITE], [.5])

    def test_bad_model_coverage(self):
        day = date(2013, 4, 1)
        edges = compare.boundaries(day, day)
        for rates in ([1] * 7, [float("nan")] * 8, [-1] * 8):
            self.make_stream(datetime(2013, 4, 1, 4), rates)
            with self.assertRaises(ValueError):
                compare.daily_means(self.path, self.mapping, edges, 0, STEP, "start")
        self.make_stream(datetime(2013, 4, 1, 4), [1] * 8)
        self.path.write_text(self.path.read_text().replace("-07:", "-04:"))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            compare.daily_means(self.path, self.mapping, edges, 0, STEP, "start")

    def test_ambiguous_mapping(self):
        self.path.write_text("site_no,record_name\n01463500,A\n01474500,A\n")
        with self.assertRaises(ValueError):
            compare.read_mapping(self.path, [SITE, "01474500"])

    def test_scores(self):
        scores = compare.scores([1, 2, 3], [2, 4, 6])
        self.assertAlmostEqual(scores["kge_2009"], 1 - 2**.5)
        self.assertEqual(scores["pearson_r"], 1)
        self.assertEqual(scores["nse"], -6)
        self.assertEqual(scores["pbias_pct"], 100)
        self.assertAlmostEqual(scores["rmse_m3s"], (14 / 3)**.5)
        self.assertIsNone(compare.scores([1, 1], [2, 2])["nse"])

    def test_paired_runs_with_common_mask(self):
        request = self.root / "request.json"
        request.write_text(json.dumps(REQUEST))
        crosswalk = self.root / "map.csv"
        crosswalk.write_text("site_no,record_name\n01463500,Trenton\n")
        (self.root / "daily").mkdir()
        name = f"daily/{SITE}.csv"
        source = series()
        source["values"][0]["value"][2]["qualifiers"] = ["A"]
        _, obs = fetch.parse_series(source, REQUEST)
        fetch.write_table(self.root / name, obs)
        (self.root / "source_manifest.json").write_text(json.dumps(
            {"request": REQUEST, "outputs_sha256": {name: fetch.sha256(self.root / name)}}))
        self.make_stream(datetime(2013, 4, 1, 4), [v["discharge_m3s"] for v in obs for _ in range(8)])
        output = self.root / "scores"
        with patch.object(compare, "REQUEST", request):
            compare.compare(self.root, crosswalk, {"base": self.path, "tile": self.path},
                            output, 0, 3, "start", True)
        scores = compare.read_csv(output / "scores.csv")
        self.assertEqual([s["days"] for s in scores], ["2", "2"])
        self.assertAlmostEqual(float(scores[0]["kge_2009"]), 1)
        self.assertEqual([r["date"] for r in compare.read_csv(output / "matched_daily.csv")],
                         ["2013-04-01", "2013-04-03"] * 2)


if __name__ == "__main__":
    unittest.main()

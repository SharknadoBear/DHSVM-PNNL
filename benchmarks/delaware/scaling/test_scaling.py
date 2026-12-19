"""Synthetic timing evidence only. No model runs or measured timings."""
import csv
import io
import json
import sys
import unittest
from contextlib import redirect_stdout
from decimal import Decimal
from unittest.mock import Mock, patch

import scaling as s


def source(columns, rows):
    stream = io.StringIO()
    writer = csv.writer(stream)
    writer.writerow(columns)
    writer.writerows(rows)
    stream.seek(0)
    path = Mock()
    path.open.return_value = stream
    return path


def fixture(omitted=()):
    rows = {}
    work = {s.BASE: 2000, s.MPI: 1600, s.CONTROL: 1900, s.MASKED: 2000}
    for v, layout, p, i in s.matrix(omitted):
        secs = 1000 if p == 1 else work[v, layout] / p
        rows[v, layout, p, i] = [v, layout, p, i, 2920, secs, "true", v + "-rev", "a"*64]
    return rows


def report(rows, omissions=None):
    # File order must never drive repeat pairing.
    return s.analyze(source(s.COLUMNS, reversed(list(rows.values()))), omissions or {})


class TestScaling(unittest.TestCase):
    def test_cli_unsupported_matrix_and_json(self):
        meta = s.Path(__file__).with_name("unsupported-masked.csv")
        output = io.StringIO()
        with patch.object(sys, "argv", ["scaling", "matrix", "--unsupported", str(meta)]), \
                redirect_stdout(output):
            self.assertEqual(s.main(), 0)
        rows = list(csv.DictReader(io.StringIO(output.getvalue())))
        self.assertEqual(len(rows), 69)
        self.assertTrue(all(not row["valid"] and row["layout"] != "MASKED" for row in rows))
        runs = source(s.COLUMNS, fixture().values())
        output = io.StringIO()
        with patch.object(sys, "argv", ["scaling", "analyze", "runs.csv"]), \
                patch.object(s.Path, "open", runs.open), redirect_stdout(output):
            self.assertEqual(s.main(), 0)
        self.assertEqual(json.loads(output.getvalue())["valid_runs"], 78)

    def test_complete_matrix_exact_threshold_and_tie(self):
        rows = fixture()
        self.assertEqual(len(rows), 78)
        self.assertEqual({k[2] for k in rows}, set(2**n for n in range(10)))
        for p in (128, 256, 512):
            self.assertEqual(sum(k[2] == p for k in rows), 12)
        result = report(rows)
        self.assertEqual((result["status"], result["wins"]), ("PASS", 3))
        for item in result["comparisons"]:
            self.assertEqual(item["reference_layout"], "STRIPED")
            self.assertEqual(item["median_time_reduction"], Decimal("0.20"))
            self.assertEqual(item["efficiency_gain"], Decimal("0.125"))
        for group in result["groups"]:
            if group["ranks"] == 1:
                self.assertEqual(group["efficiency"], 1)
            if group["layout"] == "BALANCED" and group["ranks"] == 128:
                self.assertEqual(group["speedup"], 80)

    def test_faster_masked_layout_and_one_regression_veto(self):
        rows = fixture()
        for i in s.REPEATS:
            rows[(*s.MASKED, 256, i)][5] = 1500 / 256
        result = report(rows)
        target = result["comparisons"][1]
        self.assertEqual((target["reference_layout"], target["result"]), ("MASKED", "REGRESSION"))
        self.assertEqual((result["status"], result["wins"]), ("FAIL", 2))

    def test_faster_one_rank_can_reverse_efficiency(self):
        rows = fixture()
        for i in s.REPEATS:
            rows[(*s.MPI, 1, i)][5] = 700
        target = report(rows)["comparisons"][0]
        self.assertEqual(target["time_direction"], "improved")
        self.assertEqual(target["efficiency_direction"], "regressed")
        self.assertEqual(target["result"], "REGRESSION")

    def test_increased_efficiency_alone_does_not_win(self):
        rows = fixture()
        for i in s.REPEATS:
            rows[(*s.MPI, 1, i)][5] = 1300
            for p in s.TARGETS:
                rows[(*s.MPI, p, i)][5] = 1601 / p
        self.assertEqual(report(rows)["status"], "FAIL")
        self.assertEqual(report(rows)["comparisons"][0]["result"], "BELOW_TARGET")

    def test_mixed_repeats_do_not_count_as_a_win_or_regression(self):
        rows = fixture()
        rows[(*s.MPI, 128, 1)][5] = 2100 / 128
        result = report(rows)
        self.assertEqual(result["comparisons"][0]["result"], "INCONCLUSIVE")
        self.assertEqual((result["status"], result["wins"]), ("PASS", 2))
        rows[(*s.MPI, 256, 1)][5] = 2100 / 256
        self.assertEqual(report(rows)["status"], "FAIL")

    def test_efficiency_direction_uses_matched_one_rank(self):
        rows = fixture()
        rows[(*s.MPI, 1, 2)][5] = 600
        result = report(rows)
        self.assertEqual(result["wins"], 0)
        item = result["comparisons"][0]
        self.assertGreater(item["efficiency_gain"], 0)
        self.assertLess(item["paired_efficiency_gain"][1], 0)
        self.assertEqual(item["efficiency_direction"], "inconclusive")

    def test_overlap_does_not_override_paired_repeats(self):
        rows = fixture()
        for i in s.REPEATS:
            rows[(*s.MPI, 128, i)][5] *= i
            rows[(*s.BASE, 128, i)][5] *= i
            rows[(*s.MASKED, 128, i)][5] *= i
        result = report(rows)
        item = result["comparisons"][0]
        self.assertFalse(item["time_ranges_favor_candidate"])
        self.assertFalse(item["efficiency_bounds_favor_candidate"])
        self.assertEqual(item["result"], "WIN")
        group = next(g for g in result["groups"] if g["ranks"] == 128 and g["layout"] == "BALANCED")
        self.assertEqual(group["mad_seconds"], Decimal("12.5"))
        self.assertEqual(group["relative_range"], 1)

    def test_only_explicit_preflight_exclusions(self):
        metadata = [(*s.MASKED, p, "UNSUPPORTED", "empty partitions") for p in s.TARGETS]
        omissions = s.exclusions(source(s.META, metadata))
        rows = fixture(omissions)
        self.assertEqual(report(rows, omissions)["valid_runs"], 69)
        with self.assertRaisesRegex(ValueError, "missing"):
            report(rows)
        with self.assertRaisesRegex(ValueError, "excluded"):
            report(fixture(), omissions)
        for case in [(*s.MPI, 128, "UNSUPPORTED", "reason"),
                     (*s.MASKED, 128, "UNSUPPORTED", ""),
                     (*s.MASKED, 64, "UNSUPPORTED", "empty"),
                     (*s.MASKED, 128, "invalid", "failed")]:
            with self.assertRaises(ValueError):
                s.exclusions(source(s.META, [case]))
        with self.assertRaises(ValueError):
            s.exclusions(source(s.META, metadata * 2))

    def test_incomplete_and_inconsistent_evidence(self):
        for field, bad in [("valid", "false"), ("steps", 5840), ("repeat", 4),
                           ("seconds", "NaN"), ("seconds", "Infinity"), ("seconds", 0),
                           ("seconds", "bad"), ("revision", ""), ("revision", "other"),
                           ("input_hash", ""), ("input_hash", "b"*64)]:
            rows = fixture()
            rows[(*s.CONTROL, 512, 3)][s.COLUMNS.index(field)] = bad
            with self.subTest(field=field, bad=bad), self.assertRaises(ValueError):
                report(rows)
        rows = fixture()
        rows["duplicate"] = rows[(*s.MPI, 128, 1)]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            report(rows)


if __name__ == "__main__":
    unittest.main()

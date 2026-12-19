"""Generate a complete synthetic evidence pair outside the repository."""

import csv
from decimal import Decimal
from pathlib import Path
import tempfile
import unittest

import plot_stages as plot
from test_verified import fixture, q


def evidence(root):
    measured, runs = root / "measured.csv", root / "runs.csv"
    paths = measured, root / "validation", root / "calibration", root / "comparison"
    fixture(*paths)
    rows = q.timings(measured)
    for name, row in rows.items():
        variant, layout, p, repeat = q.RUNS[name]
        scale = {q.s.BASE: 1., q.s.MPI: .71, q.s.CONTROL: .88}[variant, layout]
        seconds = (151000 / p + 166) * scale * {1: 1.05, 2: .96, 3: 1.}[repeat]
        row["seconds"] = seconds
        for stage, part in zip(q.m.PHASES, (.02, .24, .06, .22, .39, .03)):
            mean = part * seconds * (1. if repeat == 3 else .8)
            for stat, factor in (("min", .7), ("mean", 1), ("max", 1.4)):
                row[f"{stage}_{stat}_s"] = mean * (factor if p > 1 else 1.)
    q.v.write_table(measured, list(reversed(rows.values())))
    with runs.open("w", newline="") as out:
        csv.writer(out).writerows([q.s.COLUMNS, *q.verified(*paths)])
    return measured, runs


class Stages(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.measured, self.runs = evidence(Path(tmp.name))

    def test_actual_repeat_and_render(self):
        rows = plot.select(self.measured, self.runs)
        self.assertEqual([(r.ranks, r.label, r.repeat) for r in rows],
                         [(p, label, 3) for p in q.s.TARGETS for label in plot.CASES.values()])
        self.assertAlmostEqual(rows[0].means[1], rows[0].seconds * .24)
        out = self.measured.with_suffix(".pdf")
        self.assertEqual(plot.main(list(map(str, (self.measured, self.runs, out)))), 0)
        self.assertTrue(out.read_bytes().startswith(b"%PDF"))

    def test_tied_median_uses_first_matching_repeat(self):
        for path in (self.measured, self.runs):
            with path.open(newline="") as src:
                rows = list(csv.DictReader(src))
            group = {r["repeat"]: r for r in rows if r["ranks"] == "128" and r["variant"] == "reference"}
            group["1"]["seconds"] = group["3"]["seconds"]
            q.v.write_table(path, rows)
        sample = plot.select(self.measured, self.runs)[0]
        self.assertEqual(sample.repeat, 1)
        self.assertAlmostEqual(sample.means[1], sample.seconds * 1.05 * .8 * .24)

    def test_mismatched_or_incomplete_evidence(self):
        # Exercise checks on all 69 slots, including an undisplayed one-rank run.
        for path, key, value in ((self.measured, "seconds", None),
                                 (self.measured, "step_init_mean_s", "nan"),
                                 (self.measured, "surface_max_s", "-1"),
                                 (self.measured, "script_verified", "0"),
                                 (self.runs, "valid", "false")):
            with self.subTest(field=key):
                with path.open(newline="") as src:
                    rows = list(csv.DictReader(src))
                row = next(r for r in rows if r["ranks"] == "1")
                row[key] = value if value is not None else Decimal(row[key]) + Decimal("1e-15")
                bad = path.with_name("bad.csv")
                q.v.write_table(bad, rows)
                args = (bad, self.runs) if path == self.measured else (self.measured, bad)
                with self.assertRaises(ValueError):
                    plot.select(*args)
        for path in (self.measured, self.runs):
            data = path.read_bytes()
            path.write_bytes(b"\n".join(data.splitlines()[:-1]))
            with self.assertRaises(ValueError):
                plot.select(self.measured, self.runs)
            path.write_bytes(data)

    def test_join_and_excessive_stage_means(self):
        rows = list(q.timings(self.measured).values())
        for field in ("input_hash", "binary_sha256"):
            with self.subTest(field=field):
                q.v.write_table(self.measured, [row | {field: "0"*64}
                                  if field == "input_hash" or row["variant"] == "mpi" else row
                                  for row in rows])
                with self.assertRaisesRegex(ValueError, "identity mismatch"):
                    plot.select(self.measured, self.runs)
        for stat in ("min", "mean", "max"):
            rows[0][f"vertical_{stat}_s"] = rows[0]["seconds"]
        q.v.write_table(self.measured, rows)
        with self.assertRaisesRegex(ValueError, "exceed loop"):
            plot.select(self.measured, self.runs)


if __name__ == "__main__":
    unittest.main()

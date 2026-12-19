"""Synthetic cost receipts with the real rank count, run order and calendar."""
import csv
import json
from pathlib import Path
import tempfile
import unittest

import cost_summary as c


def make_budget(path, perturbed):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow([*c.v.HEADER, *c.GAUGES.values()])
        for k in range(1712):
            # One m³ each of precipitation and terminal flow except in spin-up.
            volume = int(k >= 728)
            gauges = [10800] * 9
            if perturbed:
                gauges[-1] += 108000 if k == 727 else 5400 if k == 728 else 0
            writer.writerow([(c.START + k * c.v.DT).isoformat(), k + 1, 10800,
                             4116905, 33346930500, volume, *([0] * 15), volume,
                             -volume, volume, 0, 0, *gauges])


def make_receipt(folder):
    sha = "a" * 64
    manifest = dict(cost_sha256=sha, phase="vertical", shape=[4681, 1931],
                    active_cells=4116905, diagnostics=dict(sum_integer_cost=411690500),
                    pilots=[dict(first_date="2012-04-01", last_date="2012-06-30",
                                 steps=728, ranks=512)])
    log = [f"DHSVM_COST cells=4116905 pilots=1 sha256={sha}", json.dumps(manifest)]
    for spec in c.ORDER:
        run = folder / spec
        (run / "output").mkdir(parents=True)
        layout = "STRIPED" if spec.startswith("strips") else "BALANCED"
        (run / "run.in").write_text(f"Model Start = 04/01/2012-00\nModel End = 10/31/2012-21\n"
                                    f"Decomposition = {layout}\nNumber of Model States = 0\nTime Step = 3\n")
        make_budget(run / "output/Budget.csv", spec.startswith("weighted"))
        with (run / "results.sha256").open("w") as stream:
            for name in c.FILES:
                checksum = c.v.sha256(run / name) if (run / name).exists() else "f" * 64
                print(checksum, name, sep="  ", file=stream)
        with (run / "tiles.log").open("w") as stream:
            if layout == "BALANCED":
                for rank in range(512):
                    active = 8040 + int(rank < 425)
                    print("TILE", rank, 0, 0, 100, 100, active, file=stream)
                    if spec.startswith("weighted"):
                        print("TILE_COST", rank, active * 100, file=stream)
        with (run / "RankTimings.csv").open("w") as stream:
            print("rank,step_init,vertical,subsurface,channel,surface,output", file=stream)
            for rank in range(512):
                print(rank, 1, 1 + 2 * (rank % 2), 1, 1, 1, 1, sep=",", file=stream)
        log += [f"Testing {spec} {layout}", "/private/job-name", "DHSVM_LAUNCH seconds=32.1",
                "DHSVM_WEIGHTS " + " ".join(f"{k}={v}" for k, v in c.WEIGHTS.items()),
                "DHSVM_INIT seconds=4", "DHSVM_WALL steps=984 spin=9 seconds=13 excluded=1"]
        for phase in c.PHASES:
            mean, peak = (2, 3) if phase == "vertical" else (1, 1)
            log.append(f"DHSVM_PHASE {phase} min=1 mean={mean} max={peak}")
        log.append("END OF MODEL RUN")
        for phase in ("subsurface", "surface"):
            log.append(f"DHSVM_COMM type={phase} ranks=512 calls=1712 offrank_messages=1712 "
                       "offrank_floats=3424 offrank_bytes=13696 cross_drains=0 self_drains=0 "
                       "wait_min_s=0.1 wait_mean_s=0.2 wait_max_s=0.3")
        log.append("PILOT COMPLETE")
    return "\n".join(log) + "\n"


class CostSummary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.path = Path(temp.name) / "cost-id"
        cls.logfile = cls.path.with_suffix(".log")
        cls.log = make_receipt(cls.path)
        cls.logfile.write_text(cls.log)

    def test_complete_runs_and_heldout_only(self):
        rows = c.extract(self.path)
        self.assertEqual(len(rows), 6)
        self.assertNotIn("/private", str(rows))
        self.assertEqual(rows[0]["max_abs_step_m3s"], 0)
        self.assertEqual(rows[0]["precip_m3"], 984)
        self.assertEqual(rows[1]["max_abs_step_m3s"], .5)
        self.assertEqual(rows[1]["max_step_pct_of_peak"], 50)
        self.assertAlmostEqual(rows[1]["max_abs_volume_pct"], 50 / 984)
        self.assertEqual(rows[1]["tile_costs_seen"], 512)
        self.assertEqual(rows[1]["vertical_max_over_mean"], 1.5)
        self.assertEqual(rows[2]["layout"], "STRIPED")
        self.assertEqual(rows[3]["comm_steps"], 1712)
        self.assertEqual(rows[3]["subsurface_bytes"], 13696)
        self.assertEqual(rows[4]["surface_wait_max_s"], .3)

    def test_invalid_log(self):
        self.addCleanup(self.logfile.write_text, self.log)
        for before, after in [("2012-06-30", "2012-07-01"), ("ordinary-1", "ordinary-2"),
                              ("BALANCED", "STRIPED"), ("PILOT COMPLETE", ""),
                              ("consistent=1", "consistent=0"), ("steps=984", "steps=1712"),
                              ("spin=9", "spin=0"), ("seconds=13", "seconds=nan"),
                              ("mean=2 max=3", "mean=2 max=4"), ("calls=1712", "calls=984"),
                              ("ranks=512", "ranks=256"), ("bytes=13696", "bytes=4")]:
            with self.subTest(before=before), self.assertRaises(ValueError):
                self.logfile.write_text(self.log.replace(before, after, 1))
                c.extract(self.path)

    def replace(self, path, text):
        if path.exists():
            self.addCleanup(path.write_bytes, path.read_bytes())
        else:
            self.addCleanup(path.unlink)
        path.write_text(text)

    def test_hashes_and_optional_files(self):
        run = self.path / "ordinary-1"
        for name in reversed(c.FILES):
            with self.subTest(name=name):
                self.replace(run / name, "changed")
                with self.assertRaisesRegex(ValueError, name):
                    c.inventory(run, "BALANCED")

    def test_interleaved_tile_lines(self):
        run = self.path / "weighted-1"
        path = run / "tiles.log"
        self.replace(path, path.read_text().replace("TILE_COST 0", "TILE_COST [warning]"))
        self.assertEqual(c.tile_counts(run, "weighted", 411690500), (512, 511))
        with self.assertRaises(ValueError):
            c.tile_counts(run, "ordinary", 411690500)
        with self.assertRaises(ValueError):
            c.tile_counts(self.path / "ordinary-1", "weighted", 411690500)

    def test_missing_rank_and_misaligned_budget(self):
        run = self.path / "ordinary-1"
        path = run / "RankTimings.csv"
        self.replace(path, path.read_text().replace("511,1,3", "510,1,3"))
        with self.assertRaisesRegex(ValueError, "rank"):
            c.extract(self.path)
        path = run / "output/Budget.csv"
        self.replace(path, path.read_text().replace("2012-07-01T00", "2012-07-01T03"))
        with self.assertRaises(ValueError):
            c.hydrology(run)


if __name__ == "__main__":
    unittest.main()

"""Check stream-cache timing evidence without needing Perlmutter or model files."""
from pathlib import Path
import tempfile
import unittest

import stream_summary as s
from test_cost_summary import make_budget


class StreamSummary(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "streams-1"
        self.log = self.path.with_suffix(".log")
        raw = s.INVENTORY.read_bytes().replace(b"\r\n", b"\n")
        states = "".join(line + "\n" for line in raw.decode().splitlines() if "  state/" in line)
        tail = "/model/DHSVM/sourcecode/DHSVM"
        lines = ["all.sha256: OK", "/private/base" + tail + ": OK"]
        for spec in s.ORDER:
            trial, _ = spec.split("-")
            run = self.path / spec
            (run / "output").mkdir(parents=True)
            deck = run / "run.in"
            deck.write_text("Model Start = 04/01/2012-00\nModel End = 10/31/2012-21\n"
                            "Time Step = 3\nDecomposition = BALANCED\nNumber of Model States = 0\n")
            if spec == "base-1":
                budget = run / "output/Budget.csv"
                make_budget(budget, False)
                sha = [s.cost.v.sha256(deck), s.cost.v.sha256(budget), "1"*64, "2"*64]
            (run / "results.sha256").write_text("".join(
                f"{h}  {n}\n" for h, n in zip(sha, s.cost.FILES)))
            manifest = (f"{trial[0]*64}  /private/{trial}{tail}\n"
                        f"{s.sha(raw)}  /private/all.sha256\n{states}")
            (run / "manifest.txt").write_text(manifest)
            (run / "RankTimings.csv").write_text("rank," + ",".join(s.cost.PHASES) +
                                                 "\n0,1,1,1,1,1,1\n1,1,1,1,1,1,1\n")
            lines += [f"Testing {spec} BALANCED 2", manifest.rstrip(), "libmpi_x => /private/mpi",
                      "DHSVM_LAUNCH seconds=31", "DHSVM_INIT seconds=4",
                      "global NumCells = 4116905, local Maximum = 2058453, local Minimum = 2058452",
                      "DHSVM_WEIGHTS " + " ".join(f"{k}={v}" for k, v in s.cost.WEIGHTS.items()),
                      "DHSVM_WALL steps=984 spin=9 seconds=14 excluded=1"]
            lines.extend(f"DHSVM_PHASE {k} min=1 mean=1 max=1" for k in s.cost.PHASES)
            lines.append("END OF MODEL RUN")
            lines.extend(f"DHSVM_COMM type={k} ranks=2 calls=1712 offrank_messages=1712 "
                         "offrank_floats=1712 offrank_bytes=6848 cross_drains=0 self_drains=0"
                         for k in ("subsurface", "surface"))
            lines += ["BUDGET 1712 0 984 984", "PILOT COMPLETE"]
        self.log.write_text("\n".join([*lines, "MATCHED ALL FOUR RUNS"]) + "\n")

    def test_order_and_privacy(self):
        rows = s.summarize([self.path.parent])
        self.assertEqual([r["trial"] for r in rows], ["base", "cached", "cached", "base"])
        self.assertEqual(rows[0]["channel_mean_s"], 1)
        self.assertNotIn("private", str(rows))
        original = self.log.read_text()
        for a, b in [("Testing base-1", "Testing base-2"), ("steps=984", "steps=1712"),
                     ("seconds=31", "seconds=nan"), ("mean=1", "mean=2"), ("consistent=1", "consistent=0")]:
            self.log.write_text(original.replace(a, b, 1))
            with self.subTest(change=a), self.assertRaises(ValueError):
                s.extract(self.path)

    def test_changed_output_receipt(self):
        path = self.path / "cached-2/results.sha256"
        path.write_text(path.read_text().replace("2"*64, "3"*64))
        with self.assertRaisesRegex(ValueError, "different ranks, MPI library, results or activity"):
            s.extract(self.path)

    def test_fusion_checks_all_products(self):
        folder = self.path.with_name("fuse-1")
        self.path.rename(folder)
        replacement = self.log.read_text().replace("cached", "fused")
        self.log.unlink()
        folder.with_suffix(".log").write_text(replacement)
        for spec, updated in zip(s.ORDER, s.FUSED):
            run = folder / spec
            if spec != updated:
                run = run.rename(folder / updated)
            (run / "manifest.txt").write_text((run / "manifest.txt").read_text().replace("cached", "fused"))
            text = "".join("f"*64 + "  " + name + "\n" for name in s.TOTALS)
            (run / "totals.sha256").write_text(text)
        self.assertEqual(s.extract(folder)[1]["aggregated_sha256"], "f"*64)
        (folder / "fused-2/totals.sha256").write_text(text.replace("ff", "fe", 1))
        with self.assertRaisesRegex(ValueError, "different ranks, MPI library, results or activity"):
            s.extract(folder)


if __name__ == "__main__":
    unittest.main()

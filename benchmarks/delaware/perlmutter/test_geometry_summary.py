"""Synthetic checks of the two-layout 512-rank development trial."""
from pathlib import Path
import re
import tempfile
import unittest

import geometry_summary as g
from test_cost_summary import make_receipt


class GeometrySummary(unittest.TestCase):
    def test_same_program_and_opposite_launch_orders(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "geometry"
            _, *blocks = re.split(r"(?m)^Testing ", make_receipt(root))
            data = g.INVENTORY.read_bytes().replace(b"\r\n", b"\n")
            binary = "/work/model/DHSVM/sourcecode/DHSVM"
            manifest = (f"{'a'*64}  {binary}\n{g.sha(data)}  /work/all.sha256\n" +
                        "".join(line + "\n" for line in data.decode().splitlines() if "  state/" in line))
            log = ["all.sha256: OK", binary + ": OK"]
            for index in [2, 0, 5, 3]:
                header, text = blocks[index].split("\n", 1)
                key, layout = header.split()
                spec = key.replace("ordinary", "tiles")
                run = root / spec
                if key != spec:
                    (root / key).rename(run)
                (run / "manifest.txt").write_text(manifest)
                counts = "9314, local Minimum = 6759" if layout == "STRIPED" else "8184, local Minimum = 7904"
                log.extend([f"Testing {spec} {layout} 512", manifest.rstrip(), "libmpi_gnu => /work/mpi",
                            "global NumCells = 4116905, local Maximum = " + counts,
                            "BUDGET 1712 0 984 984", text.rstrip()])
            path = root.with_suffix(".log")
            text = "\n".join([*log, "GEOMETRY COMPLETE"]) + "\n"
            path.write_text(text)
            rows = g.extract(root)
            self.assertEqual([r["layout"] for r in rows], ["STRIPED", "BALANCED", "BALANCED", "STRIPED"])
            self.assertEqual(rows[-1]["max_abs_volume_pct"], 0)
            self.assertNotIn("/work", str(rows))
            for left, right in (("strips-1", "tiles-2"), ("9314", "9313"),
                                ("libmpi_gnu => /work/mpi", "libmpi_gnu => /work/other")):
                path.write_text(text.replace(left, right, 1))
                with self.subTest(left=left), self.assertRaises(ValueError):
                    g.extract(root)


if __name__ == "__main__":
    unittest.main()

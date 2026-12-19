import hashlib
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import ownership


HEADER = "Proc NX NY OffsetX OffsetY Xorig Yorig NumCells\n"
GLOBAL = "global 2 8 0 0 380574.07 4702136.30 16\n"
SINGLE = (HEADER + "0 2 8 0 0 380574.07 4702136.30 16\n" + GLOBAL +
          "0: local NumCells = 16\n"
          "global NumCells = 16, local Maximum = 16, local Minimum = 16\n")
STRIPED = ("1: local NumCells = 10\n"
           "0: local NumCells = 6\n"
           "global NumCells = 16, local Maximum = 10, local Minimum = 6\n"
           "1    2 5 0 3 380574.07 4701866.30 10\n" + HEADER + GLOBAL +
           "     0    2 3 0 0 380574.07 4702136.30 6\n")
BALANCED = ("TILE 1 1 0 2 8 8\n"
            "0: local NumCells = 8\n"
            "1: local NumCells = 8\n"
            "global NumCells = 16, local Maximum = 8, local Minimum = 8\n"
            "TILE 0 0 0 1 8 8\n" + HEADER +
            "0 1 8 0 0 380574.07 4702136.30 8\n"
            "1 1 8 1 0 380664.07 4702136.30 8\n" + GLOBAL)


class Ownership(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        root = Path(stack.enter_context(tempfile.TemporaryDirectory()))
        self.mask = root / "mask.bin"
        self.mask.write_bytes(bytes([1]) * 16)
        stack.enter_context(patch.multiple(
            ownership.screen, DELAWARE=(8, 2),
            MASK_SHA256=hashlib.sha256(self.mask.read_bytes()).hexdigest()))
        self.csv = root / "layouts.csv"
        self.csv.write_text("ranks,rank,x0,y0,x1,y1,active\n"
                            "1,0,0,0,2,8,16\n2,1,1,0,2,8,8\n2,0,0,0,1,8,8\n")

    def check(self, *cases):
        runs = []
        for i, (layout, ranks, log) in enumerate(cases):
            path = self.csv.with_name(f"{i}.log")
            path.write_text(log)
            runs.append((layout, ranks, path))
        return ownership.check_runs(self.mask, runs, self.csv)

    def test_reordered_rows_and_repeats(self):
        runs = self.check(("STRIPED", "2", STRIPED), ("BALANCED", 2, BALANCED),
                          ("STRIPED", 2, STRIPED))
        self.assertEqual([r["min_active"] for r in runs], [6, 8, 6])
        self.assertEqual([r["active_cells"] for r in runs], [16] * 3)

    def test_single_has_no_split_or_tile_lines(self):
        for layout in ("STRIPED", "BALANCED"):
            self.assertEqual(self.check((layout, 1, SINGLE))[0]["max_active"], 16)
            with self.assertRaises(ValueError):
                self.check((layout, 1, SINGLE + "TILE 0 0 0 2 8 16\n"))

    def test_reject_ambiguous_or_wrong_evidence(self):
        for log in (STRIPED, BALANCED * 2, BALANCED + GLOBAL, BALANCED + HEADER,
                    BALANCED + "TILE_COST 0 12\n", BALANCED + "0: local NumCells = 8\n",
                    BALANCED.replace("TILE 0 0 0 1 8 8\n", ""),
                    BALANCED.replace("1 1 8 1 0", "0 1 8 1 0"),
                    BALANCED.replace("1 1 8 1 0", "1 1 8 0 0"),
                    BALANCED.replace("380664.07", "380664.00"),
                    BALANCED.replace("4702136.30 8", "4702136.30 9"),
                    BALANCED.replace("Maximum = 8", "Maximum = 9")):
            with self.subTest(log=log), self.assertRaisesRegex(ValueError, "run 2"):
                self.check(("STRIPED", 2, STRIPED), ("BALANCED", 2, log))

    def test_recount_and_frozen_mask(self):
        self.csv.write_text(self.csv.read_text().replace("2,8,8", "2,8,9"))
        with self.assertRaisesRegex(ValueError, "reports 9"):
            self.check(("BALANCED", 2, BALANCED))
        self.mask.write_bytes(b"bad")
        with self.assertRaisesRegex(ValueError, "frozen"):
            self.check(("STRIPED", 2, STRIPED))


if __name__ == "__main__":
    unittest.main()

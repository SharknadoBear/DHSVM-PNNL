import unittest

import numpy as np

from screen import balanced, check_transport, find_splits, ga_shape, grid, integral, screen
from group_pressure import counts


class TestScreen(unittest.TestCase):
    def test_impervious_drain_pressure(self):
        mask = np.ones((8, 3), dtype=bool)
        veg = np.tile([1, 2, 6], (8, 1))
        veg[0] = [3, 4, 5]
        # Eight uniform rows give a PNNL split before row 3 (zero-based).
        channels = np.array([[1, 0], [1, 7]])
        np.testing.assert_array_equal(counts(mask, veg, channels, 2), [4, 4])
        mask[0, 2] = False
        np.testing.assert_array_equal(counts(mask, veg, channels, 1), [7])
        with self.assertRaises(ValueError):
            counts(mask, veg, np.array([[0, -1]]), 1)

    def test_transport_checks_rank_bounds_and_counts(self):
        mask = np.ones((8, 8), dtype=bool)
        log = "\n".join(f"SCREEN_TILE mode={mode} ranks=2 rank={r} "
                        f"x0={x} y0=0 nx={width} ny=8 active={width*8}"
                        for mode in ("MASKED", "STRIPED")
                        for r, x, width in [(0, 0, 3), (1, 3, 5)])
        check_transport(mask, 2, log)
        for bad in (log.split("\n", 1)[1], log.replace("x0=3", "x0=4"),
                    log.replace("active=24", "active=25"), log + "\n" + log):
            with self.assertRaises(ValueError):
                check_transport(mask, 2, bad)

    def test_ga_shape(self):
        # Regular GA backing store in two Chiwawa BALANCED pilot logs.
        self.assertEqual(ga_shape(300, 425, 4), (4, 1))
        self.assertEqual(ga_shape(300, 425, 8), (4, 2))
        # Equal remainders alternate X first, then Y.
        self.assertEqual(ga_shape(128, 128, 8), (4, 2))
        for n, shape in [(128, (8, 16)), (256, (8, 32)), (512, (8, 64))]:
            self.assertEqual(ga_shape(1931, 4681, n), shape)
        with self.assertRaises(ValueError):
            ga_shape(300, 425, 6)

    def test_inclusive_scan_strict_comparison_and_minus_one(self):
        np.testing.assert_array_equal(find_splits([1] * 8, 4), [0, 1, 3, 5, 8])
        # A threshold crossing only at the final index is ignored in C.
        with self.assertRaisesRegex(ValueError, "missing"):
            find_splits([0, 0, 0, 1], 2)
        with self.assertRaisesRegex(ValueError, "non-increasing"):
            find_splits([0, 1, 0, 0], 2)

    def test_zero_active_rectangles_despite_nonempty_marginals(self):
        a = integral(np.eye(8, dtype=bool))
        xs, ys, counts = grid(a, 2, 2)
        np.testing.assert_array_equal(xs, [0, 3, 8])
        np.testing.assert_array_equal(ys, [0, 3, 8])
        np.testing.assert_array_equal(counts, [[3, 0], [0, 5]])

    def test_noncartesian_c_layout_and_all_factor_pairs(self):
        mask = np.ones((8, 8), dtype=bool)
        layout = {0: (0, 0, 3, 4, 12), 1: (3, 0, 8, 4, 20),
                  2: (0, 4, 5, 8, 20), 3: (5, 4, 8, 8, 12)}
        results = list(screen(mask, {4: layout}, [4], True))
        self.assertEqual([r[:4] for r in results],
                         [("STRIPED", 4, 4, 1), ("MASKED", 4, 2, 2),
                          ("ALTERNATE", 4, 1, 4), ("BALANCED", 4, "", "")])
        self.assertEqual(results[-1][4:], (0, 12, 20, "1.250000", 20))

    def test_c_recount_and_coverage_including_inactive_cells(self):
        a = integral(np.array([[1, 0, 1], [1, 0, 1]], dtype=bool))
        left = (0, 0, 2, 2, 2)
        for bad, why in [((1, 0, 3, 2, 2), "overlaps"),
                         ((2, 0, 3, 2, 1), "reports"),
                         ((2, 0, 4, 2, 2), "bounds")]:
            with self.assertRaisesRegex(ValueError, why):
                balanced(a, 2, {0: left, 1: bad})
        with self.assertRaisesRegex(ValueError, "gap"):
            balanced(a, 2, {0: (0, 0, 1, 2, 2), 1: (2, 0, 3, 2, 2)})


if __name__ == "__main__":
    unittest.main()

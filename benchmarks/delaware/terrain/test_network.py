"""Synthetic checks of flood conditioning, drainage continuity and reach splitting."""

import unittest

import numpy as np

from condition import D8, accumulate, condition, directions, first_channel, seaward_exits
from network import split_reaches


class NetworkTest(unittest.TestCase):
    def test_flood_does_not_discharge_at_inland_edge(self):
        mask = np.ones((5, 5), dtype=bool)
        outlet = np.zeros_like(mask)
        outlet[-1, -1] = True
        raw = np.full(mask.shape, 5, dtype="float32")
        raw[0, 0] = -8.0
        raw[1, 2] = 0.0
        raw[-1, -1] = 0.0
        z = condition(raw, mask, outlet)
        self.assertTrue((z > 0).all())
        self.assertGreater(z[0, 0], 5.0)
        codes, target, order = directions(z, mask, outlet)
        self.assertEqual((D8[codes] == 0).sum(), 1)
        np.testing.assert_array_less(z.ravel()[target[:-1]], z.ravel()[:-1])
        counts = accumulate(mask, outlet, target, order)
        self.assertEqual(counts[-1], 25)
        channel = counts >= 4
        route = first_channel(channel, target, order)
        self.assertTrue(channel[route].all())
        np.testing.assert_array_equal(route[channel], np.flatnonzero(channel))
        np.testing.assert_array_equal(route[~channel], route[target[~channel]])

    def test_disconnected_cells_fail(self):
        mask = np.eye(5, dtype=bool)
        mask[2, 2] = False
        outlet = np.zeros_like(mask)
        outlet[-1, -1] = True
        with self.assertRaises(ValueError):
            condition(np.ones(mask.shape), mask, outlet)

    def test_only_atlantic_facing_cells_may_be_outlets(self):
        mask = np.zeros((40, 40), dtype=bool)
        mask[:30, :] = True
        dem = np.zeros_like(mask, dtype="float32")
        dem[:28, :] = 3
        dem[0, 0] = 0
        outlet = seaward_exits(dem, mask)
        self.assertEqual(outlet.sum(), 4)
        self.assertEqual(outlet[29].sum(), 4)

    def test_confluence_and_gauge_splits(self):
        # 0 and 1 meet at 2. A gauge at 3 forces a break before terminal cell 4.
        target = np.array([2, 2, 3, 4, 4], dtype=np.int32)
        counts = np.array([1, 1, 3, 4, 5])
        gauge = {3: {"record_name": "upstream"}}
        ids, heads, tails, links, orders = split_reaches(
            np.ones(5, dtype=bool), target, counts, gauge)
        np.testing.assert_array_equal(ids, [1, 2, 3, 3, 4])
        np.testing.assert_array_equal(heads, [0, 1, 2, 4])
        np.testing.assert_array_equal(tails, [0, 1, 3, 4])
        np.testing.assert_array_equal(links, [3, 3, 4, 0])
        np.testing.assert_array_equal(orders, [1, 1, 2, 3])
        self.assertEqual(gauge[3]["segment_id"], 3)


if __name__ == "__main__":
    unittest.main()

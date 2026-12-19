"""Small tests that need no external input files or network."""
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from gridmet import AFTER, NAMES, START, labels, read_forcing, simulate, validate, write_forcing
from bundle import model_name
from prepare_daily import LAT, LON, locate, overlap_stats
from stations import model_cell, model_utm18, NX, NY


class WeatherTests(unittest.TestCase):
    def test_grids(self):
        for la in LAT:
            for lo in LON:
                name = f'data_{la:.5f}_{lo:.5f}'
                self.assertEqual(model_name(name), name)
        self.assertEqual(model_cell(40.03125, -75.03125), (3010, 1297))
        self.assertEqual(model_utm18(40.03125, -75.03125), (497334., 4431226.5))
        cells = [model_cell(la, lo) for la in LAT for lo in LON]
        self.assertEqual(sum(0 <= y < NY and 0 <= x < NX for y, x in cells), 1984)
        self.assertEqual(len(cells), len(set(cells)))
        self.assertEqual(locate(np.arange(-124.96875, -67, 1/16), LON).start, 775)
        with self.assertRaises(ValueError):
            locate(LON + 1/32, LON)

    def test_seam(self):
        old = np.arange(3*2*2*4, dtype='float32').reshape(3, 2, 2, 4)
        new = old+1
        new[0, 1, 0, 1] = np.nan
        summary = overlap_stats(old, new)
        self.assertEqual(summary['grid_points'], 3)
        for name in NAMES:
            self.assertEqual(summary[name]['rmse'], 1.)
            self.assertEqual(summary[name]['su_minus_ncei'], 1.)

    def test_clock(self):
        times = labels(START, AFTER)
        self.assertEqual(len(times), 5840)
        self.assertEqual(times[0], b'04/01/2012-00')
        self.assertEqual(times[2919], b'03/31/2013-21')
        self.assertEqual(times[2920], b'04/01/2013-00')
        self.assertEqual(times[-1], b'03/31/2014-21')
        self.assertEqual(len(set(times)), len(times))

    def test_disaggregation_and_reader(self):
        days = pd.date_range('2012-01-01', '2012-04-05')
        n = len(days)
        data = pd.DataFrame(dict(prec=np.arange(n) % 4, t_min=np.full(n, 3.),
                                 t_max=np.full(n, 15.), wind=np.full(n, 2.)),
                            index=days)
        s = dict(lat=40.03125, lon=-75.03125, elevation_m=105.)
        stamps = labels('2012-04-01', '2012-04-04')
        out = simulate(data, s, '2012-04-01', '2012-04-04')
        self.assertEqual(out.shape, (24, 6))
        self.assertGreater(out[:, 3].max(), 100.)
        self.assertTrue((out[:, 4] > 0.).all())
        np.testing.assert_equal(out[:, 1], 2.)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'data_40.03125_-75.03125'
            write_forcing(path, out, stamps)
            parsed = read_forcing(path, stamps)
            np.testing.assert_array_equal(parsed, out)
            with self.assertRaises(ValueError):
                read_forcing(path, stamps[::-1])
        parsed[1, 5] += .001
        with self.assertRaises(AssertionError):
            validate(parsed, data.loc['2012-04-01':'2012-04-03'].to_numpy())
        with self.assertRaises(ValueError):
            simulate(data.iloc[1:], s, '2012-04-01', '2012-04-04')


if __name__ == '__main__':
    unittest.main()

"""Offline tests for the isolated Delaware seeding inputs."""

import hashlib
import json
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

import lead_in as lead


class LeadIn(unittest.TestCase):
    def test_calendar(self):
        self.assertEqual(lead.MONTHS[0], '200912')
        self.assertEqual(lead.MONTHS[-1], '201204')
        self.assertEqual(len(lead.MONTHS), 29)
        self.assertEqual(lead.DATES[0], pd.Timestamp('2009-12-31'))
        self.assertEqual(lead.DATES[-1], pd.Timestamp('2012-04-02'))
        stamps, frozen = lead.schedule()
        self.assertEqual(len(stamps), 731 * 8)
        self.assertEqual(stamps[-1], b'03/31/2012-21')
        self.assertEqual(frozen[0], b'04/01/2012-00')
        self.assertEqual([s for s in stamps if b'02/29/2012' in s],
                         [f'02/29/2012-{hour:02d}'.encode() for hour in range(0, 24, 3)])

    def test_month_boundaries(self):
        def synthetic_month(path, ym):
            day_count = pd.Timestamp(ym + '01').days_in_month
            data = np.zeros((day_count, 1, 1, 4), dtype='f4')
            data[:, 0, 0, 0] = np.arange(day_count) + 1
            return data

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cache = root / 'raw/ncei'
            cache.mkdir(parents=True)
            for ym in lead.MONTHS:
                path = cache / (ym + '.nc')
                path.write_bytes(ym.encode())
                info = dict(url=lead.fetch_daily.URL['ncei'].format(ym),
                            sha256=lead.sha256(path), bytes=6, retrieved_utc='fixture')
                path.with_suffix('.json').write_text(json.dumps(info))
            with patch.object(lead, 'read_month', synthetic_month), \
                    patch.object(lead.fetch_daily, 'fetch', side_effect=AssertionError):
                data, _ = lead.load_daily(root, [dict(y=0, x=0)])
                np.testing.assert_array_equal(data[:, 0, 0], lead.DATES.day)
                path.write_bytes(b'change')
                with self.assertRaisesRegex(ValueError, 'Changed archive'):
                    lead.load_daily(root, [dict(y=0, x=0)])

    def test_generate_read_back_and_verify(self):
        name = 'data_40.03125_-75.03125'

        def original(*args):
            station = dict(file=name, lat=40.03125, lon=-75.03125, elevation_m=105.)
            first = np.zeros((8, 6), dtype='f4')
            first[:, 1] = 2
            return [station], {name: first}

        daily = np.zeros((len(lead.DATES), 1, 4), dtype='f4')
        daily[:, 0, :] = [0, 3, 15, 2]
        daily[lead.DATES == '2012-02-29', 0, 0] = 16
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(lead, 'original_catalog', original), \
                patch.object(lead, 'load_daily', return_value=(daily, [])):
            dest = Path(tmp) / 'seed'
            lead.build(None, None, dest)
            lead.build(None, None, dest, verify=True)
            with self.assertRaises(FileExistsError):
                lead.build(None, None, dest)
            with tarfile.open(dest / 'seed01.tgz') as src:
                self.assertEqual(src.getnames(), ['seedmet/' + name])
                raw = src.extractfile(src.getnames()[0]).read()
            self.assertEqual(len(raw.splitlines()), 5848)
            self.assertEqual(raw.count(b'02/29/2012-'), 8)
            self.assertNotIn(b'04/01/2012-00', raw)
            digest = hashlib.sha256(raw).hexdigest()
            manifest = dest / 'seed01.sha256'
            self.assertEqual(manifest.read_bytes(), f'{digest}  seedmet/{name}\n'.encode())
            manifest.write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError, 'manifest mismatch'):
                lead.build(None, None, dest, verify=True)


if __name__ == '__main__':
    unittest.main()

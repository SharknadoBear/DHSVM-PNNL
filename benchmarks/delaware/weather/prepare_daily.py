"""Subset the Livneh and Su archives on a common 1/16-degree source grid."""
import argparse
import calendar
from datetime import date, timedelta
import json
from pathlib import Path

import netCDF4 as nc
import numpy as np

from fetch_daily import MONTHS, sha256

# Conservative envelope of the W, S, E, N transformed bounds
# (-76.45259, 38.66815, -74.33868, 42.47157). Include a margin for cells
# straddling the outer edges and cross-check that both archives span it.
LAT = np.arange(38.59375, 42.56, 1 / 16)
LON = np.arange(-76.53125, -74.20, 1 / 16)
DAYS = np.arange('2012-01-01', '2014-05-01', dtype='datetime64[D]')
NAMES = ('prec', 't_min', 't_max', 'wind')
VARIABLES = ('Prec', 'Tmin', 'Tmax', 'wind')
UNITS = ({'mm'}, {'C', 'Celsius'}, {'C', 'Celsius'}, {'m/s'})


def locate(axis, target):
    axis = np.asarray(axis)
    first = np.flatnonzero(axis == target[0])
    if len(first) != 1:
        raise ValueError('Source does not cover requested grid')
    selection = slice(first[0], first[0] + len(target))
    np.testing.assert_array_equal(axis[selection], target)
    return selection


def read_month(path, ym):
    first = date(int(ym[:4]), int(ym[4:]), 1)
    ndays = calendar.monthrange(first.year, first.month)[1]
    with nc.Dataset(path) as ds:
        time = ds['time' if 'time' in ds.variables else 'Time']
        times = nc.num2date(time[:], time.units, time.calendar)
        expected = [(first + timedelta(i)).isoformat() + ' 00:00:00' for i in range(ndays)]
        if [t.strftime('%Y-%m-%d %H:%M:%S') for t in times] != expected:
            raise ValueError(f'Unexpected or missing dates in {path}')
        rows = locate(ds['lat'][:], LAT)
        cols = locate(ds['lon'][:], LON)
        fields = []
        for name, units in zip(VARIABLES, UNITS):
            v = ds[name if name in ds.variables else name.capitalize()]
            if v.units not in units or v.dimensions != (time.name, 'lat', 'lon'):
                raise ValueError(f'Unexpected units or dimensions in {path} for {name}')
            # Slab read avoids a seek for every row of classic NetCDF files.
            field = v[:, rows, :][:, :, cols].filled(np.nan)
            fields.append(field)
    return np.stack(fields, axis=-1).astype(np.float32)


def overlap_stats(old, new):
    keep = np.isfinite(old).all(axis=(0, 3)) & np.isfinite(new).all(axis=(0, 3))
    common = int(keep.sum())
    if not common:
        raise ValueError('No common December 2013 coverage')
    stats = {'grid_points': common, 'month': '2013-12'}
    for i, name in enumerate(NAMES):
        x = old[:, keep, i].ravel().astype('float64')
        y = new[:, keep, i].ravel().astype('float64')
        stats[name] = dict(ncei_mean=float(x.mean()), su_mean=float(y.mean()),
                           su_minus_ncei=float((y-x).mean()),
                           rmse=float(np.sqrt(np.mean((y-x)**2))),
                           correlation=float(np.corrcoef(x, y)[0, 1]))
    return stats


def build(root):
    daily = np.full((len(DAYS), len(LAT), len(LON), 4), np.nan, dtype='f4')
    audit = dict(inputs=[], units=['mm/day', 'degC', 'degC', 'm/s'])
    seen = np.zeros(len(DAYS), dtype=int)
    for source, months in MONTHS.items():
        for ym in months:
            path = root / 'raw' / source / (ym + '.nc')
            meta = json.loads(path.with_suffix('.json').read_text())
            if sha256(path) != meta['sha256']:
                raise ValueError(f'Checksum mismatch on {path}')
            print('Reading', path, flush=True)
            audit['inputs'].append(meta)
            fields = read_month(path, ym)
            month = f'{ym[:4]}-{ym[4:]}'
            idx = DAYS.astype('datetime64[M]') == np.datetime64(month)
            if source == 'su' and ym == '201312':
                audit['overlap'] = overlap_stats(daily[idx], fields)
            else:
                seen[idx] += 1
                daily[idx] = fields
    np.testing.assert_array_equal(seen, np.ones_like(seen))
    finite = np.isfinite(daily)
    support = finite.all(axis=(0, 3))
    for source, idx in [('ncei', DAYS < np.datetime64('2014-01-01')),
                        ('su', DAYS >= np.datetime64('2014-01-01'))]:
        valid = finite[idx].all(axis=(0, 3))
        partial = finite[idx].any(axis=(0, 3)) & ~valid
        audit[source] = dict(complete=int(valid.sum()), partial=int(partial.sum()))
    audit['both_complete'] = int(support.sum())
    audit['field_names'] = list(NAMES)
    audit['ranges'] = {name: [float(daily[:, support, i].min()),
                              float(daily[:, support, i].max())]
                       for i, name in enumerate(NAMES)}
    if (daily[:, support, 0] < 0).any() or (daily[:, support, 3] < 0).any():
        raise ValueError('Negative precipitation or wind')
    if (daily[:, support, 1] > daily[:, support, 2]).any():
        raise ValueError('Inverted daily temperature extrema')
    out = root / 'delaware_daily.npz'
    np.savez_compressed(out, dates=DAYS, lat=LAT, lon=LON, daily=daily, support=support)
    audit['daily_sha256'] = sha256(out)
    (root / 'daily.json').write_text(json.dumps(audit, indent=2, allow_nan=False) + '\n')
    print(json.dumps({k: v for k, v in audit.items() if k != 'inputs'}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    build(parser.parse_args().root)

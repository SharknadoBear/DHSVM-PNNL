"""Make and validate PNNL GRIDMET inputs with MetSim MTCLIM."""
import argparse
import csv
from functools import lru_cache
from importlib.metadata import version
import json
from pathlib import Path
from time import monotonic
import warnings

import numpy as np
import pandas as pd

from fetch_daily import sha256
from prepare_daily import DAYS, LAT, LON, NAMES
from stations import coverage, read_grid, select

START = '2012-04-01'
AFTER = '2014-04-01'
OUT = ('temp', 'wind', 'rel_humid', 'shortwave', 'longwave', 'prec')
PARAMS = dict(time_step=180, method='mtclim', period_ending=False,
              utc_offset=False, calendar='standard', prec_type='uniform',
              sw_prec_thresh=0., lw_cloud='cloud_deardorff', lw_type='prata',
              tdew_tol=1.e-6, tmax_daylength_fraction=0.67, rain_scalar=0.75,
              tday_coef=0.45, lapse_rate=0.0065)


@lru_cache(maxsize=2)
def labels(start, after):
    times = pd.date_range(start, after, freq='3h', inclusive='left')
    return tuple(t.encode('ascii') for t in times.strftime('%m/%d/%Y-%H'))


def validate(values, daily):
    """Check physical limits and reconstruct daily fields from each 8 steps."""
    if values.shape != (len(daily)*8, 6) or not np.isfinite(values).all():
        raise ValueError('Invalid 3-hour series shape or nonfinite values')
    lo = [-70, 0, 0, 0, 0, 0]
    hi = [65, 100, 100, 1380, 1800, 1]
    if (values < lo).any() or (values > hi).any():
        raise ValueError(f'Values out of range {values.min(0)} to {values.max(0)}')
    # Reconstitute mm/day from m per time step as parsed by PNNL float input.
    by_day = values.astype(np.float64).reshape(-1, 8, 6)
    precip = by_day[:, :, 5].sum(axis=1)*1000.
    np.testing.assert_allclose(precip, daily[:, 0], rtol=1e-7, atol=1e-9)
    np.testing.assert_allclose(by_day[:, :, 1].mean(axis=1), daily[:, 3],
                               rtol=1e-7, atol=1e-9)
    if np.any(by_day[:, [0, 7], 3] != 0):
        raise ValueError('Shortwave present in nighttime intervals')
    return float(np.abs(precip-daily[:, 0]).max())


def simulate(source, station, start=START, after=AFTER):
    """Use the published MetSim physics on a single source cell at a time."""
    from metsim import constants
    from metsim.disaggregate import disaggregate
    from metsim.methods import mtclim
    from metsim.physics import solar_geom

    # One full padding day on either side prevents interpolation artifacts.
    first = pd.Timestamp(start)
    end = pd.Timestamp(after)
    span = source.loc[first-pd.Timedelta(days=91):end+pd.Timedelta(days=1)]
    if (len(span) != (end-first).days+93 or
            not np.isfinite(span.to_numpy()).all() or
            not span.index.equals(pd.date_range(span.index[0], span.index[-1]))):
        raise ValueError('Insufficient or non-contiguous source record')
    df = span.copy().astype('float64')
    df['dtr'] = df.t_max - df.t_min
    df['seasonal_prec'] = constants.DAYS_PER_YEAR * df.prec.rolling(90).mean()
    df['smoothed_dtr'] = df.dtr.rolling(30).mean()
    df = df.iloc[90:-1].copy()
    params = dict(PARAMS, elev=station['elevation_m'], lat=station['lat'], lon=station['lon'])
    geom = solar_geom(params['elev'], params['lat'], params['lapse_rate'])
    solar = dict(zip(('tiny_rad_fract', 'daylength', 'potrad', 'tt_max0'), geom))
    days = df.index.dayofyear - 1
    for key, src in [('daylength', 'daylength'), ('potrad', 'potrad'), ('tt_max', 'tt_max0')]:
        df[key] = solar[src][days]
    base = mtclim.run(df, params)
    bounds = span[['t_min', 't_max']].to_numpy(dtype='float64')
    with warnings.catch_warnings():
        # MetSim 2.4.4 uses the pandas 2.x T frequency and fillna(method=...).
        warnings.filterwarnings('ignore', category=FutureWarning, module='metsim.*')
        out = disaggregate(base, params, solar, bounds[89], bounds[-1])
    out = out.loc[(out.index >= first) & (out.index < end), list(OUT)].copy()
    if not out.index.equals(pd.date_range(first, end, inclusive='left', freq='3h')):
        raise ValueError('Unexpected MetSim clock')
    out['prec'] /= 1000.0
    values = out.to_numpy(dtype=np.float32)
    validate(values, span.loc[first:end-pd.Timedelta(days=1)].to_numpy())
    return values


def write_forcing(path, values, stamps):
    if len(stamps) != len(values):
        raise ValueError('Inconsistent record count')
    fmt = b'%s %.9g %.9g %.9g %.9g %.9g %.9g\n'
    data = b''.join(fmt % (stamp, *row) for stamp, row in zip(stamps, values))
    path.write_bytes(data)


def read_forcing(path, stamps):
    lines = path.read_bytes().splitlines()
    if len(lines) != len(stamps):
        raise ValueError(f'Unexpected record count in {path}')
    if any(line[:14] != stamp+b' ' or len(line.split()) != 7
           for line, stamp in zip(lines, stamps)):
        raise ValueError(f'Wrong timestamp or record structure in {path}')
    return np.fromstring(b' '.join(line[14:] for line in lines), sep=' ',
                         dtype='f4').reshape(len(stamps), 6)


def build(root, mask, dem, verify_only=False):
    start = monotonic()
    if version('metsim') != '2.4.4':
        raise ValueError('Use the pinned MetSim version')
    daily_path = root / 'delaware_daily.npz'
    with np.load(daily_path) as arrays:
        for key, expected in [('lat', LAT), ('lon', LON), ('dates', DAYS)]:
            np.testing.assert_array_equal(arrays[key], expected)
        values = arrays['daily']
        support = arrays['support']
    digest = sha256(daily_path)
    if json.loads((root / 'daily.json').read_text())['daily_sha256'] != digest:
        raise ValueError('Unverified daily archive')
    active = read_grid(mask, 'mask')
    stations, omitted, interior = select(LAT, LON, support, active, read_grid(dem, 'dem'))
    distances = coverage(active, stations)
    print('Selected', len(stations), 'omitted', len(omitted), 'distance', distances, flush=True)
    output = root / 'gridmet'
    output.mkdir(exist_ok=True)
    expected = {s['file'] for s in stations}
    if set(p.name for p in output.iterdir()) - expected:
        raise ValueError('Unexpected files in GRIDMET directory. Use a clean output directory.')
    stamps = labels(START, AFTER)
    index = pd.DatetimeIndex(DAYS.astype('datetime64[ns]'))
    period = (index >= START) & (index < AFTER)
    largest_error = 0.
    minimum = np.full(6, np.inf)
    maximum = np.full(6, -np.inf)
    total_bytes = 0
    for i, s in enumerate(stations):
        path = output / s['file']
        series = values[:, s['y'], s['x'], :]
        if not verify_only:
            data = pd.DataFrame(series, columns=NAMES, index=index)
            generated = simulate(data, s)
            write_forcing(path, generated, stamps)
        parsed = read_forcing(path, stamps)
        if not verify_only:
            np.testing.assert_array_equal(parsed, generated)
        err = validate(parsed, series[period])
        largest_error = max(largest_error, err)
        minimum = np.minimum(minimum, parsed.min(axis=0))
        maximum = np.maximum(maximum, parsed.max(axis=0))
        s['sha256'] = sha256(path)
        total_bytes += path.stat().st_size
        if i == 0 or (i+1) % 50 == 0:
            print(i+1, 'of', len(stations), f'{monotonic()-start:.1f}s', flush=True)
    summary = dict(stations=len(stations), candidates_in_rectangle=interior,
                   omitted_active_centers=omitted, nearest_station=distances,
                   daily_sha256=digest, dem_sha256=sha256(dem), mask_sha256=sha256(mask),
                   recommended_grid_capacity=len(stations)+1, model_parameters=PARAMS,
                   metsim_version=version('metsim'), total_forcing_bytes=total_bytes,
                   rows_per_file=len(stamps), first=stamps[0].decode(), last=stamps[-1].decode(),
                   clock='UTC-05:00 standard time, interval start, no DST',
                   max_daily_precip_error_mm=largest_error,
                   columns=list(OUT), units=['C','m/s','percent','W/m2','W/m2','m/3h'],
                   minimum=minimum.tolist(), maximum=maximum.tolist())
    manifest = root / 'stations.csv'
    if not verify_only:
        with manifest.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(stations[0]))
            writer.writeheader()
            writer.writerows(stations)
    else:
        with manifest.open(newline='') as stream:
            rows = list(csv.DictReader(stream))
        if rows != [{k: str(v) for k, v in s.items()} for s in stations]:
            raise ValueError('Station manifest mismatch')
    summary['stations_sha256'] = sha256(manifest)
    report = root / 'gridmet.json'
    if verify_only:
        if json.loads(report.read_text()) != summary:
            raise ValueError('Forcing metadata mismatch')
    else:
        report.write_text(json.dumps(summary, allow_nan=False, indent=2)+'\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--mask', type=Path, required=True)
    parser.add_argument('--dem', type=Path, required=True)
    parser.add_argument('--verify-only', action='store_true')
    args = parser.parse_args()
    build(args.root, args.mask, args.dem, args.verify_only)

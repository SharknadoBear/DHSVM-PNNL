"""Make separate spin-up weather for 2010-04-01 through 2012-03-31.

Run with the Python environment from requirements.txt. For example

    python lead_in.py /data/cache /data/original /data/seed
    python lead_in.py /data/cache /data/original /data/seed --verify-only

Use --fetch to acquire NCEI months missing from cache/raw/ncei. The default
is offline. The original directory contains static02.tgz and weather01.tgz.
In a separate spin-up work directory, point gridmet at the extracted seedmet/
and use the interval starts 04/01/2010-00 through 03/31/2012-21.
"""

import argparse
import csv
import gzip
import hashlib
from importlib.metadata import version
import io
import json
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd

import fetch_daily
from fetch_daily import sha256
import gridmet
from prepare_daily import LAT, LON, NAMES, read_month
from stations import NX, NY, select

FIRST = '2010-04-01'
AFTER = gridmet.START
# simulate uses the preceding padding day, 90 days of history and two
# following days, including interpolation support for the joining boundary.
DATES = pd.date_range(pd.Timestamp(FIRST) - pd.Timedelta(days=91),
                      pd.Timestamp(AFTER) + pd.Timedelta(days=1))
MONTHS = tuple(DATES.to_period('M').unique().strftime('%Y%m'))
DEM = '0bc5dec0a2a52cbd1da372d92128fec442532c61552659ff0cdab1a7d8ce77f3'
MASK = '4819050d45521e32e8ca303624394ad4b8722c8a2975c3269030ce90a472a00e'
# SHA-256 of the archived stations.csv, including each original forcing hash.
CATALOG = '71f1e7a46b52d8ced85b7760d43fea76fb51894c25f4a654e315c728b67b87ae'


def schedule():
    lead = gridmet.labels(FIRST, AFTER)
    frozen = gridmet.labels(gridmet.START, gridmet.AFTER)
    if (len(lead) != 5848 or lead[0] != b'04/01/2010-00' or lead[-1] != b'03/31/2012-21'
            or sum(t.startswith(b'02/29/2012-') for t in lead) != 8
            or lead + frozen != gridmet.labels(FIRST, gridmet.AFTER)):
        raise ValueError('Clock mismatch at the spin-up boundary')
    return lead, frozen


def station_csv(stations):
    out = io.StringIO(newline='')
    writer = csv.DictWriter(out, fieldnames=list(stations[0]))
    writer.writeheader()
    writer.writerows(stations)
    return out.getvalue().encode('ascii')


def original_catalog(root, frozen):
    terrain = {}
    grids = {'input/dem_filled002.bin': (DEM, '<f4'), 'input/mask.bin': (MASK, 'u1')}
    with tarfile.open(root / 'static02.tgz', 'r|gz', bufsize=2**20) as src:
        for entry in src:
            if entry.isfile() and entry.name in grids:
                raw = src.extractfile(entry).read()
                expected, dtype = grids[entry.name]
                if hashlib.sha256(raw).hexdigest() != expected:
                    raise ValueError(f'Changed source raster {entry.name}')
                terrain[entry.name] = np.frombuffer(raw, dtype).reshape(NY, NX)
                if len(terrain) == len(grids):
                    break

    hashes, first_day = {}, {}
    names = {f'gridmet/data_{lat:.5f}_{lon:.5f}': (y, x)
             for y, lat in enumerate(LAT) for x, lon in enumerate(LON)}
    support = np.zeros((len(LAT), len(LON)), dtype=bool)
    with tarfile.open(root / 'weather01.tgz', 'r|gz', bufsize=2**20) as src:
        for member in src:
            if member.isdir() and member.name == 'gridmet':
                continue
            file = member.name.removeprefix('gridmet/')
            if not member.isfile() or member.name not in names or file in hashes:
                raise ValueError('Unexpected or duplicate frozen station')
            raw = src.extractfile(member).read()
            lines = raw.splitlines()
            if len(lines) != len(frozen) or any(line[:13] != t for line, t in zip(lines, frozen)):
                raise ValueError(f'Frozen dates differ for {file}')
            support[names[member.name]] = True
            hashes[file] = hashlib.sha256(raw).hexdigest()
            first_day[file] = np.array([row.split()[1:] for row in lines[:8]], dtype='f4')
    stations, _, _ = select(LAT, LON, support, terrain['input/mask.bin'],
                            terrain['input/dem_filled002.bin'])
    for station in stations:
        station['sha256'] = hashes[station['file']]
    if (len(stations) != len(hashes) or len(stations) != 885
            or hashlib.sha256(station_csv(stations)).hexdigest() != CATALOG):
        raise ValueError('Original station coordinates, heights or forcing bytes differ')
    return stations, first_day


def load_daily(cache, stations, fetch=False):
    ys, xs = [s['y'] for s in stations], [s['x'] for s in stations]
    data = np.full((len(DATES), len(stations), len(NAMES)), np.nan, dtype='f4')
    months = DATES.strftime('%Y%m')
    receipts = []
    for ym in MONTHS:
        if fetch:
            fetch_daily.fetch(cache, 'ncei', ym)
        path = cache / 'raw' / 'ncei' / (ym + '.nc')
        info = json.loads(path.with_suffix('.json').read_bytes())
        if (info['url'] != fetch_daily.URL['ncei'].format(ym)
                or info['sha256'] != sha256(path) or info['bytes'] != path.stat().st_size):
            raise ValueError(f'Changed archive or metadata for {ym}')
        receipts.append({key: info[key] for key in ('url', 'sha256', 'bytes', 'retrieved_utc')})
        idx = months == ym
        grid = read_month(path, ym)
        data[idx] = grid[DATES[idx].day.to_numpy() - 1][:, ys, xs, :]
    if (not np.isfinite(data).all() or np.any(data[:, :, (0, 3)] < 0)
            or np.any(data[:, :, 1] > data[:, :, 2])):
        raise ValueError('Incomplete or invalid daily history at one or more frozen stations')
    return data, receipts


def package(root, stations, verify=False):
    inventory = {'seedmet/' + s['file']: s['sha256'] for s in stations}
    archive = root / 'seed01.tgz'
    manifest = root / 'seed01.sha256'
    lines = ''.join(f'{inventory[name]}  {name}\n' for name in sorted(inventory)).encode('ascii')
    if not verify:
        with archive.open('xb') as raw, gzip.GzipFile(
                filename='', mode='wb', compresslevel=3, fileobj=raw, mtime=0) as gz:
            with tarfile.open(fileobj=gz, mode='w', format=tarfile.USTAR_FORMAT) as tar:
                for name in sorted(inventory):
                    info = tarfile.TarInfo(name)
                    info.size = (root / name).stat().st_size
                    with (root / name).open('rb') as src:
                        tar.addfile(info, src)
        manifest.write_bytes(lines)
    if manifest.read_bytes() != lines:
        raise ValueError('Seed manifest mismatch')
    remaining = dict(inventory)
    with tarfile.open(archive, 'r|gz', bufsize=2**20) as tar:
        for member in tar:
            if (not member.isfile() or member.name not in remaining or
                    hashlib.sha256(tar.extractfile(member).read()).hexdigest() != remaining.pop(member.name)):
                raise ValueError('Unexpected member or digest in seed package')
    if remaining:
        raise ValueError('Incomplete seed package')
    return sha256(archive), sha256(manifest)


def build(cache, original, output, fetch=False, verify=False):
    if version('metsim') != '2.4.4':
        raise ValueError('Use weather/requirements.txt with MetSim 2.4.4')
    if not verify and output.exists():
        raise FileExistsError('Choose a new output directory outside the frozen case')
    stamps, frozen = schedule()
    stations, first = original_catalog(original, frozen)
    print('Verified original catalog and timestamps for', len(stations), 'stations', flush=True)
    daily, sources = load_daily(cache, stations, fetch)
    period = (DATES >= FIRST) & (DATES < AFTER)
    # Cross-check the joining date with the original 2012 station records.
    # Its subdaily values belong exclusively to the original weather package.
    for i, station in enumerate(stations):
        gridmet.validate(first[station['file']], daily[DATES == AFTER, i, :])
    directory = output / 'seedmet'
    if not verify:
        directory.mkdir(parents=True)
    largest = 0.
    for i, station in enumerate(stations):
        path = directory / station['file']
        if not verify:
            frame = pd.DataFrame(daily[:, i, :], index=DATES, columns=NAMES)
            generated = gridmet.simulate(frame, station, FIRST, AFTER)
            gridmet.write_forcing(path, generated, stamps)
        parsed = gridmet.read_forcing(path, stamps)
        if not verify:
            np.testing.assert_array_equal(generated, parsed)
        largest = max(largest, gridmet.validate(parsed, daily[period, i, :]))
        station['sha256'] = sha256(path)
        if i == 0 or (i + 1) % 50 == 0:
            print(i + 1, 'of', len(stations), flush=True)
    if {p.name for p in directory.iterdir()} != {s['file'] for s in stations}:
        raise ValueError('Unexpected files in seedmet')
    manifest = output / 'stations.csv'
    table = station_csv(stations)
    if not verify:
        manifest.write_bytes(table)
    if manifest.read_bytes() != table:
        raise ValueError('Seed station manifest differs')
    bundle_hash, manifest_hash = package(output, stations, verify)
    report = dict(purpose='Spin-up only', stations=len(stations), rows_per_file=len(stamps),
                  first=stamps[0].decode(), last=stamps[-1].decode(),
                  frozen_first=frozen[0].decode(), frozen_stations_sha256=CATALOG,
                  dem_sha256=DEM, mask_sha256=MASK, stations_sha256=sha256(manifest),
                  seed01_tgz_sha256=bundle_hash, seed01_manifest_sha256=manifest_hash,
                  metsim_version=version('metsim'), model_parameters=gridmet.PARAMS,
                  clock='UTC-05:00 standard time, interval start, no DST',
                  max_daily_precip_error_mm=largest, columns=list(gridmet.OUT),
                  units=['C', 'm/s', 'percent', 'W/m2', 'W/m2', 'm/3h'], inputs=sources)
    metadata = output / 'seed.json'
    if not verify:
        metadata.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    if json.loads(metadata.read_bytes()) != report:
        raise ValueError('Seed provenance differs')
    print('Verified', len(stations), 'stations and', len(stamps), 'steps per station')
    print(bundle_hash, ' seed01.tgz')
    print(manifest_hash, ' seed01.sha256')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('cache', type=Path, help='Contains raw/ncei/YYYYMM.nc and matching JSON receipts')
    parser.add_argument('original', type=Path, help='Contains the frozen static02.tgz and weather01.tgz')
    parser.add_argument('output', type=Path, help='Separate new seed directory')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--fetch', action='store_true', help='Download missing months using fetch_daily')
    group.add_argument('--verify-only', action='store_true', help='Check existing output offline')
    args = parser.parse_args()
    build(args.cache, args.original, args.output, args.fetch, args.verify_only)

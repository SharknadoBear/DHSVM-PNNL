"""Fetch public Livneh/Su daily forcing. Store the raw files outside the repo."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import threading
import time

URL = {
    'ncei': 'https://www.ncei.noaa.gov/data/oceans/ncei/archive/data/0129374/'
            'daily/livneh_NAmerExt_15Oct2014.{}.nc',
    'su': 'ftp://livnehpublicstorage.colorado.edu/public/sulu/'
          'extended_PrecTminTmaxWind_2012_2018/{}.nc',
}
# MetSim requires 90 days of previous daily weather. Include a trailing month
# for interpolation at the end of the simulation. Use Dec 2013 for overlap.
MONTHS = {'ncei': [f'{y}{m:02d}' for y in [2012, 2013] for m in range(1, 13)],
          'su': ['201401', '201402', '201403', '201404', '201312']}
MAX_BYTES = 330_000_000
netcdf_lock = threading.Lock()


def sha256(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def check(path):
    import netCDF4 as nc
    with netcdf_lock, nc.Dataset(path) as ds:
        if len(ds.variables) < 7:
            raise ValueError(f'Incomplete NetCDF at {path}')
        for v in ds.variables.values():
            if v.ndim == 3:
                v[-1, -1, -1]


def fetch(root, key, ym):
    folder = root / 'raw' / key
    folder.mkdir(parents=True, exist_ok=True)
    url = URL[key].format(ym)
    final = folder / f'{ym}.nc'
    meta = final.with_suffix('.json')
    part = final.with_suffix('.part')
    if final.exists() and meta.exists():
        expected = json.loads(meta.read_text())
        if expected['url'] != url or sha256(final) != expected['sha256']:
            raise ValueError(f'Unexpected file at {final}. Resolve before continuing.')
        print('Verified existing', key, ym, flush=True)
        return
    for i in range(3):
        print('Fetching', key, ym, datetime.now(timezone.utc), flush=True)
        cmd = ['curl.exe', '--fail', '--silent', '--show-error',
               '--max-filesize', str(MAX_BYTES), '--connect-timeout', '25',
               '--max-time', '1500', '--speed-limit', '10000', '--speed-time', '90',
               '--output', str(part), url]
        try:
            subprocess.run(cmd, check=True)
            check(part)
            entry = dict(source=key, url=url, bytes=part.stat().st_size,
                         sha256=sha256(part), retrieved_utc=datetime.now(timezone.utc).isoformat())
            part.replace(final)
            meta.write_text(json.dumps(entry, indent=2)+'\n')
            print('Complete', key, ym, entry['bytes'], flush=True)
            return
        except (subprocess.CalledProcessError, OSError, ValueError) as exc:
            print('Failed', key, ym, exc, flush=True)
            if i == 2:
                raise
            time.sleep(5 * 2**i)


def run(root):
    # At most 29 * 330 MB * 3 attempts, 28.71 GB transferred.
    # FTP archive is served from one connection at a time.
    with ThreadPoolExecutor(max_workers=3) as pool:
        su = pool.submit(lambda: [fetch(root, 'su', m) for m in MONTHS['su']])
        tasks = [pool.submit(fetch, root, 'ncei', m) for m in MONTHS['ncei']]
        for task in [su, *tasks]:
            task.result()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)

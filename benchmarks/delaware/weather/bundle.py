"""Pack verified GRIDMET inputs for transfer and re-read the compressed bundle."""
import argparse
import csv
from ctypes import c_float
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile

from fetch_daily import sha256


def model_name(filename):
    """Check the float lat/lon sscanf and five-decimal sprintf round trip."""
    prefix, lat, lon = filename.split('_')
    if prefix != 'data':
        raise ValueError(filename)
    return f'data_{c_float(float(lat)).value:.5f}_{c_float(float(lon)).value:.5f}'


def pack(root):
    manifest = root / 'stations.csv'
    summary = json.loads((root / 'gridmet.json').read_text())
    if sha256(manifest) != summary['stations_sha256']:
        raise ValueError('Station manifest digest mismatch')
    with manifest.open(newline='') as stream:
        expected = {r['file']: r['sha256'] for r in csv.DictReader(stream)}
    weather = root / 'gridmet'
    if (summary['stations'] != len(expected)
            or {p.name for p in weather.iterdir()} != set(expected)):
        raise ValueError('Station inventory mismatch')
    bundle = root / 'weather01.tgz'
    partial = root / 'weather01.tgz.tmp'
    lines = []
    with partial.open('wb') as raw, gzip.GzipFile(
            filename='', mode='wb', compresslevel=3, fileobj=raw, mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode='w', format=tarfile.USTAR_FORMAT) as tar:
            folder = tarfile.TarInfo('gridmet/')
            folder.type = tarfile.DIRTYPE
            folder.mode = 0o755
            tar.addfile(folder)
            for name, digest in sorted(expected.items()):
                if model_name(name) != name:
                    raise ValueError(f'GRIDMET filename would change on read: {name}')
                path = weather / name
                contents = path.read_bytes()
                if hashlib.sha256(contents).hexdigest() != digest:
                    raise ValueError(f'Station digest mismatch on {name}')
                entry = tarfile.TarInfo('gridmet/' + name)
                entry.size = len(contents)
                entry.mode = 0o644
                tar.addfile(entry, io.BytesIO(contents))
                lines.append(f'{digest}  {entry.name}\n')
    # Verify content directly from the tar stream without a second extraction.
    actual = []
    with tarfile.open(partial, 'r|gz') as tar:
        for entry in tar:
            if entry.isdir() and entry.name == 'gridmet':
                continue
            if not entry.isfile():
                raise ValueError(f'Unexpected member {entry.name}')
            data = tar.extractfile(entry).read()
            actual.append(f'{hashlib.sha256(data).hexdigest()}  {entry.name}\n')
    if actual != lines:
        raise ValueError('Compressed archive digest verification failed')
    partial.replace(bundle)
    (root / 'weather01.sha256').write_bytes(''.join(lines).encode('ascii'))
    print('Verified', len(lines), 'station names and payloads')
    print('Archive', bundle, bundle.stat().st_size, 'bytes', sha256(bundle))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    pack(parser.parse_args().root)

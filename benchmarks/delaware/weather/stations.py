"""Locate gridded weather centers exactly as the PNNL GRIDMET reader does."""
from ctypes import c_float
from math import atan, cos, floor, log, pi, sin, sqrt, tan

import numpy as np

NY, NX = 4681, 1931
WEST, NORTH = 380574.07495199, 4702136.29886
STEP = 90.0


def f(x):
    return c_float(x).value


def model_utm18(lat, lon):
    """Reproduce PNNL deg2utm.c float intermediates for the 18N domain.

    Reference PNNL DHSVM commit 29da29452ab516bb10eb72a5b7bc7a845c4bcd08.
    The operational coordinate transform uses the model's fixed ellipsoid
    and float rounding even when the reconstructed terrain uses NAD83 UTM.
    """
    a, b = f(6378137.0), f(6356752.314245)
    e = f(sqrt(a*a-b*b)/b)
    e2 = f(e*e)
    c = f(a*a/b)
    phi = f(f(lat)*(pi/180))
    lam = f(f(lon)*(pi/180))
    delta = f(lam + 75*(pi/180))
    ratio = f(cos(phi)*sin(delta))
    eps = f(0.5*log((1+ratio)/(1-ratio)))
    nu = f(atan(tan(phi)/cos(delta))-phi)
    v = f(c/sqrt(1+e2*cos(phi)**2)*0.9996)
    ta = f(e2/2*eps**2*cos(phi)**2)
    a1 = f(sin(2*phi))
    a2 = f(a1*cos(phi)**2)
    j2 = f(phi+a1/2)
    j4 = f((3*j2+a2)/4)
    j6 = f((5*j4+a2*cos(phi)**2)/3)
    alpha = f(0.75*e2)
    beta = f(5/3*alpha**2)
    gamma = f(35/27*alpha**3)
    series = f(f(f(phi-f(alpha*j2))+f(beta*j4))-f(gamma*j6))
    north0 = f(0.9996*c*series)
    return f(f(eps*v)*(1+ta/3)+500000), f(f(nu*v)*(1+ta)+north0)


def model_cell(lat, lon):
    east, north = model_utm18(lat, lon)
    # Equivalent to Round of the cell-center offset for interior points.
    return floor((NORTH-north)/STEP), floor((east-WEST)/STEP)


def read_grid(path, kind):
    from pathlib import Path
    path = Path(path)
    if kind == 'dem' and path.suffix.lower() == '.bin':
        if path.stat().st_size != NY * NX * 4:
            raise ValueError('Expected one north-up float32 elevation matrix')
        return np.fromfile(path, dtype='<f4').reshape(NY, NX)
    import rasterio
    from rasterio import Affine
    expected = Affine(STEP, 0, WEST, 0, -STEP, NORTH)
    with rasterio.open(path) as ds:
        if ds.shape != (NY, NX) or ds.crs.to_epsg() != 26918:
            raise ValueError(f'Unexpected dimensions or CRS on {path}')
        np.testing.assert_allclose(tuple(ds.transform), tuple(expected), rtol=0, atol=1e-6)
        if kind == 'mask':
            mask = ds.read(1)
            if not np.isin(mask, [0, 1]).all() or not mask.any():
                raise ValueError('Expected nonempty 0/1 active mask')
            return mask.astype(bool)
        return ds.read(1, masked=True).astype('float32').filled(np.nan)


def select(latitudes, longitudes, support, mask, terrain):
    stations = []
    unsupported = []
    interior = 0
    for y, lat in enumerate(latitudes):
        for x, lon in enumerate(longitudes):
            row, col = model_cell(lat, lon)
            if not (0 <= row < NY and 0 <= col < NX):
                continue
            interior += 1
            if not mask[row, col]:
                continue
            if not support[y, x]:
                unsupported.append(dict(lat=float(lat), lon=float(lon), row=row, col=col))
                continue
            elev = float(terrain[row, col])
            if not np.isfinite(elev) or not -50 <= elev <= 2000:
                raise ValueError(f'Invalid elevation at {row}, {col}')
            name = f'data_{lat:.5f}_{lon:.5f}'
            stations.append(dict(file=name, lat=float(lat), lon=float(lon),
                                 row=row, col=col, elevation_m=elev, y=y, x=x))
    cells = [(s['row'], s['col']) for s in stations]
    if len(stations) < 4 or len(set(cells)) != len(cells):
        raise ValueError('Insufficient or co-located GRIDMET stations')
    return stations, unsupported, interior


def coverage(mask, stations):
    from scipy.spatial import cKDTree
    tree = cKDTree([(s['row'], s['col']) for s in stations])
    distances = []
    for first in range(0, NY, 256):
        y, x = np.nonzero(mask[first:first+256])
        samples = np.column_stack((y + first, x))
        distances.append(tree.query(samples, k=1)[0]*STEP)
    distances = np.concatenate(distances)
    return dict(active_cells=len(distances), median_m=float(np.median(distances)),
                p99_m=float(np.quantile(distances, 0.99)), max_m=float(distances.max()))

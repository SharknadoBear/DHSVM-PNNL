"""Build the twelve Delaware drainage units on the archived 90 m grid.

The open Delaware Bay polygon 02040204 is not a land drainage unit.
The WBD is a modern reconstruction, with the archive extent kept fixed.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import rasterio
import requests
import shapely
from pyproj import Transformer
from rasterio.features import rasterize
from rasterio.transform import from_origin
from requests.adapters import HTTPAdapter
from scipy.ndimage import label
from shapely.geometry import shape, box
from shapely.ops import transform
from urllib3.util.retry import Retry

CRS = "EPSG:26918"
GRID = from_origin(380574.07495199, 4702136.29886, 90, 90)
SHAPE = (4681, 1931)
WBD = "https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer/4/query"
CODES = [f"020401{k:02d}" for k in range(1, 7)] + [
    f"020402{k:02d}" for k in (1, 2, 3, 5, 6, 7)
]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=Retry(
        total=4, backoff_factor=2, status_forcelist=(429, 500, 502, 503, 504))))
    project = Transformer.from_crs(4326, CRS, always_xy=True)
    envelope = box(*rasterio.transform.array_bounds(*SHAPE, GRID))
    records = []
    ids = np.zeros(SHAPE, dtype=np.uint8)
    for idx, code in enumerate(CODES, 1):
        params = {"where": f"huc8='{code}'", "outFields": "huc8,name,areasqkm,loaddate",
                  "outSR": 4326, "returnGeometry": "true", "f": "geojson"}
        path = out / f"{code}.geojson"
        url = requests.Request("GET", WBD, params=params).prepare().url
        if not path.exists():
            r = session.get(url, timeout=120)
            r.raise_for_status()
            fc = r.json()
            if fc.get("exceededTransferLimit") or len(fc.get("features", [])) != 1:
                raise ValueError(str(fc)[:300])
            path.write_bytes(r.content)
        feat, = json.loads(path.read_bytes())["features"]
        attrs = {k.lower(): v for k, v in feat["properties"].items()}
        assert attrs["huc8"] == code
        geom = shapely.make_valid(transform(project.transform, shape(feat["geometry"])))
        clipped = geom.difference(envelope).area / 1e6
        cells = rasterize([(geom, 1)], out_shape=SHAPE, transform=GRID,
                          all_touched=False, dtype="uint8").astype(bool)
        area = np.count_nonzero(cells)*0.0081
        if not cells.any() or abs(area + clipped - geom.area/1e6) > 3:
            raise ValueError((code, area, clipped, geom.area/1e6))
        overlap = int(np.count_nonzero(ids[cells]))
        ids[cells] = idx
        records.append(dict(**attrs, index=idx, url=url, sha256=digest(path),
                            outside_km2=clipped, raster_km2=area, overlap_cells=overlap,
                            bounds=geom.bounds))
        print(code, attrs["name"], round(area, 3), "km2, outside",
              round(clipped, 3), "overlap cells", overlap, flush=True)
    groups, count = label(ids > 0, structure=np.ones((3, 3)))
    sizes = np.bincount(groups.ravel())[1:]
    print("8-connected parts", count, "largest", sorted(sizes.tolist(),reverse=True)[:12])
    mask = (ids > 0).astype("uint8")
    artifacts = {}
    for name, grid in (("mask", mask), ("huc8", ids)):
        p = out / (name+".tif")
        with rasterio.open(p, "w", driver="GTiff", width=SHAPE[1], height=SHAPE[0],
                           count=1, crs=CRS, transform=GRID, nodata=0,
                           dtype="uint8", tiled=True, compress="deflate") as dst:
            dst.write(grid, 1)
        with rasterio.open(p) as ds:
            assert np.array_equal(ds.read(1),grid) and ds.transform == GRID
        artifacts[p.name] = digest(p)
    mask.tofile(out/"mask.bin")
    artifacts["mask.bin"] = digest(out/"mask.bin")
    report = dict(source=WBD, crs=CRS, transform=tuple(GRID), shape=SHAPE, huc8=records,
                  included_cells=int(mask.sum()), area_km2=float(mask.sum())*.0081,
                  components=count, artifact_sha256=artifacts)
    print("active",report["included_cells"],"area",report["area_km2"])
    (out/"mask.json").write_text(json.dumps(report,indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)

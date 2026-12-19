"""Build a Delaware DHSVM vegetation grid from the MRLC 2013 NLCD coverage."""

import argparse
import hashlib
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import rasterio
import requests
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject, transform_bounds

ENDPOINT = "https://www.mrlc.gov/geoserver/mrlc_download/wcs"
LAYER = "mrlc_download:NLCD_2013_Land_Cover_L48"
ALBERS = "EPSG:5070"
RES = 30
TILE = 3072
# NLCD codes in one-based DHSVM order. Reject incompatible vegetation tables.
CODES = (11, 21, 22, 23, 24, 31, 41, 42, 43, 52, 71, 81, 82, 90, 95)
LABELS = (
    "Water", "Developed, Open Space", "Light Urban", "Medium Urban", "Dense Urban",
    "Bareground", "Deciduous Forest", "Conifer Forest", "Mixed Forest", "Shrub/Scrub",
    "Grassland/Herbaceous", "Hay/Pasture", "Cultivated Crops", "Woody Wetlands",
    "Emergent Herbaceous Wetlands",
)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_grid(namelist, mask):
    fields = {}
    for line in namelist.splitlines():
        key, sep, value = line.partition("#")[0].partition("=")
        if sep:
            fields[" ".join(key.split())] = value.strip()
    shape = int(fields["Number of Rows"]), int(fields["Number of Columns"])
    res = float(fields["Grid spacing"])
    affine = from_origin(float(fields["Extreme West"]), float(fields["Extreme North"]), res, res)
    if (shape != (4681, 1931) or res != 90 or fields["UTM Zone"] != "18"
            or mask.shape != shape or not mask.transform.almost_equals(affine)
            or mask.crs != "EPSG:26918" or int(fields["Outside Basin Value"]) != 0):
        raise ValueError("Basin mask and archived 90 m UTM grid disagree")
    if (int(fields["Number of Vegetation Types"]) != len(CODES)
            or Path(fields["Vegetation Map File"]).name != "veg.bin"):
        raise ValueError("Incompatible DHSVM vegetation configuration")
    for index, label in enumerate(LABELS, 1):
        if not fields[f"Vegetation Description {index}"].startswith(label):
            raise ValueError(f"Unexpected vegetation type {index}")


def tile_file(root, west, north, width, height, offline):
    bounds = west, north - height * RES, west + width * RES, north
    params = dict(service="WCS", version="1.0.0", request="GetCoverage", coverage=LAYER,
                  crs=ALBERS, bbox=",".join(map(str, bounds)), width=width, height=height,
                  format="GeoTIFF")
    url = requests.Request("GET", ENDPOINT, params=params).prepare().url
    file = root / f"{west}_{north}_{width}_{height}.tif"
    meta = file.with_suffix(".json")
    if not (file.exists() and meta.exists()):
        if offline:
            raise FileNotFoundError(file)
        print(f"Fetching {file.name}", flush=True)
        for attempt in range(3):
            try:
                response = requests.get(url, timeout=(20, 180))
                response.raise_for_status()
                if response.content[:2] not in (b"MM", b"II"):
                    raise ValueError(f"Expected GeoTIFF response, received {response.content[:400]!r}")
                break
            except (requests.RequestException, ValueError):
                if attempt == 2:
                    raise
                time.sleep(2**attempt)
        file.write_bytes(response.content)
        info = dict(path=f"raw/{file.name}", url=url, retrieved_utc=datetime.now(timezone.utc).isoformat(),
                    sha256=digest(file), bytes=file.stat().st_size)
        meta.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    info = json.loads(meta.read_text(encoding="utf-8"))
    if info["url"] != url or digest(file) != info["sha256"]:
        raise ValueError(f"Source URL or checksum mismatch for {file}")
    with rasterio.open(file) as ds:
        if (ds.count != 1 or ds.dtypes[0] != "uint8" or ds.shape != (height, width)
                or ds.crs != ALBERS or ds.nodata != 0
                or not ds.transform.almost_equals(from_origin(west, north, RES, RES))):
            raise ValueError(f"Source grid mismatch for {file}")
        return ds.read(1), info


def load_land(root, mask, active, offline):
    """Cover the basin in native Albers cells, omitting tiles outside its footprint."""
    left, bottom, right, top = transform_bounds(mask.crs, ALBERS, *mask.bounds, densify_pts=101)
    west, south = (math.floor(v / RES) * RES - RES for v in (left, bottom))
    east, north = (math.ceil(v / RES) * RES + RES for v in (right, top))
    height, width = (north - south) // RES, (east - west) // RES
    source = np.zeros((height, width), dtype=np.uint8)
    files = []
    for row in range(0, height, TILE):
        for col in range(0, width, TILE):
            x, y = west + col * RES, north - row * RES
            w, h = min(TILE, width - col), min(TILE, height - row)
            box = transform_bounds(ALBERS, mask.crs, x, y - h * RES, x + w * RES, y,
                                   densify_pts=101)
            window = mask.window(*box)
            r0, c0 = max(0, int(window.row_off) - 2), max(0, int(window.col_off) - 2)
            r1 = max(0, math.ceil(window.row_off + window.height) + 2)
            c1 = max(0, math.ceil(window.col_off + window.width) + 2)
            if not active[r0:r1, c0:c1].any():
                continue
            block, info = tile_file(root, x, y, w, h, offline)
            source[row:row+h, col:col+w] = block
            files.append(info)
    return source, from_origin(west, north, RES, RES), files


def classify(nlcd, active):
    lookup = np.zeros(256, dtype=np.uint8)
    lookup[list(CODES)] = np.arange(1, len(CODES) + 1)
    veg = lookup[nlcd]
    invalid = active & (veg == 0)
    if invalid.any():
        codes, counts = np.unique(nlcd[invalid], return_counts=True)
        raise ValueError(f"Unmapped active NLCD values {dict(zip(codes.tolist(), counts.tolist()))}")
    # InitTerrainMaps.c indexes VType[Veg - 1] on every cell when initializing LAI.
    veg[~active] = 1
    return veg


def build(mask_path, namelist, output, offline):
    raw = output / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    with rasterio.open(mask_path) as mask:
        verify_grid(namelist.read_text(encoding="utf-8", errors="replace"), mask)
        active = mask.read(1) != 0
        if not active.any():
            raise ValueError("Empty basin mask")
        source, transform, files = load_land(raw, mask, active, offline)
        nlcd = np.zeros(mask.shape, dtype=np.uint8)
        reproject(source, nlcd, src_transform=transform, src_crs=ALBERS, src_nodata=0,
                  dst_transform=mask.transform, dst_crs=mask.crs, dst_nodata=0,
                  resampling=Resampling.mode)
        veg = classify(nlcd, active)
        nlcd[~active] = 0
        with rasterio.open(output / "nlcd_2013.tif", "w", driver="GTiff", count=1,
                           width=mask.width, height=mask.height, dtype="uint8", nodata=0,
                           transform=mask.transform, crs=mask.crs, compress="deflate") as ds:
            ds.write(nlcd, 1)
        veg.tofile(output / "veg.bin")
        counts = np.bincount(veg[active], minlength=len(CODES)+1)
        classes = [dict(dhsvm=i, nlcd=code, description=LABELS[i-1], active_cells=int(counts[i]))
                   for i, code in enumerate(CODES, 1)]
        metadata = dict(layer=LAYER, files=files, mask_sha256=digest(mask_path),
                        namelist_sha256=digest(namelist), shape=list(mask.shape),
                        crs=str(mask.crs), transform=list(mask.transform), active_cells=int(active.sum()),
                        source_resolution_m=RES, resampling="GDAL mode, nodata=0", classes=classes,
                        outside_basin_veg=1, dtype="uint8", order="north to south rows, west to east",
                        rasterio=rasterio.__version__, gdal=rasterio.__gdal_version__,
                        outputs_sha256={k: digest(output / k) for k in ("veg.bin", "nlcd_2013.tif")})
        (output / "veg.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        print(f"{active.sum()} active cells, counts {counts[1:].tolist()}")
        print(metadata["outputs_sha256"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mask", type=Path)
    parser.add_argument("namelist", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--offline", action="store_true", help="require existing verified tile cache")
    args = parser.parse_args()
    build(args.mask, args.namelist, args.output, args.offline)

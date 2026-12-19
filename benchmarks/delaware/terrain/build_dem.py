"""Reconstruct unconditioned 3DEP elevations on the archived Delaware lattice."""

import argparse
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import rasterio as rio
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject, transform_bounds

from fetch_3dep import TILES, digest

# Delaware.INPUT.MP.2012, [AREA] and [METEOROLOGY]. Origin is an outer corner.
WEST, NORTH = 380574.07495199, 4702136.29886
ROWS, COLS, DX = 4681, 1931, 90
TRANSFORM = from_origin(WEST, NORTH, DX, DX)
CRS = "EPSG:26918"  # UTM 18N, retaining NAD83 from USGS (archive datum unspecified)
NODATA = -9999.0
DEM = "delaware_3dep_90m.tif"
COVERAGE = "delaware_3dep_coverage_90m.tif"
SOURCE_CRS = "EPSG:4269"
SAMPLES = 10800  # one degree at 1/3 arc-second


def verify_grid(namelist):
    values = {}
    section = ""
    for line in namelist.read_text(encoding="latin-1").splitlines():
        line = line.partition("#")[0].strip()
        if line.startswith("["):
            section = line.strip("[]").upper()
        elif "=" in line:
            key, value = line.split("=", 1)
            values[section, " ".join(key.upper().split())] = value.strip()
    for key, expected in [
        ("EXTREME WEST", WEST), ("EXTREME NORTH", NORTH),
        ("NUMBER OF ROWS", ROWS), ("NUMBER OF COLUMNS", COLS), ("GRID SPACING", DX)
    ]:
        if float(values["AREA", key]) != expected:
            raise ValueError(f"{key} disagrees with the Delaware grid in {namelist}")
    if values["AREA", "COORDINATE SYSTEM"] != "UTM" or int(values["METEOROLOGY", "UTM ZONE"]) != 18:
        raise ValueError(f"Expected UTM zone 18 in {namelist}")


def check_sources(root):
    records = json.loads((root / "sources.json").read_text(encoding="utf-8"))
    metadata = {}
    for tile in TILES:
        stem = root / "raw" / f"USGS_13_{tile}"
        for ext in ("xml", "tif"):
            if digest(stem.with_suffix("." + ext)) != records[tile][ext]["sha256"]:
                raise ValueError(f"Source checksum failed for {tile}.{ext}")
        doc = ET.parse(stem.with_suffix(".xml"))
        fields = {key: doc.findtext(".//" + key) for key in (
            "title", "pubdate", "horizdn", "altdatum", "altunits")}
        if (tile not in fields["title"].lower() or
                fields["horizdn"] != "North American Datum of 1983" or
                fields["altdatum"] != "North American Vertical Datum of 1988" or
                fields["altunits"].lower() not in ("meter", "meters")):
            raise ValueError(f"Unexpected USGS metadata for {tile}: {fields}")
        metadata[tile] = fields
    return metadata


def mosaic(root, *, coverage=False, tiles=TILES, samples=SAMPLES):
    """Clip each tile to its one-degree core so a cell straddling a seam is averaged once."""
    coords = {tile: (-int(tile[4:]), int(tile[1:3])) for tile in tiles}
    west, north = min(x for x, y in coords.values()), max(y for x, y in coords.values())
    width = (max(x for x, y in coords.values()) - west + 1) * samples
    height = (north - min(y for x, y in coords.values()) + 1) * samples
    if width * height != len(set(coords.values())) * samples**2:
        raise ValueError("Gap in source tile mosaic")
    vrt = ET.Element("VRTDataset", rasterXSize=str(width), rasterYSize=str(height))
    ET.SubElement(vrt, "SRS").text = SOURCE_CRS
    affine = from_origin(west, north, 1 / samples, 1 / samples)
    ET.SubElement(vrt, "GeoTransform").text = ",".join(map(str, affine.to_gdal()))
    band = ET.SubElement(vrt, "VRTRasterBand", dataType="Float32", band="1")
    if not coverage:
        ET.SubElement(band, "NoDataValue").text = str(NODATA)
    for tile, (x, y) in coords.items():
        path = Path("raw") / f"USGS_13_{tile}.tif"
        with rio.open(root / path) as src:
            pad = (src.width - samples) // 2
            expected = from_origin(x - pad / samples, y + pad / samples, 1 / samples, 1 / samples)
            if (src.crs != SOURCE_CRS or src.count != 1 or src.nodata is None or
                    src.dtypes[0] != "float32" or pad < 0 or
                    src.shape != (samples + 2 * pad,) * 2 or
                    not np.allclose(src.transform, expected, rtol=0, atol=1e-7)):
                raise ValueError(f"Invalid 3DEP input geometry for {tile}")
            source = ET.SubElement(band, "ComplexSource")
            ET.SubElement(source, "SourceFilename", relativeToVRT="1").text = path.as_posix()
            ET.SubElement(source, "SourceBand").text = "1"
            ET.SubElement(source, "NODATA").text = str(src.nodata)
            if coverage:
                # Valid elevations become one. The VRT background is zero, a valid value.
                ET.SubElement(source, "ScaleOffset").text = "1"
                ET.SubElement(source, "ScaleRatio").text = "0"
            core = dict(xSize=str(samples), ySize=str(samples))
            ET.SubElement(source, "SrcRect", xOff=str(pad), yOff=str(pad), **core)
            ET.SubElement(source, "DstRect", xOff=str((x-west)*samples),
                          yOff=str((north-y)*samples), **core)
    path = root / ("coverage.vrt" if coverage else "terrain.vrt")
    ET.ElementTree(vrt).write(path, encoding="utf-8", xml_declaration=True)
    return path


def warp(path, shape=(ROWS, COLS), transform=TRANSFORM, crs=CRS):
    data = np.empty(shape, dtype="float32")
    with rio.open(path) as src:
        bounds = transform_bounds(crs, src.crs, *rio.transform.array_bounds(*shape, transform),
                                  densify_pts=100)
        if not (src.bounds.left <= bounds[0] and src.bounds.bottom <= bounds[1]
                and src.bounds.right >= bounds[2] and src.bounds.top >= bounds[3]):
            raise ValueError("Mosaic does not cover target rectangle")
        reproject(rio.band(src, 1), data, dst_transform=transform, dst_crs=crs,
                  src_nodata=src.nodata, dst_nodata=src.nodata,
                  resampling=Resampling.average, num_threads=2, warp_mem_limit=256)
    return data


def write_grid(path, data, description, *, coverage=False):
    temporary = path.with_suffix(".tmp.tif")
    with rio.open(temporary, "w", driver="GTiff", height=ROWS, width=COLS,
                  dtype="float32", count=1, crs=CRS, transform=TRANSFORM,
                  nodata=None if coverage else NODATA, tiled=True,
                  compress="deflate", predictor=3) as dst:
        dst.write(data, 1)
        dst.set_band_description(1, description)
        dst.set_band_unit(1, "1" if coverage else "m")
        dst.update_tags(source="USGS 3DEP 1/3 arc-second", resampling="GDAL average",
                        horizontal_datum="NAD83", hydrologically_conditioned="no")
        if not coverage:
            dst.update_tags(vertical_datum="NAVD88")
    with rio.open(temporary) as check:
        if (check.crs != CRS or check.transform != TRANSFORM or
                not np.array_equal(check.read(1), data)):
            raise ValueError(f"Failed GeoTIFF round trip for {path.name}")
    temporary.replace(path)
    return digest(path)


def summarize(dem, coverage):
    valid = dem != NODATA
    if (not valid.any() or not np.isfinite(dem).all() or not np.isfinite(coverage).all()
            or not np.array_equal(coverage > 0, valid)
            or coverage.min() < 0 or coverage.max() > 1):
        raise ValueError("Inconsistent elevations and source coverage")
    values = dem[valid]
    return dict(cells=dem.size, missing=int((~valid).sum()),
                partial_support=int((valid & (coverage < 1 - 1e-6)).sum()),
                zero=int((values == 0).sum()), below_zero=int((values < 0).sum()),
                min_m=float(values.min()), max_m=float(values.max()),
                mean_m=float(values.mean(dtype=np.float64)))


def mask_summary(path, dem, coverage):
    with rio.open(path) as mask:
        if mask.crs != CRS or mask.transform != TRANSFORM or mask.shape != (ROWS, COLS):
            raise ValueError("Mask does not match Delaware grid")
        active = mask.read(1, masked=True).filled(0) > 0
    return dict(mask=path.name, sha256=digest(path),
                **summarize(dem[active], coverage[active]))


def build(root, namelists, mask=None):
    for path in namelists:
        verify_grid(path)
    report = dict(crs=CRS, vertical_datum="NAVD88", units="m", extent="outer edges",
                  bounds_wsen=rio.transform.array_bounds(ROWS, COLS, TRANSFORM),
                  rows=ROWS, cols=COLS, resolution_m=DX, gdal=rio.__gdal_version__,
                  rasterio=rio.__version__, numpy=np.__version__,
                  namelists={p.name: digest(p) for p in namelists},
                  sources_sha256=digest(root / "sources.json"), metadata=check_sources(root))
    print("Source and grid checks passed. Warping native tiles.", flush=True)
    dem = warp(mosaic(root))
    coverage = warp(mosaic(root, coverage=True))
    report["full_grid"] = summarize(dem, coverage)
    if mask:
        report["active"] = mask_summary(mask, dem, coverage)
    report["sha256"] = {
        DEM: write_grid(root / DEM, dem, "Unconditioned elevation, NAVD88 (m)"),
        COVERAGE: write_grid(root / COVERAGE, coverage, "Fraction of valid source support",
                             coverage=True)
    }
    (root / "terrain.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report["full_grid"]))
    if mask:
        print(json.dumps(report["active"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Directory prepared by fetch_3dep.py")
    parser.add_argument("--namelist", action="append", type=Path, required=True,
                        help="Archived Delaware.INPUT.* file, repeat to verify additional cases")
    parser.add_argument("--mask", type=Path, help="Optional co-registered positive-valued mask")
    args = parser.parse_args()
    build(args.root, args.namelist, args.mask)

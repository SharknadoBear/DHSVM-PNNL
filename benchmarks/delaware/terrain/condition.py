"""Build a provisional multi-outlet D8 benchmark network on Delaware's 90 m grid."""

import argparse
import heapq
import json
import math
from pathlib import Path

import numpy as np
import rasterio as rio
from scipy import ndimage

from build_dem import CRS, COLS, DEM, DX, NODATA, ROWS, TRANSFORM
from fetch_3dep import digest


# Clockwise from SW in row-down coordinates, matching DHSVM/sourcecode/globals.c.
DIRECTIONS = ((1, -1), (1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1))
D8 = np.array([8, 4, 2, 1, 128, 64, 32, 16, 0], dtype="uint8")
CELL_KM2 = DX * DX * 1e-6
FLOOR = 0.00001


def condition(dem, active, outlets):
    """Priority-flood from seaward outlets only. Raise flats by a Float32-safe increment."""
    if not outlets.any() or (outlets & ~active).any():
        raise ValueError("Missing or invalid outlet cells")
    if np.any(~np.isfinite(dem[active])) or np.any(dem[active] == NODATA):
        raise ValueError("Resolve missing elevations before conditioning")
    padded = np.pad(np.asarray(dem, np.float32), 1)
    pending = np.pad(active & ~outlets, 1)
    unseen = memoryview(pending.ravel())
    heights = memoryview(padded.ravel())
    width = padded.shape[1]
    offsets = tuple(dy * width + dx for dy, dx in DIRECTIONS)
    queue = []
    for i in np.flatnonzero(np.pad(outlets, 1)).tolist():
        # Avoid zero elevations. SlopeAspect.c treats 0 as outside this mask.
        heights[i] = max(FLOOR, heights[i])
        heapq.heappush(queue, (heights[i], i))
    while queue:
        level, i = heapq.heappop(queue)
        above = level + max(FLOOR, level * 1.2e-7)
        for offset in offsets:
            neighbor = i + offset
            if unseen[neighbor]:
                unseen[neighbor] = False
                if heights[neighbor] < above:
                    heights[neighbor] = above
                heapq.heappush(queue, (heights[neighbor], neighbor))
    if pending.any():
        raise ValueError("At least one disconnected component lacks a seaward outlet")
    return np.where(active, padded[1:-1, 1:-1], NODATA).astype(np.float32)


def directions(z, active, outlets):
    """Recompute D8 on the actual Float32 model surface using DHSVM's tie order."""
    rows, cols = active.shape
    padded = np.pad(np.where(active, z, np.inf), 1, constant_values=np.inf)
    grade = np.zeros_like(z, dtype="float32")
    codes = np.full(z.shape, 8, dtype=np.uint8)
    for i, (dy, dx) in enumerate(DIRECTIONS):
        difference = z - padded[1+dy:1+dy+rows, 1+dx:1+dx+cols]
        if dy and dx:
            # sqrt promotes the division to double before assignment to float in C.
            slope = (difference.astype(np.float64) / math.sqrt(2 * DX**2)).astype("float32")
        else:
            slope = difference / DX
        update = (slope > grade) & active
        codes[update] = i
        grade[update] = slope[update]
    if np.any((codes == 8) & active & ~outlets):
        raise ValueError("Conditioned DEM has an interior sink")
    codes[outlets] = 8  # terminal channel cells use the reach graph
    offsets = np.array([dy * cols + dx for dy, dx in DIRECTIONS] + [0], dtype="int32")
    downstream = np.arange(z.size, dtype="int32") + offsets[codes.ravel()]
    upstream = np.flatnonzero(active.ravel())
    topological = upstream[np.argsort(z.ravel()[upstream])[::-1]].astype("int32")
    return codes.ravel(), downstream, topological


def accumulate(active, outlets, downstream, topological):
    area = active.ravel().astype("int32")
    count = memoryview(area)
    target = memoryview(downstream)
    for cell in memoryview(topological):
        dest = target[cell]
        if dest != cell:
            count[dest] += count[cell]
    if area[outlets.ravel()].sum() != active.sum():
        raise ValueError("D8 graph does not conserve drainage area")
    return area


def first_channel(channel, downstream, topological):
    """Trace the impervious drainage destination by a downstream-first pass."""
    drains = np.full(channel.size, -1, dtype="int32")
    result, target, reaches = memoryview(drains), memoryview(downstream), memoryview(channel)
    for cell in memoryview(topological[::-1]):
        result[cell] = cell if reaches[cell] else result[target[cell]]
    if np.any(drains[topological] < 0) or not channel[drains[topological]].all():
        raise ValueError("Impervious routing failed to reach a channel")
    return drains


def seaward_exits(dem, active):
    """Open only the part of the mask edge bordering Atlantic-connected water."""
    structure = np.ones((3, 3), bool)
    if (dem[active] == NODATA).any():
        raise ValueError("Missing terrain within the model mask")
    # The SE corner of this particular rectangular domain lies offshore.
    labels, _ = ndimage.label((dem <= 0) & ~active, structure)
    ocean_id = labels[-1, -1]
    if not ocean_id:
        raise ValueError("Expected open ocean in SE corner")
    sea = labels == ocean_id
    coast = active & (dem <= 0) & ndimage.binary_dilation(sea, structure)
    # Retain separate ocean outlets along the WBD margin, one per occupied
    # 900 m block. This avoids making every 90 m ocean pixel a headwater.
    rows, cols = np.nonzero(coast)
    block = (rows // 10) * active.shape[1] + cols // 10
    distance = (rows % 10 - 4.5)**2 + (cols % 10 - 4.5)**2
    order = np.lexsort((distance, block))
    _, starts = np.unique(block[order], return_index=True)
    ids = order[starts]
    exits = np.zeros(active.shape, bool)
    exits[rows[ids], cols[ids]] = True
    return exits


def load_grid(path):
    with rio.open(path) as src:
        if src.shape != (ROWS, COLS) or src.transform != TRANSFORM or src.crs != CRS:
            raise ValueError(f"Grid mismatch for {path}")
        return src.read(1)


def save_grid(path, values, nodata, description):
    with rio.open(path, "w", driver="GTiff", width=COLS, height=ROWS,
                  crs=CRS, transform=TRANSFORM, dtype=values.dtype, count=1,
                  nodata=nodata, compress="deflate", tiled=True) as out:
        out.write(values.reshape(ROWS, COLS), 1)
        out.set_band_description(1, description)


def prepare(root, mask):
    raw = load_grid(root / DEM)
    active = load_grid(mask) > 0
    outlets = seaward_exits(raw, active)
    print(f"Processing {active.sum():,} cells, {outlets.sum():,} ocean exits", flush=True)
    z = condition(raw, active, outlets)
    codes, downstream, order = directions(z, active, outlets)
    counts = accumulate(active, outlets, downstream, order)
    if not (z[active] > 0).all():
        raise ValueError("Nonpositive active terrain")
    delta = z[active] - raw[active]
    results = root / "network"
    results.mkdir(exist_ok=True)
    binary = results / "dem_filled002.bin"
    z.astype("<f4").tofile(binary)
    if not np.array_equal(np.fromfile(binary, "<f4"), z.ravel()):
        raise ValueError("Elevation file round trip failed")
    save_grid(results / "flow_direction.tif", np.where(active.ravel(), D8[codes], 255),
              255, "D8, east=1 clockwise powers of 2, ocean outlet=0")
    save_grid(results / "accumulation.tif", counts, 0, "Contributing cells including self")
    report = dict(dem_sha256=digest(root / DEM), mask_sha256=digest(mask),
                  filled_sha256=digest(binary), active=int(active.sum()),
                  outlet_count=int(outlets.sum()), outlet_area_km2=counts[outlets.ravel()].sum()*CELL_KM2,
                  largest_outlet_km2=counts[outlets.ravel()].max()*CELL_KM2,
                  raised=int((delta > 0).sum()), raised_over_1m=int((delta > 1).sum()),
                  mean_fill_m=float(np.mean(delta, dtype=np.float64)), max_fill_m=float(delta.max()),
                  min_m=float(z[active].min()), max_m=float(z[active].max()))
    (results / "conditioning.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--mask", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.root, args.mask)

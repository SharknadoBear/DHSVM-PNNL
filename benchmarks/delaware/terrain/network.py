"""Construct provisional DHSVM reaches, drainage links and station records."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from rasterio.warp import transform
from scipy.spatial import cKDTree

from build_dem import COLS, CRS, DX, NORTH, ROWS, WEST
from condition import CELL_KM2, D8, accumulate, directions, first_channel, load_grid, save_grid
from fetch_3dep import digest


AREA_THRESHOLD = 2.0  # km²
SNAP_M = 450.0
CLASS_FILE = Path(__file__).resolve().parents[3] / "TestCase/Chiwawa/input/stream.class.dat"
STATE = "Channel.State.04.01.2012.00.00.00"


def snap_sites(sites, channel, counts):
    """Snap by proximity alone. Reserve reported drainage area for independent QA."""
    indices = np.flatnonzero(channel)
    xy = np.column_stack((WEST + (indices % COLS + 0.5)*DX,
                          NORTH - (indices // COLS + 0.5)*DX))
    tree = cKDTree(xy)
    chosen = {}
    with sites.open(encoding="utf-8-sig", newline="") as file:
        for site in csv.DictReader(file):
            if site["datum"] != "NAD83":
                raise ValueError(f"Unexpected station datum at {site['site_no']}")
            x, y = transform("EPSG:4269", CRS, [float(site["longitude"])], [float(site["latitude"])])
            point = [x[0], y[0]]
            candidates = np.array(tree.query_ball_point(point, SNAP_M), dtype=int)
            if not candidates.size:
                raise ValueError(f"No stream within {SNAP_M:g} m of {site['site_no']}")
            distances = np.linalg.norm(xy[candidates] - point, axis=1)
            selection = np.lexsort((indices[candidates], distances))[0]
            index = int(indices[candidates[selection]])
            if index in chosen:
                raise ValueError("Two stations share a cell, check the snap manually")
            modeled = counts[index] * CELL_KM2
            observed = float(site["drainage_km2"])
            chosen[index] = dict(
                site_no=site["site_no"], record_name="USGS_" + site["site_no"],
                river=site["river"], row=index // COLS, col=index % COLS,
                distance_m=round(distances[selection], 2), modeled_km2=round(modeled, 4),
                reported_km2=round(observed, 4),
                difference_pct=round(100 * (modeled / observed - 1), 3))
    return chosen


def split_reaches(channel, target, counts, gauges):
    """Split at confluences and immediately downstream of each gauge."""
    cells = np.flatnonzero(channel)
    nonterminal = cells[cells != target[cells]]
    if not channel[target[cells]].all():
        raise ValueError("Broken stream continuity")
    donors = np.bincount(target[nonterminal], minlength=channel.size)
    starts = channel & (donors != 1)
    for gauge in gauges:
        if gauge != target[gauge]:
            starts[target[gauge]] = True
    heads = np.flatnonzero(starts)
    # Area strictly increases between successive stream cells.
    heads = heads[np.argsort(counts[heads], kind="stable")]
    if len(heads) > np.iinfo(np.uint16).max:
        raise ValueError("DHSVM SegmentID capacity exceeded")
    ids = np.zeros(channel.size, dtype="uint16")
    tails = []
    for rid, cell in enumerate(heads, 1):
        while True:
            ids[cell] = rid
            dest = target[cell]
            if cell == dest or starts[dest]:
                tails.append(cell)
                break
            cell = dest
    tails = np.array(tails)
    if np.any((ids > 0) != channel):
        raise ValueError("Incomplete stream coverage")
    links = ids[target[tails]].astype(int)
    links[target[tails] == tails] = 0
    orders = np.ones(len(heads), dtype=int)
    for rid, dest in enumerate(links, 1):
        if dest:
            if dest <= rid:
                raise ValueError("Downstream reach is not later in topological order")
            orders[dest-1] = max(orders[dest-1], orders[rid-1] + 1)
    if set(orders) != set(range(1, orders.max()+1)):
        raise ValueError("Gap in DHSVM stream orders")
    for cell, info in gauges.items():
        info["segment_id"] = int(ids[cell])
        if tails[ids[cell]-1] != cell:
            raise ValueError("Gauge must terminate its stream segment")
    return ids, heads, tails, links, orders


def write_reaches(directory, z, soil, counts, codes, target, gauges, segments):
    ids, heads, tails, links, orders = segments
    cells = np.flatnonzero(ids)
    labels = ids[cells].astype(int) - 1
    code = codes[cells]
    length = np.where((code != 8) & (code % 2 == 0), DX * math.sqrt(2), DX)
    # The terminal element extends from its center to the ocean-side boundary.
    length[code == 8] = DX / 2
    azimuth = np.array([225, 180, 135, 90, 45, 0, 315, 270, 0])[code]
    total = np.bincount(labels, weights=length)
    slope = np.maximum((z[heads] - z[target[tails]]) / total, 0.00001)
    area = np.bincount(labels, weights=counts[cells]) / np.bincount(labels) * CELL_KM2
    # Match the effective if / elif cutoffs in channelclass.py and the
    # example widths in TestCase/Chiwawa. Parameters remain uncalibrated.
    band = np.searchsorted([0.002, 0.1], slope)
    size = np.searchsorted([1, 10, 20, 30, 40], area)
    classes = 1 + 6*band + size
    widths = (size + 2) * np.array([0.03, 0.05, 0.10])[band]
    if not np.all(np.isfinite(soil[cells]) & (soil[cells] > 0)):
        raise ValueError("Missing channel soil depths")
    write_classes(directory)
    with (directory / "stream.network.dat").open("w", newline="\n") as net, \
            (directory / STATE).open("w", newline="\n") as initial:
        net.write("# ID Order Slope Length_m Class DownstreamID SaveFlag Name\n")
        for i, tail in enumerate(tails):
            suffix = f' SAVE "{gauges[tail]["record_name"]}"' if tail in gauges else ""
            net.write(f"{i+1} {orders[i]} {slope[i]:.9f} {total[i]:.5f} "
                      f"{classes[i]} {links[i]}{suffix}\n")
            initial.write(f"{i+1} 0.0\n")
    with (directory / "stream.map.dat").open("w", newline="\n") as grid:
        grid.write("# Col Row SegmentID Length_m CutHeight_m CutWidth_m Azimuth_deg\n")
        np.savetxt(grid, np.column_stack((cells % COLS, cells // COLS, ids[cells], length,
                                          0.95 * soil[cells], widths[labels], azimuth)),
                   fmt="%d %d %d %.5f %.6f %.4f %.1f")
    with (directory / "station_crosswalk.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(next(iter(gauges.values()))))
        writer.writeheader()
        writer.writerows(gauges.values())
    with (directory / "outlets.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["segment_id", "row", "col", "contributing_cells", "area_km2"])
        for i in np.flatnonzero(links == 0):
            cell = tails[i]
            writer.writerow([i+1, cell // COLS, cell % COLS, counts[cell],
                             f"{counts[cell] * CELL_KM2:.4f}"])
    save_grid(directory / "segments.tif", ids, 0, "DHSVM reach ID")


def write_classes(directory):
    table = CLASS_FILE.read_text(encoding="ascii").rstrip() + "\n"
    (directory / "stream.class.dat").write_text(table, encoding="ascii", newline="\n")


def write_routes(path, active, drains):
    with path.open("w", newline="\n") as file:
        sources = np.flatnonzero(active)
        for i in range(0, len(sources), 100000):
            src = sources[i:i+100000]
            dest = drains[src]
            np.savetxt(file, np.column_stack((src // COLS, src % COLS,
                                              dest // COLS, dest % COLS)), fmt="%d")


def run(root, mask, sites, depth):
    directory = root / "network"
    state = json.loads((directory / "conditioning.json").read_text())
    binary = directory / "dem_filled002.bin"
    if digest(binary) != state["filled_sha256"] or digest(mask) != state["mask_sha256"]:
        raise ValueError("Re-run condition.py after changing the model domain")
    z = np.fromfile(binary, "<f4").reshape(ROWS, COLS)
    active = load_grid(mask) > 0
    d8 = load_grid(directory / "flow_direction.tif")
    outlets = d8 == 0
    codes, downstream, order = directions(z, active, outlets)
    if not np.array_equal(D8[codes[active.ravel()]], d8[active]):
        raise ValueError("D8 mismatch after loading the model DEM")
    counts = accumulate(active, outlets, downstream, order)
    if not np.array_equal(counts, load_grid(directory / "accumulation.tif").ravel()):
        raise ValueError("Accumulation mismatch")
    channel = (counts * CELL_KM2 >= AREA_THRESHOLD) | outlets.ravel()
    gauges = snap_sites(sites, channel, counts)
    segments = split_reaches(channel, downstream, counts, gauges)
    _, heads, tails, links, orders = segments
    if counts[tails[links == 0]].sum() != active.sum():
        raise ValueError("Network loses drainage area")
    soils = np.fromfile(depth, "<f4").reshape(ROWS, COLS)
    write_reaches(directory, z.ravel(), soils.ravel(), counts, codes, downstream,
                  gauges, segments)
    drains = first_channel(channel, downstream, order)
    write_routes(directory / "surface.routing.txt", active, drains)
    outputs = ["stream.class.dat", "stream.map.dat", "stream.network.dat", STATE,
               "surface.routing.txt", "station_crosswalk.csv", "outlets.csv", "segments.tif"]
    report = dict(channel_cells=int(channel.sum()), active=int(active.sum()),
                  reaches=len(heads), orders=int(orders.max()), outlets=int((links == 0).sum()),
                  outlet_cells_total=int(counts[tails[links == 0]].sum()),
                  source_area_km2=AREA_THRESHOLD, snap_radius_m=SNAP_M, gauges=len(gauges),
                  mask_sha256=digest(mask), soil_depth_sha256=digest(depth),
                  sites_sha256=digest(sites), dem_sha256=digest(binary),
                  sha256={name: digest(directory / name) for name in outputs})
    (directory / "network.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--mask", type=Path, required=True)
    parser.add_argument("--sites", type=Path, required=True)
    parser.add_argument("--soil-depth", type=Path, required=True)
    args = parser.parse_args()
    run(args.root, args.mask, args.sites, args.soil_depth)

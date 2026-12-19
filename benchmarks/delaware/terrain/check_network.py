"""Independently read back the serialized DHSVM inputs and verify drainage."""

import argparse
import csv
import json
import shlex
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation, label

from build_dem import COLS, COVERAGE, DEM, NODATA, ROWS, mask_summary
from condition import CELL_KM2, load_grid
from network import STATE


def require(test, message):
    if not test:
        raise ValueError(message)


def check(root, mask, depth):
    directory = root / "network"
    active = load_grid(mask) > 0
    terrain = load_grid(root / DEM)
    coverage = mask_summary(mask, terrain, load_grid(root / COVERAGE))
    (root / "final_mask_coverage.json").write_text(json.dumps(coverage, indent=2) + "\n")
    require(coverage["missing"] == 0, "Missing active source elevations")
    z = np.fromfile(directory / "dem_filled002.bin", "<f4").reshape(active.shape)
    f = load_grid(directory / "flow_direction.tif")
    area = load_grid(directory / "accumulation.tif")
    ids = load_grid(directory / "segments.tif")
    outlets = f == 0
    require(np.array_equal(active, f != 255), "Invalid flow mask")
    require(np.all(np.isfinite(z[active]) & (z[active] > 0) & (z[active] >= terrain[active]))
            and np.all(z[~active] == NODATA), "Invalid model elevations")
    connected, _ = label((terrain <= 0) & ~active, structure=np.ones((3, 3)))
    border = binary_dilation(connected == connected[-1, -1], structure=np.ones((3, 3)))
    require(np.all(border[outlets] & (ids[outlets] > 0)), "Inland or unchanneled outlet")

    # The channel classes, network IDs, orders and downstream links are positive
    # except for the zero downstream ID of a terminal reach.
    classes = np.loadtxt(directory / "stream.class.dat")
    records = [shlex.split(line, comments=True) for line in
               (directory / "stream.network.dat").read_text().splitlines()]
    records = [r for r in records if r]
    net = np.array([r[:6] for r in records], dtype=float)
    rid, orders, bands, dest = net[:, [0, 1, 4, 5]].astype(int).T
    expected = np.arange(1, len(rid)+1)
    nonterminal = dest > 0
    require(np.array_equal(rid, expected) and len(rid) <= 65535, "Invalid reach ID")
    require(np.all(net[:, :5] > 0) and np.isfinite(net).all(), "Invalid channel parameter")
    require(np.isin(bands, classes[:, 0]).all() and np.all(classes[:, 1:4] > 0), "Bad class")
    require(np.isin(dest, np.arange(len(rid)+1)).all() and
            np.all(orders[dest[nonterminal]-1] > orders[nonterminal]) and
            set(orders) == set(range(1, orders.max()+1)), "Non-topological reach order")
    require(set(ids[outlets]) == set(rid[~nonterminal]), "Terminal IDs disagree")
    initial = np.loadtxt(directory / STATE)
    require(np.array_equal(initial[:, 0], rid) and np.all(initial[:, 1] == 0), "Bad cold start")

    channelmap = np.loadtxt(directory / "stream.map.dat")
    col, row, mapped = channelmap[:, :3].astype(int).T
    require(np.array_equal(row*COLS + col, np.flatnonzero(ids))
            and np.array_equal(ids[row, col], mapped)
            and np.array_equal(np.unique(mapped), rid), "Missing or duplicate channel mapping")
    soil = np.fromfile(depth, "<f4").reshape(active.shape)
    require(np.allclose(channelmap[:, 4], 0.95 * soil[row, col], atol=1e-6, rtol=0),
            "Cut-depth mismatch")
    lengths = np.bincount(mapped, weights=channelmap[:, 3])[1:]
    require(np.allclose(lengths, net[:, 3], atol=1e-5, rtol=1e-7), "Length mismatch")
    with (directory / "station_crosswalk.csv").open(newline="") as file:
        gauges = list(csv.DictReader(file))
    saved = {r[7]: int(r[0]) for r in records if len(r) == 8 and r[6] == "SAVE"}
    require(len(saved) == len(gauges), "SAVE count mismatch")
    for g in gauges:
        row, col = int(g["row"]), int(g["col"])
        require(saved[g["record_name"]] == ids[row, col] == int(g["segment_id"])
                and abs(float(g["modeled_km2"]) - area[row, col]*CELL_KM2) <= 0.0001,
                "Gauge mismatch")

    # Serial InitNetwork.c expects exactly this active-cell row/column order.
    routes = np.loadtxt(directory / "surface.routing.txt", dtype=np.int32)
    row, col, ty, tx = routes.T
    require(np.array_equal(row * COLS + col, np.flatnonzero(active))
            and np.all((tx >= 0) & (tx < COLS) & (ty >= 0) & (ty < ROWS))
            and (ids[ty, tx] > 0).all(), "Invalid surface links")
    receptor = np.full(active.shape, -1, dtype=np.int32)
    receptor[row, col] = ty*COLS + tx
    require(np.array_equal(receptor[ids > 0], np.flatnonzero(ids)), "Channel must drain to self")
    # Strict descent precludes cycles. Every non-channel cell must use the
    # same first channel as the next cell along the D8 path.
    directions = [(0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1), (-1, 0), (-1, 1)]
    contributions = active.astype("int32")
    for i, (dy, dx) in enumerate(directions):
        a, b = np.nonzero(f == 2**i)
        c, d = a+dy, b+dx
        require(np.all(active[c, d] & (z[a, b] > z[c, d])), "Bad downhill direction")
        require(np.all((ids[a, b] > 0) | (receptor[a, b] == receptor[c, d])), "Bypassed channel")
        contributions[c, d] += area[a, b]
        different = (ids[a, b] > 0) & (ids[a, b] != ids[c, d])
        require(np.array_equal(dest[ids[a[different], b[different]]-1], ids[c[different], d[different]]),
                "Cell and reach graphs disagree")
    require(np.array_equal(contributions, area) and area[outlets].sum() == active.sum(),
            "Drainage area inconsistency")
    result = dict(active=int(active.sum()), outlet_cells=int(outlets.sum()),
                  inland_outlets=0, reach_count=len(rid), saved_records=len(saved),
                  max_abs_area_difference_pct=max(abs(float(g["difference_pct"])) for g in gauges))
    (directory / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--mask", type=Path, required=True)
    parser.add_argument("--soil-depth", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(check(args.root, args.mask, args.soil_depth)))

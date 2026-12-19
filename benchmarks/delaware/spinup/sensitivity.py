"""Create an independent wet start and compare saved Delaware spin-up states."""

import argparse
import hashlib
import json
import re
import shutil
from datetime import datetime
from pathlib import Path

import numpy as np

START = "04.01.2012.00.00.00"
END = "04.01.2013.00.00.00"
BANDS = {"Soil": 10, "Snow": 8, "Interception": 5}
AREA = 90.0**2
ICE_HEAT = 2100.0e3  # J m^-3 C^-1, DHSVM constants.h
FILL = 0.10
CHANNEL_FRACTION = 0.05
FRESH_SWE = 0.020
HIGH = 800.0
SEA_LEVEL = 5.0


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def files(directory, stamp):
    datetime.strptime(stamp, "%m.%d.%Y.%H.%M.%S")
    names = {name: directory / f"{name}.State.{stamp}.bin" for name in BANDS}
    names["Channel"] = directory / f"Channel.State.{stamp}"
    return names


def raster(path, dtype, n, bands=1, mode="r"):
    if path.stat().st_size != bands * n * np.dtype(dtype).itemsize:
        raise ValueError(f"Wrong byte count for {path}")
    shape = (bands, n) if bands > 1 else (n,)
    return np.memmap(path, dtype=dtype, mode=mode, shape=shape)


def table(deck, key, count):
    values = np.zeros((count + 1, 3), dtype=np.float32)
    seen = set()
    for key_id, raw in re.findall(r"(?im)^" + key + r"\s+(\d+)\s*=(.*)$", deck):
        i = int(key_id)
        if i in seen or len(raw.split()) != 3:
            raise ValueError(f"Unexpected {key} row {i}")
        seen.add(i)
        values[i] = list(map(float, raw.split()))
    if seen != set(range(1, count + 1)) or not np.isfinite(values).all():
        raise ValueError(f"Incomplete {key}")
    return values


def load_reaches(data):
    types = {}
    for line in (data / "stream.class.dat").read_text().splitlines():
        row = line.partition("#")[0].split()
        if row:
            width, bank = map(float, row[1:3])
            if not (width > 0 and bank > 0):
                raise ValueError("Nonpositive channel width or depth")
            types[int(row[0])] = width * bank
    reaches = {}
    for line in (data / "stream.network.dat").read_text().splitlines():
        row = line.partition("#")[0].split()
        if row:
            reach = int(row[0])
            capacity = float(row[3]) * types[int(row[4])]
            if reach in reaches or not 0 < reach <= 65535 or not 0 < capacity < np.inf:
                raise ValueError(f"Invalid channel ID or geometry for reach {reach}")
            reaches[reach] = capacity
    if not reaches:
        raise ValueError("Empty channel network")
    return reaches


def channel_state(path, network):
    rows = {}
    for line in path.read_text(encoding="ascii").splitlines():
        key, raw = line.split()
        reach, value = int(key), np.float32(raw)
        if reach in rows or not np.isfinite(value) or value < 0:
            raise ValueError(f"Invalid channel state at {key}")
        rows[reach] = value
    if rows.keys() != network.keys():
        raise ValueError(f"Channel ID set mismatch for {path}")
    return np.array([rows[k] for k in network], dtype=np.float64)


def cut_geometry(path, nx, active, depths):
    """Length-weighted height and summed cut footprint for road-free channel cells."""
    x, y, length, height, width = np.loadtxt(path, usecols=(0, 1, 3, 4, 5), ndmin=2).T
    ids = (y * nx + x).astype(np.int64)
    cells, inverse = np.unique(ids, return_inverse=True)
    idx = np.searchsorted(active, cells)
    if np.any(idx >= active.size) or np.any(active[idx] != cells):
        raise ValueError("Channel cut outside mask")
    if np.any(length <= 0) or np.any(width < 0) or np.any(height < 0):
        raise ValueError("Invalid cut geometry")
    soil = depths[idx[inverse]]
    height = np.where(height > soil, .95 * soil, height)
    area = np.bincount(inverse, weights=length * width)
    bank = np.bincount(inverse, weights=length * height) / np.bincount(inverse, weights=length)
    if not np.isfinite(area + bank).all() or np.any(area > AREA):
        raise ValueError("Channel cut exceeds pixel area")
    return idx, area, bank


class Grid:
    def __init__(self, root):
        data = root / "input"
        deck = (root / "spinup.in").read_text(encoding="latin-1")
        fields = {}
        for raw in deck.splitlines():
            key, sep, value = raw.partition("#")[0].partition("=")
            if sep:
                fields[" ".join(key.lower().split())] = value.strip()
        self.nx = int(fields["number of columns"])
        self.n = int(fields["number of rows"]) * self.nx
        if (float(fields["grid spacing"]) != 90 or fields["model start"] != "04/01/2012-00"
                or float(fields["max surface snow layer depth"]) < FRESH_SWE):
            raise ValueError("Expected the 90 m Delaware cold-start deck")
        self.lapse = float(fields["temperature lapse rate"])
        mask = raster(data / "mask.bin", "u1", self.n)
        if not np.isin(mask, [0, 1]).all() or not mask.any():
            raise ValueError("Invalid binary mask")
        self.cells = np.flatnonzero(mask)
        self.soil = raster(data / "soilclass.bin", "u1", self.n)[self.cells]
        self.veg = raster(data / "veg.bin", "u1", self.n)[self.cells]
        if not (1 <= self.soil.min() <= self.soil.max() <= 38
                and 1 <= self.veg.min() <= self.veg.max() <= 15):
            raise ValueError("Active class out of range")
        self.depth = raster(data / "soildepth.bin", "<f4", self.n)[self.cells]
        self.elev = raster(data / "dem_filled002.bin", "<f4", self.n)[self.cells]
        self.fc = table(deck, r"Field\s+Capacity", 38)
        self.por = table(deck, "Porosity", 38)
        wp = table(deck, r"Wilting\s+Point", 38)
        self.roots = table(deck, r"Root\s+Zone\s+Depths", 15).astype(np.float64)
        layers = [sum(fields[f"{kind} present {i}"].upper() == "TRUE"
                      for kind in ("overstory", "understory")) for i in range(1, 16)]
        self.layers = np.array([0] + layers, dtype=np.uint8)[self.veg]
        used = np.unique(self.soil)
        if (np.any(self.por[used] <= self.fc[used]) or np.any(self.por[used] > 1)
                or np.any(self.fc[used] < wp[used, 2, None])
                or np.any(self.depth <= self.roots.sum(axis=1)[self.veg])
                or not np.isfinite(self.depth + self.elev).all()):
            raise ValueError("Invalid profile depth or moisture limits")
        self.network = load_reaches(data)
        self.cut = cut_geometry(data / "stream.map.dat", self.nx, self.cells, self.depth)

    def layer_volumes(self):
        """Equivalent soil volume after the channel cuts in CutBankGeometry.c."""
        idx, area, bank = self.cut
        top = np.zeros(len(self.cells), dtype=np.float64)
        for i in range(4):
            dz = self.roots[self.veg, i] if i < 3 else self.depth - top
            volume = dz * AREA
            volume[idx] -= area * np.clip(bank - top[idx], 0, dz[idx])
            if np.any(volume <= 0):
                raise ValueError("Nonpositive soil volume")
            yield volume
            top += dz


def perturb(grid, paths):
    soil = raster(paths["Soil"], "<f4", grid.n, BANDS["Soil"], "r+")
    snow = raster(paths["Snow"], "<f4", grid.n, BANDS["Snow"], "r+")
    cells = grid.cells
    for layer in range(4):
        col = min(layer, 2)
        initial = soil[layer, cells]
        capacity = grid.por[grid.soil, col]
        if not np.array_equal(initial, grid.fc[grid.soil, col]):
            raise ValueError("Expected field-capacity ordinary soil")
        wet = initial + FILL * (capacity - initial)
        if np.any(wet >= capacity) or np.any(wet <= initial):
            raise ValueError("Moisture perturbation outside hydraulic bounds")
        soil[layer, cells] = wet
    if any(snow[i, cells].any() for i in range(BANDS["Snow"])):
        raise ValueError("Expected snow-free ordinary state")
    temperature = SEA_LEVEL + grid.lapse * grid.elev
    selected = (grid.elev >= HIGH) & (temperature < 0) & (grid.veg != 1)
    high = cells[selected]
    if not len(high):
        raise ValueError("No eligible high-elevation cells")
    # HasSnow, LastSnow, Swq, PackWater, TPack, SurfWater, TSurf, ColdContent.
    # Fresh dry snow fits in the surface layer. The deeper pack is empty.
    snow[0, high] = 1
    snow[2, high] = FRESH_SWE
    snow[6, high] = temperature[selected]
    snow[7, high] = ICE_HEAT * snow[2, high] * snow[6, high]
    soil[4, high] = 0.0  # soil surface in contact with the snow
    soil.flush()
    snow.flush()
    if channel_state(paths["Channel"], grid.network).any():
        raise ValueError("Expected zero ordinary channel storage")
    with paths["Channel"].open("w", encoding="ascii", newline="\n") as out:
        for reach, capacity in grid.network.items():
            print(reach, format(CHANNEL_FRACTION * capacity, ".9g"), file=out)
    return int(high.size)


def summary(a, b, weight=1.0):
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Nonfinite restart value")
    a, b = a.astype(np.float64), b.astype(np.float64)
    delta = b - a
    return dict(ordinary_m3=float(np.sum(a * weight)), wet_m3=float(np.sum(b * weight)),
                delta_m3=float(np.sum(delta * weight)), abs_delta_m3=float(np.sum(np.abs(delta) * weight)),
                changed=int(np.count_nonzero(delta)), max_abs_native=float(np.max(np.abs(delta), initial=0)))


def differences(grid, ordinary, wet):
    cells = grid.cells
    pairs = {name: [raster(p[name], "<f4", grid.n, count) for p in (ordinary, wet)]
             for name, count in BANDS.items()}
    components = {}
    for i, volume in enumerate(grid.layer_volumes()):
        components[f"soil{i}"] = summary(*(a[i, cells] for a in pairs["Soil"]), volume)
    components["surface"] = summary(*(a[9, cells] for a in pairs["Soil"]), AREA)
    components["swe"] = summary(*(a[2, cells] for a in pairs["Snow"]), AREA)
    for band in range(4):
        eligible = cells[grid.layers > band % 2]
        name = ("rain" if band < 2 else "snow") + str(band % 2)
        components["intercepted_" + name] = summary(
            *(a[band, eligible] for a in pairs["Interception"]), AREA)
    components["channel"] = summary(*(channel_state(p["Channel"], grid.network)
                                       for p in (ordinary, wet)))
    total = {key: sum(part[key] for part in components.values())
             for key in ("ordinary_m3", "wet_m3", "delta_m3", "abs_delta_m3")}
    total["delta_mm"] = 1000 * total["delta_m3"] / (len(cells) * AREA)
    total["abs_delta_mm"] = 1000 * total["abs_delta_m3"] / (len(cells) * AREA)
    return dict(active_cells=len(cells), channel_reaches=len(grid.network),
                components=components, saved_water=total)


def hashes(paths):
    return {name: digest(path) for name, path in paths.items()}


def generate(base, output):
    base, output = base.resolve(), output.resolve()
    if base == output or base in output.parents or output.exists():
        raise ValueError("Choose a new sensitivity directory outside the ordinary case")
    grid = Grid(base)
    ordinary = files(base / "state", START)
    before = hashes(ordinary)
    paths = files(output / "state", START)
    (output / "state").mkdir(parents=True)
    for name, path in ordinary.items():
        shutil.copyfile(path, paths[name])
    snowy = perturb(grid, paths)
    report = differences(grid, ordinary, paths)
    if before != hashes(ordinary):
        raise ValueError("Ordinary states changed during generation")
    report.update(stamp=START, ordinary_sha256=before, wet_sha256=hashes(paths),
                  deck_sha256=digest(base / "spinup.in"), mask_sha256=digest(base / "input/mask.bin"),
                  pore_fraction=FILL, channel_fraction=CHANNEL_FRACTION, snow_cells=snowy,
                  snow_swe_m=FRESH_SWE, elevation_min_m=HIGH, lapse_c_per_m=grid.lapse,
                  synthetic_sea_level_c=SEA_LEVEL)
    return report


def compare(base, ordinary, wet, stamp, initial):
    grid = Grid(base)
    a, b = files(ordinary, stamp), files(wet, stamp)
    report = differences(grid, a, b)
    report.update(stamp=stamp, ordinary_sha256=hashes(a), wet_sha256=hashes(b),
                  deck_sha256=digest(base / "spinup.in"), mask_sha256=digest(base / "input/mask.bin"))
    if initial:
        prior = json.loads(initial.read_text())
        if (prior["stamp"] != START or prior["mask_sha256"] != report["mask_sha256"]
                or prior["deck_sha256"] != report["deck_sha256"]):
            raise ValueError("Initial sensitivity manifest does not match this case")
        for key in ["saved_water", *report["components"]]:
            end = report[key] if key == "saved_water" else report["components"][key]
            start = prior[key] if key == "saved_water" else prior["components"][key]
            end["fraction_of_initial_abs_delta"] = (
                end["abs_delta_m3"] / start["abs_delta_m3"] if start["abs_delta_m3"] else None)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    create = commands.add_parser("generate")
    create.add_argument("base", type=Path)
    create.add_argument("output", type=Path, help="new output directory")
    score = commands.add_parser("compare")
    score.add_argument("base", type=Path)
    score.add_argument("ordinary", type=Path, help="ordinary saved-state directory")
    score.add_argument("wet", type=Path, help="wet saved-state directory")
    score.add_argument("output", type=Path, help="new endpoint report JSON")
    score.add_argument("--stamp", default=END)
    score.add_argument("--initial", type=Path, help="initial differences.json")
    args = parser.parse_args()
    if args.mode == "generate":
        report = generate(args.base, args.output)
        path = args.output / "differences.json"
    else:
        report = compare(args.base, args.ordinary, args.wet, args.stamp, args.initial)
        path = args.output
    with path.open("x", encoding="utf-8") as dest:
        json.dump(report, dest, indent=2, allow_nan=False)
        dest.write("\n")
    print(path, report["saved_water"])


if __name__ == "__main__":
    main()

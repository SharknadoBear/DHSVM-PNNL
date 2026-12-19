"""Fit an experimental uint8 partition cost map from unweighted 2012 pilots.

Usage: python3 train.py mask.bin veg.bin new_output pilot1 [pilot2 ...]
Each pilot supplies run.log and RankTimings.csv. Only the vertical phase
enters the fit. The resulting map controls partitioning, never physics.
"""
import argparse
import csv
from datetime import datetime, timedelta
import hashlib
import io
import json
from pathlib import Path
import re

import numpy as np

SHAPE = (4681, 1931)
RIDGE = 0.0025
DAMPING = 0.5
SCALE, LOWER, UPPER = 100, 50, 200
HEADER = "rank,step_init,vertical,subsurface,channel,surface,output".split(",")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def period(log, deck):
    """Check actual daily PrintDate output and any declared model boundaries."""
    if re.search(r"^\s*TILE_COST\b", log, re.M):
        raise ValueError("weighted pilot cannot train its own cost map")
    days = [datetime.strptime(d, "%m/%d/%Y-%H:%M:%S") for d in
            re.findall(r"^[ \t]*(\d{2}/\d{2}/\d{4}-\d{2}:\d{2}:\d{2})[ \t]*$", log, re.M)]
    settings = {}
    for line in (deck + "\n" + log).splitlines():
        key, sep, value = line.split("#", 1)[0].partition("=")
        key = key.strip().lower()
        if sep and key in ("model start", "model end", "decomposition", "gradient", "stream temperature"):
            value = value.strip().upper()
            if settings.setdefault(key, value) != value:
                raise ValueError(f"inconsistent {key}")
    for key, required in (("decomposition", "BALANCED"), ("gradient", "TOPOGRAPHY"),
                          ("stream temperature", "FALSE")):
        if settings.get(key, required) != required:
            raise ValueError(f"need unweighted, unsynchronized vertical timings ({key}={required})")
    declared = []
    for key in ("model start", "model end"):
        if key in settings:
            declared.append(datetime.strptime(settings[key], "%m/%d/%Y-%H"))
    if len(declared) == 1 or not (days or declared):
        raise ValueError("need daily log dates or both Model Start and Model End for a 2012 pilot")
    start, end = declared if declared else (min(days), max(days))
    if (start.year != 2012 or end.year != 2012 or start > end
            or any(not start <= d <= end for d in days)):
        raise ValueError("only 2012 pilot dates are allowed")
    steps = re.findall(r"^DHSVM_WALL steps=(\d+)\b", log, re.M)
    if steps:
        if len(steps) != 1 or not 1 <= int(steps[0]) <= 366 * 8:
            raise ValueError("invalid or repeated pilot wall clock")
        last = start + timedelta(hours=3 * (int(steps[0]) - 1))
        if last.year != 2012 or (declared and end != last) or (days and max(days) > last):
            raise ValueError("pilot step count inconsistent with 2012 dates")
    return dict(first_date=start.date().isoformat(), last_date=end.date().isoformat(),
                steps=int(steps[0]) if steps else None)


def observations(directory, mask, veg, classes):
    raw = (directory / "run.log").read_bytes()
    timing = (directory / "RankTimings.csv").read_bytes()
    deck = directory / "run.in"
    log = raw.decode("utf-8", errors="replace").replace("\r", "")
    config = deck.read_bytes() if deck.exists() else b""
    info = period(log, config.decode("utf-8", errors="replace"))
    tiles = {}
    for line in log.splitlines():
        if line.split(maxsplit=1)[:1] != ["TILE"]:
            continue
        rank, x0, y0, x1, y1, active = map(int, line.split()[1:])
        if rank in tiles:
            raise ValueError(f"duplicate TILE rank {rank}")
        tiles[rank] = (x0, y0, x1, y1, active)
    n = len(tiles)
    if n < 1 or sorted(tiles) != list(range(n)):
        raise ValueError("expected contiguous TILE ranks starting at 0")
    values = {}
    reader = csv.DictReader(io.StringIO(timing.decode("utf-8-sig")))
    if reader.fieldnames != HEADER:
        raise ValueError(f"expected RankTimings.csv header {','.join(HEADER)}")
    for row in reader:
        if None in row or None in row.values():
            raise ValueError("malformed timing row")
        rank, seconds = int(row["rank"]), float(row["vertical"])
        if rank in values or not np.isfinite(seconds) or seconds <= 0:
            raise ValueError(f"duplicate rank or invalid vertical seconds for {rank}")
        values[rank] = seconds
    if values.keys() != tiles.keys():
        raise ValueError("timing and TILE rank sets differ")
    vertical = np.array([values[r] for r in range(n)])
    counts = np.empty((n, len(classes)), dtype=np.int64)
    seen = np.zeros(mask.shape, dtype=bool)
    ny, nx = mask.shape
    for rank, (x0, y0, x1, y1, active) in tiles.items():
        if not (0 <= x0 < x1 <= nx and 0 <= y0 < y1 <= ny):
            raise ValueError(f"bad bounds for TILE {rank}")
        rect = np.s_[y0:y1, x0:x1]
        if seen[rect].any():
            raise ValueError(f"overlap at TILE {rank}")
        seen[rect] = True
        counts[rank] = np.bincount(veg[rect][mask[rect]], minlength=256)[classes]
        if active <= 0 or active != counts[rank].sum():
            raise ValueError(f"active count mismatch for TILE {rank}")
    if not seen.all():
        raise ValueError("TILE coverage gap")
    info.update(name=directory.name, ranks=n, log_sha256=digest(raw),
                rank_timings_sha256=digest(timing), vertical_sum_s=float(vertical.sum()),
                vertical_max_over_mean=float(vertical.max() / vertical.mean()))
    if config:
        info["run_in_sha256"] = digest(config)
    return counts, vertical, info


def train(mask_path, veg_path, outdir, pilots, shape=SHAPE, ridge=RIDGE, damping=DAMPING):
    if not pilots or len({p.resolve() for p in pilots}) != len(pilots):
        raise ValueError("supply one or more distinct pilot directories")
    if not (np.isfinite(ridge) and ridge > 0 and 0 <= damping <= 1):
        raise ValueError("ridge must be positive and damping in [0,1]")
    if len(shape) != 2 or min(shape) < 1:
        raise ValueError("expected positive NY NX")
    mask_raw, veg_raw = mask_path.read_bytes(), veg_path.read_bytes()
    m = np.frombuffer(mask_raw, np.uint8).reshape(shape)
    veg = np.frombuffer(veg_raw, np.uint8).reshape(shape)
    if m.max() != 1:
        raise ValueError("expected nonempty binary mask")
    mask = m.astype(bool)
    areas = np.bincount(veg[mask], minlength=256)
    if areas[0]:
        raise ValueError("active vegetation classes must be positive")
    classes = np.flatnonzero(areas)
    active = int(mask.sum())
    shares = areas[classes] / active

    # Normalize each pilot independently. A longer pilot or a run with more
    # ranks must not dominate. Within a pilot each active cell has equal weight.
    designs, targets, weights, runs = [], [], [], []
    for directory in pilots:
        counts, times, info = observations(directory, mask, veg, classes)
        fraction = counts.sum(axis=1) / active
        designs.append(counts / counts.sum(axis=1, keepdims=True))
        targets.append((times / times.sum()) / fraction)
        weights.append(fraction / len(pilots))
        runs.append(info)

    # Fit deviations from unit cost. Centering enforces a cell-weighted
    # basin mean of one before clipping, even for collinear mixtures.
    x, y, w = np.vstack(designs), np.concatenate(targets), np.concatenate(weights)
    z = x - shares
    delta = np.linalg.solve(z.T @ (w[:, None] * z) + ridge * np.eye(len(classes)),
                            z.T @ (w * (y - 1)))
    relative = 1 + (delta - shares @ delta)
    capped = np.clip(SCALE * (1 + (1 - damping) * (relative - 1)), LOWER, UPPER)
    integer = np.floor(capped + 0.5).astype(np.uint8)
    lut = np.zeros(256, dtype=np.uint8)
    lut[classes] = integer
    cost = np.where(mask, lut[veg], np.uint8(0))

    def rmse(predicted):
        return float(np.sqrt(w @ ((y - predicted) ** 2)))

    manifest = {
        "schema": "dhsvm_delaware_cost_v1", "training_year": 2012, "phase": "vertical",
        "shape": list(shape), "active_cells": active, "dtype": "uint8", "order": "row-major",
        "mask_sha256": digest(mask_raw), "veg_sha256": digest(veg_raw),
        "cost_sha256": digest(cost), "pilots": runs,
        "ridge": ridge, "damping": damping, "unit_cost": SCALE, "bounds": [LOWER, UPPER],
        "weights": {str(k): int(lut[k]) for k in classes},
        "class_counts": {str(k): int(areas[k]) for k in classes},
        "fitted_vertical_relative": {str(k): float(t) for k, t in zip(classes, relative)},
        "diagnostics": {
            "observations": len(y), "centered_design_rank": int(np.linalg.matrix_rank(z)),
            "training_rmse_uniform": rmse(1), "training_rmse_fit": rmse(x @ relative),
            "training_rmse_cost": rmse((x @ integer) / (shares @ integer)),
            "sum_integer_cost": int(cost.sum()),
        },
    }
    text = json.dumps(manifest, indent=2, allow_nan=False) + "\n"
    outdir.mkdir(parents=True, exist_ok=False)
    with (outdir / "cost.bin").open("xb") as stream:
        stream.write(cost)
    with (outdir / "manifest.json").open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(text)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mask", type=Path)
    parser.add_argument("veg", type=Path)
    parser.add_argument("outdir", type=Path, help="new directory for cost.bin and manifest.json")
    parser.add_argument("pilots", type=Path, nargs="+")
    parser.add_argument("--shape", nargs=2, type=int, default=SHAPE, metavar=("NY", "NX"))
    parser.add_argument("--ridge", type=float, default=RIDGE, help="positive penalty toward unit vertical cost")
    parser.add_argument("--damping", type=float, default=DAMPING, help="fraction shrunk to uniform after fit (0..1)")
    args = parser.parse_args()
    try:
        result = train(args.mask, args.veg, args.outdir, args.pilots, args.shape, args.ridge, args.damping)
        print(f"DHSVM_COST cells={result['active_cells']} pilots={len(args.pilots)} "
              f"sha256={result['cost_sha256']}")
    except (OSError, ValueError, csv.Error, np.linalg.LinAlgError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

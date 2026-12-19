"""Diagnose Delaware channel travel times and daily lag without changing scores.

Use a static02.tgz or the extracted input/ directory and a validate.py report
containing budgets.csv and usgs/. Prints only aggregate diagnostics.
"""
import argparse
import csv
import datetime as dt
import io
from pathlib import Path
import tarfile

import numpy as np

NY, NX = 4681, 1931
ACTIVE = 4116905
STEPS = 365
START = dt.date(2013, 4, 1)
LAG_DAYS = 20


def load_files(source):
    names = {"mask.bin", "stream.class.dat", "stream.network.dat",
             "stream.map.dat", "surface.routing.txt"}
    if source.is_dir():
        return {k: (source / k).read_bytes() for k in names}
    # Read only the requested members, never extract paths from the archive.
    data = {}
    with tarfile.open(source, "r|gz", bufsize=2**20) as archive:
        for member in archive:
            name = member.name.removeprefix("./").removeprefix("input/")
            if member.isfile() and name in names:
                data[name] = archive.extractfile(member).read()
            if data.keys() == names:
                break
    if data.keys() != names:
        raise ValueError("Incomplete static inputs")
    return data


def network(data):
    classes = np.loadtxt(io.BytesIO(data["stream.class.dat"]))
    raw = data["stream.network.dat"]
    net = np.loadtxt(io.BytesIO(raw), usecols=range(6))
    gauges = {line.split('"')[1].removeprefix("USGS_"): int(line.split()[0])
              for line in raw.decode("ascii").splitlines() if "SAVE" in line}
    ids, _, slope, length, category, outlet = net.T
    if (len(gauges) != 9 or not np.array_equal(ids, np.arange(1, 8944))
            or not np.array_equal(classes[:, 0], np.arange(1, 19))
            or np.any((outlet != 0) & (outlet <= ids)) or np.any(outlet > ids.size)
            or np.count_nonzero(outlet == 0) != 378 or np.any(slope <= 0)):
        raise ValueError("Expected topologically numbered Delaware channels")
    width, depth, roughness = classes[category.astype(int) - 1, 1:4].T
    # channel_routing_parameters uses a fixed 75% of bank height.
    velocity = slope**.5 * (.75 * depth)**(2 / 3) / roughness
    tau_days = length / velocity / 86400
    nominal_m3 = np.sum(length * width * depth)
    floor = slope <= 1e-5
    print(f"Nominal rectangular bankfull volume {nominal_m3:,.0f} m³")
    print(f"Reaches at slope floor {floor.sum():,} of {len(ids):,}, "
          f"{length[floor].sum() / 1000:,.2f} of {length.sum() / 1000:,.2f} km")
    return gauges, outlet.astype(int), tau_days, floor


def channel_counts(data):
    """Count grid cells entering each first channel via the packaged routing map."""
    active = np.flatnonzero(np.frombuffer(data["mask.bin"], "u1"))
    cells = np.loadtxt(io.BytesIO(data["stream.map.dat"]), dtype="i4", usecols=(0, 1, 2))
    x, y, reach = cells.T
    grid = np.zeros(NY * NX, dtype="i4")
    grid[y * NX + x] = reach
    sy, sx, dy, dx = np.loadtxt(io.BytesIO(data["surface.routing.txt"]), dtype="i4").T
    first = grid[dy * NX + dx]
    if (active.size != ACTIVE or not np.array_equal(sy * NX + sx, active)
            or np.count_nonzero(grid) != len(cells) or first.min() < 1 or first.max() > 8943):
        raise ValueError("Expected complete, ordered links to Delaware stream cells")
    return np.bincount(first, minlength=8944)


def times(target, outlet, tau, floor, counts):
    """Weight each channel path by the number of cells draining to its head reach."""
    inside = np.zeros(len(tau) + 1, dtype=bool)
    inside[target] = True
    travel = np.zeros_like(inside, dtype=float)
    flat = np.zeros_like(travel)
    for rid in range(target, 0, -1):
        dest = outlet[rid - 1]
        inside[rid] |= inside[dest]
        if inside[rid]:
            travel[rid] = tau[rid - 1] + travel[dest]
            flat[rid] = floor[rid - 1] * tau[rid - 1] + flat[dest]
    n = counts[inside].sum()
    return n * .0081, np.dot(travel, counts) / n, np.dot(flat, counts) / n


def lag(rows):
    dates = [START + dt.timedelta(days=i) for i in range(STEPS)]
    rows = sorted(rows, key=lambda row: row["date"])
    if [dt.date.fromisoformat(row["date"]) for row in rows] != dates:
        raise ValueError("This diagnostic requires all 365 shared civil days")
    obs, sim = (np.array([float(row[key]) for row in rows])
                for key in ("observed_m3s", "simulated_m3s"))
    correlations = {}
    for offset in range(-LAG_DAYS, LAG_DAYS + 1):
        left, right = max(0, -offset), min(STEPS, STEPS - offset)
        correlations[offset] = np.corrcoef(obs[left:right], sim[left + offset:right + offset])[0, 1]
    if not np.isfinite(list(correlations.values())).all():
        raise ValueError("Undefined correlation")
    best = max(correlations, key=correlations.get)
    return correlations[0], best, correlations[best]


def records(path, run):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return [r for r in csv.DictReader(src) if r["run"] == run]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="static02.tgz or unpacked input/ directory")
    parser.add_argument("report", type=Path, help="Annual validation directory")
    parser.add_argument("--run", default="reference")
    args = parser.parse_args()
    data = load_files(args.inputs)
    gauges, outlet, tau, floor = network(data)
    counts = channel_counts(data)
    budget, = records(args.report / "budgets.csv", args.run)
    print(f"Annual change in channel storage {float(budget['delta_channel_m3']):,.0f} m³")
    pairs = records(args.report / "usgs/matched_daily.csv", args.run)
    scores = records(args.report / "usgs/scores.csv", args.run)
    if {row["site_no"] for row in scores} != gauges.keys() or len(scores) != 9:
        raise ValueError("Gauge inventory mismatch")
    print("USGS      reach    area_km2    tau_d  floor_d  r_zero  lag_d   r_lag")
    for score in scores:
        site = score["site_no"]
        rid = gauges[site]
        area, travel, floor_days = times(rid, outlet, tau, floor, counts)
        zero, days, best = lag([row for row in pairs if row["site_no"] == site])
        if not np.isclose(zero, float(score["pearson_r"]), rtol=0, atol=1e-12):
            raise ValueError("Zero-lag score mismatch")
        print(f"{site}  {rid:5d}  {area:10.3f}  {travel:7.3f}  {floor_days:7.3f}"
              f"  {zero:6.3f}  {days:+5d}  {best:6.3f}")


if __name__ == "__main__":
    main()

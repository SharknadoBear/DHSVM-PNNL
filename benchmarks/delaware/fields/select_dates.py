"""Pick four diagnostic times using forcing alone, before observing any run."""
import argparse
import csv
from pathlib import Path
import numpy as np


def select(folder):
    with (folder / "stations.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    y, x = zip(*[(int(row["y"]), int(row["x"])) for row in rows])
    with np.load(folder / "delaware_daily.npz") as data:
        dates = data["dates"].astype("datetime64[D]")
        fields = data["daily"][:, y, x, :].astype(np.float64)
    wanted = np.arange(np.datetime64("2013-04-01"), np.datetime64("2014-04-01"))
    indices = np.flatnonzero((dates >= wanted[0]) & (dates <= wanted[-1]))
    if not np.array_equal(dates[indices], wanted) or not np.isfinite(fields[indices]).all():
        raise ValueError("missing dates or drivers")
    rain = fields[:, :, 0].mean(axis=1)
    tmean = fields[:, :, 1:3].mean(axis=2)
    cold = (fields[:, :, 0] * (tmean < 0)).mean(axis=1)
    prior = np.convolve(rain, np.ones(14), mode="full")[:len(rain)]
    warm = indices[tmean[indices].mean(axis=1) > 10]
    picks = {"wet": warm[rain[warm].argmax()], "dry": warm[prior[warm].argmin()],
             "snow": indices[cold[indices].argmax()], "end": indices[-1]}
    if len(set(picks.values())) != 4 or cold[picks["snow"]] <= 0:
        raise ValueError("insufficient distinct events")
    return [(name, str(dates[i]).replace("-", "") + "21", rain[i], prior[i], cold[i])
            for name, i in picks.items()]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weather", type=Path)
    rows = select(parser.parse_args().weather)
    print("condition,timestamp,precip_mm,trailing14_mm,cold_precip_mm")
    for row in rows:
        print(*row, sep=",")
    print("DHSVM_SNAPSHOTS=" + ",".join(sorted(r[1] for r in rows)))

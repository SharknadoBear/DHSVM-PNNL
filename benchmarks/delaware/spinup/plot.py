"""Draw the two-panel Delaware sensitivity figure using Matplotlib.

    python plot.py /data/figures/spin-up-sensitivity

The optional --tables directory follows the format produced by reproduce.py.
"""

import argparse
import csv
from datetime import datetime, timedelta
from pathlib import Path

import matplotlib as mpl
from matplotlib import dates, ticker
from matplotlib.figure import Figure

from reproduce import TABLES, v

NAVY, GREY, GRID = "#182e43", "#486173", "#dbe4ea"
TEAL, RUST = "#00796f", "#bd4818"


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def plot(tables):
    stores = read(tables / "storage-sensitivity.csv")
    rows = [r for r in read(tables / "start-sensitivity.csv") if r["run"] == "wet"]
    steps = [int(r["step"]) for r in stores]
    if (steps != [1, *range(8, 2 * v.STEPS + 1, 8)] or len(rows) != 9
            or {r["site_no"] for r in rows} != set(v.SITES)):
        raise ValueError("Expected two years of storage and nine wet-start reaches")
    # A budget timestamp marks the start of the step. Storage is its end state.
    times = [datetime.fromisoformat(r["timestamp"]) + v.DT for r in stores]
    storage = [float(r["delta_all_mm"]) for r in stores]
    rows.sort(key=lambda row: -float(row["signed_volume_pct"]))
    volumes = [float(r["signed_volume_pct"]) for r in rows]
    screen = 100 * v.GATES["annual_volume"]
    if min(storage) <= 0 or min(volumes) <= 0:
        raise ValueError("Logarithmic axes require positive wet-minus-ordinary differences")

    fig = Figure(figsize=(14, 7.25), facecolor="white")
    fig.text(.046, .922, "Initial water storage still affected streamflow after one year of spin-up",
             fontsize=20, weight="bold", color=NAVY)
    fig.text(.046, .868, "Reconstructed Delaware watershed   ·   PNNL DHSVM on 512 ranks"
             "   ·   Wetter start compared with the ordinary cold start", color=GREY, fontsize=11.4)
    left = fig.add_axes([.065, .233, .382, .473])
    right = fig.add_axes([.637, .233, .313, .473])
    for axis in (left, right):
        axis.spines[:].set_visible(False)
        axis.tick_params(axis="both", which="both", colors=GREY, labelsize=10, length=0, pad=7)
        axis.set_axisbelow(True)

    fig.text(.046, .783, "a   Extra water held in the basin", color=NAVY, weight="bold", fontsize=13.5)
    fig.text(.046, .742, "Land and channel storage difference, in mm of basin depth", color=GREY, fontsize=10.2)
    left.set_yscale("log")
    left.set_yticks([1, 2, 5, 10, 20, 40], labels=["1", "2", "5", "10", "20", "40"])
    left.set_ylim(.69, 69)
    left.set_xlim(times[0] - timedelta(days=6), times[-1] + timedelta(days=6))
    left.axvspan(v.START, times[-1], color="#edf6f5", zorder=-1)
    left.axvline(v.START, color=GREY, lw=1, ls=(0, (3, 3)))
    left.grid(axis="y", color=GRID, lw=.8)
    left.plot(times, storage, lw=2, color=TEAL)
    left.set_xticks([datetime(2012, 4, 1), datetime(2012, 10, 1), v.START,
                     datetime(2013, 10, 1), times[-1]])
    left.xaxis.set_major_formatter(dates.DateFormatter("%b %Y"))
    for fraction, label in ((.25, "Spin-up"), (.75, "Evaluation")):
        left.text(fraction, .942, label, ha="center", transform=left.transAxes,
                  fontsize=10, weight="bold", color=GREY)
    for i, xy, align in ((0, (0, 15), "left"), (365, (7, 12), "left"), (-1, (-6, 11), "right")):
        point = (times[i], storage[i])
        left.plot(*point, marker="o", ms=7, color=TEAL, mec="white", mew=1)
        left.annotate(f"{storage[i]:.2f} mm", point, xytext=xy, textcoords="offset points",
                      color=TEAL, ha=align, weight="bold", fontsize=10.5)

    fig.text(.516, .783, "b   Change in evaluation-year discharge", color=NAVY, weight="bold", fontsize=13.5)
    fig.text(.516, .742, "Annual volume difference at each reach, relative to the ordinary run",
             color=GREY, fontsize=10.2)
    right.set_xscale("log")
    right.set_xlim(screen * .77, max(volumes) * 2.35)
    right.set_ylim(8.55, -1.04)
    right.set_xticks([.01, .02, .05, .1, .2, .5], labels=["0.01%", "0.02%", "0.05%", "0.1%", "0.2%", "0.5%"])
    right.xaxis.set_minor_locator(ticker.NullLocator())
    right.grid(axis="x", color=GRID, lw=.8)
    right.axvline(screen, lw=1.3, color=NAVY, ls=(0, (3, 2)))
    right.annotate(f"{screen:g}% volume screen", (screen, -.74), xytext=(6, 0),
                   textcoords="offset points", color=NAVY, fontsize=9.6, va="center")
    names = {**v.SITES, "01467081": "S. Branch Pennsauken", "01463500": "Delaware at Trenton"}
    right.set_yticks(range(9), [names[r["site_no"]] for r in rows], color=NAVY)
    for i, value in enumerate(volumes):
        right.hlines(i, screen, value, color=RUST, lw=1.8)
        right.scatter(value, i, s=50, color=RUST, zorder=3)
        right.annotate(f"+{value:.3f}%", (value, i), xytext=(8, 0), textcoords="offset points",
                       color=RUST, weight="bold", fontsize=10, va="center")
    fig.text(.046, .109, f"After one year, {storage[365]:.2f} mm of extra storage remained. "
             f"The annual volume difference exceeded the {screen:g}% screen at "
             f"{sum(x > screen for x in volumes)} of 9 reaches.", color=NAVY, weight="bold", fontsize=11.1)
    fig.text(.046, .06, "The wetter start added soil water, snow and channel storage. "
             "Storage starts after the first three-hour step. Both panels use logarithmic scales.",
             color=GREY, fontsize=9.9)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output", type=Path, help="Output path without extension")
    parser.add_argument("--tables", type=Path, default=TABLES)
    args = parser.parse_args()
    with mpl.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42}):
        fig = plot(args.tables)
        args.output.parent.mkdir(exist_ok=True, parents=True)
        for extension in (".pdf", ".png"):
            fig.savefig(args.output.with_suffix(extension), dpi=220)


if __name__ == "__main__":
    main()

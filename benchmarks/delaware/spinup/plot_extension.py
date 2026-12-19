"""Compare one- and three-year Delaware spin-up sensitivity with Matplotlib.

    python plot_extension.py /data/figures/spin-up-extension

Pass --tables and --extended to use two other reproduce.py output folders.
Both must describe the common 2012–14 window, with 2013–14 for evaluation.
"""

import argparse
import csv
from datetime import datetime, timedelta
import math
from pathlib import Path

import matplotlib as mpl
from matplotlib import dates, ticker
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from reproduce import TABLES, v

NAVY, GREY, GRID = "#182e43", "#486173", "#dbe4ea"
STYLES = (("#bd4818", "o", "1 year"), ("#00796f", "D", "3 years"))
NAMES = {**v.SITES, "01467081": "S. Branch Pennsauken", "01463500": "Delaware at Trenton"}
BEGIN = v.START - v.STEPS * v.DT
END = v.START + v.STEPS * v.DT
STEPS = [1, *range(8, 2 * v.STEPS + 1, 8)]
TIMES = [BEGIN + k * v.DT for k in STEPS]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src))


def load(root):
    stores = read(root / "storage-sensitivity.csv")
    flows = [r for r in read(root / "start-sensitivity.csv") if r["run"] == "wet"]
    if ([int(r["step"]) for r in stores] != STEPS
            or [datetime.fromisoformat(r["timestamp"]) + v.DT for r in stores] != TIMES):
        raise ValueError(f"{root}: expected interval-end storage for April 2012 to March 2014")
    if (len(flows) != len(NAMES) or {r["site_no"] for r in flows} != set(NAMES)
            or any(int(r["steps"]) != v.STEPS for r in flows)):
        raise ValueError(f"{root}: expected all nine wet-start gauges and the full evaluation year")
    storage = [float(r["delta_all_mm"]) for r in stores]
    sites = {r["site_no"]: (float(r["signed_volume_pct"]), float(r["max_error_pct_of_peak"]))
             for r in flows}
    if (not all(map(math.isfinite, storage))
            or any(not math.isfinite(a) or not 0 <= b < math.inf for a, b in sites.values())):
        raise ValueError(f"{root}: invalid storage or flow difference")
    return storage, sites


def gauges(ax, sites, pairs, metric, limit):
    """Signed volume and absolute peak-normalized error share a linear central band."""
    values = [[row[site][metric] for site in sites] for row in pairs]
    low, high = min(map(min, values)), max(map(max, values))
    signed = metric == 0
    ax.set_xscale("symlog", linthresh=limit, linscale=.85)
    ax.set_xlim(min(-1.2 * limit, 1.35 * low) if signed else -.13 * limit, max(2 * limit, 1.35 * high))
    ax.set_ylim(len(sites)-.5, -.5)
    ax.axvspan(-limit if signed else 0, limit, color="#edf3f6")
    ticks = [0]
    for sign in ([-1, 1] if signed else [1]):
        ax.axvline(sign*limit, color=NAVY, ls=(0, (3, 2)), lw=1.1)
        t = limit
        while t < abs(ax.get_xlim()[int(sign > 0)]):
            ticks.append(sign*t)
            t *= 10
    ax.set_xticks(ticks, [f"{x:g}%".replace("-", "−") for x in ticks])
    ax.xaxis.set_minor_locator(ticker.NullLocator())
    ax.set_yticks(range(len(sites)), [NAMES[s] if signed else "" for s in sites], color=NAVY)
    ax.grid(axis="y", color=GRID, lw=.75)
    ax.axvline(0, color="#98aebc", lw=.8)
    for i, (a, b) in enumerate(zip(*values)):
        ax.plot([a, b], [i-.09, i+.09], lw=1.5, color="#99acb8", zorder=2)
    counts = []
    for j, (series, (color, marker, _)) in enumerate(zip(values, STYLES)):
        ax.scatter(series, [i + (2*j-1)*.09 for i in range(len(sites))], marker=marker,
                   s=42, facecolors=[color if abs(x) > limit else "white" for x in series],
                   lw=1.5, edgecolor=color, zorder=3)
        counts.append(sum(abs(x) > limit for x in series))
    return counts


def plot(tables=TABLES, extended=TABLES / "extended"):
    storage, pairs = zip(load(tables), load(extended))
    sites = sorted(NAMES, key=lambda s: -abs(pairs[0][s][0]))
    fig = Figure(figsize=(15.6, 8.2), facecolor="white")
    fig.text(.042, .929, "Delaware streamflow sensitivity to one or three years of spin-up",
             color=NAVY, fontsize=20, weight="bold")
    fig.text(.042, .877, "Reconstructed watershed   ·   Wet start minus ordinary start within each pair"
             "   ·   Evaluation from 1 April 2013 through 31 March 2014", color=GREY, fontsize=11.4)
    handles = [Line2D([], [], color=color, marker=marker, ms=7.2, lw=2, label=label + " of spin-up")
               for color, marker, label in STYLES]
    handles.append(Line2D([], [], marker="o", color=NAVY, ls="", mfc="white", mew=1.5, ms=7,
                          label="Open symbols fall within limits in b and c"))
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.04, .823), ncol=3,
               fontsize=11, frameon=False, labelcolor=NAVY, borderaxespad=0)
    axes = [fig.add_axes([x, .258, w, .398]) for x, w in ((.062, .31), (.516, .197), (.764, .191))]
    volume, peak = 100 * v.GATES["annual_volume"], 100 * v.GATES["synchronous_peak"]
    titles = [(.042, "a   Basin water storage", "Land and channel difference in mm of basin depth"),
              (.507, "b   Annual flow volume", f"Change from ordinary  ·  ±{volume:g}% limit"),
              (.754, "c   Largest 3-hour difference", f"Absolute, as % of annual peak  ·  {peak:g}% limit")]
    for ax, (x, title, note) in zip(axes, titles):
        ax.spines[:].set_visible(False)
        ax.tick_params(axis="both", which="both", colors=GREY, labelsize=10, length=0, pad=7)
        ax.set_axisbelow(True)
        fig.text(x, .752, title, color=NAVY, weight="bold", fontsize=13.2)
        fig.text(x, .715, note, color=GREY, fontsize=10.2)
    left = axes[0]
    left.set_yscale("symlog", linthresh=.1, linscale=.75)
    low, high = min(map(min, storage)), max(map(max, storage))
    left.set_ylim(min(-.035, low*1.5), max(.15, 2*high))
    ticks = [x for x in (-40, -10, -2, -.5, -.1, 0, .1, .5, 2, 10, 40)
             if left.get_ylim()[0] < x < left.get_ylim()[1]]
    left.set_yticks(ticks, [f"{x:g}".replace("-", "−") for x in ticks])
    left.grid(axis="y", color=GRID, lw=.8)
    left.axvspan(v.START, END, color="#fbf6ec", zorder=-1)
    left.axvline(v.START, color=GREY, lw=1.1, ls=(0, (3, 3)))
    left.set_xlim(BEGIN - timedelta(days=14), END + timedelta(days=14))
    left.set_xticks([BEGIN, datetime(2012, 10, 1), v.START, datetime(2013, 10, 1), END])
    left.xaxis.set_major_formatter(dates.DateFormatter("%b %Y"))
    for x, label in ((.25, "Final spin-up year"), (.75, "Evaluation year")):
        left.text(x, 1.027, label, transform=left.transAxes, color=GREY, ha="center", fontsize=10)
    for series, (color, marker, _) in zip(storage, STYLES):
        left.plot(TIMES, series, color=color, lw=1.9, marker=marker, ms=7, mec="white", mew=.8,
                  markevery=[0, TIMES.index(v.START), len(TIMES)-1])
    start = [s[TIMES.index(v.START)] for s in storage]
    count_v = gauges(axes[1], sites, pairs, 0, volume)
    count_p = gauges(axes[2], sites, pairs, 1, peak)
    fig.text(.042, .165, f"Storage on 1 April 2013    {start[0]:+.3g} mm  /  {start[1]:+.3g} mm",
             color=NAVY, fontsize=10.8, weight="bold")
    for x, counts in ((.507, count_v), (.754, count_p)):
        fig.text(x, .165, f"Outside limits    {counts[0]} of 9  /  {counts[1]} of 9",
                 color=NAVY, fontsize=10.8, weight="bold")
    fig.text(.042, .104, "Values shown as 1 year / 3 years. The longer pair started in April 2010 and reloaded"
             " in April 2012. Both pairs then ran continuously through March 2014.", color=GREY, fontsize=10.2)
    fig.text(.042, .056, "Storage is sampled at interval end. Gauge comparisons use the ordinary run’s annual"
             " volume and peak. Difference scales are linear near zero and logarithmic elsewhere.", color=GREY, fontsize=10.2)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output", type=Path, help="Figure path without extension")
    parser.add_argument("--tables", type=Path, default=TABLES)
    parser.add_argument("--extended", type=Path, default=TABLES / "extended")
    args = parser.parse_args()
    with mpl.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42}):
        fig = plot(args.tables, args.extended)
        args.output.parent.mkdir(exist_ok=True, parents=True)
        for suffix in (".pdf", ".png"):
            fig.savefig(args.output.with_suffix(suffix), dpi=220)


if __name__ == "__main__":
    main()

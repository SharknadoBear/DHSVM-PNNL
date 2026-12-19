r"""Plot matched daily USGS discharge and reconstructed Delaware DHSVM simulations.

Example from this directory
    python hydrographs.py /data/checks/usgs /data/figures/delaware.pdf \
        --run reference "PNNL" --run tile16 "Balanced, 16 ranks"

Requires Matplotlib. Only matched_daily.csv and scores.csv from validate.py's
usgs directory are read. Repeat --run for each simulation in display order.
Omitting --run plots the reference alone. Each panel uses its own linear
discharge scale. Gaps are days excluded from the comparison, never zero flow.
"""

import argparse
import csv
from datetime import date, timedelta
import math
from pathlib import Path

import matplotlib as mpl
from matplotlib import dates, ticker
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.textpath import TextPath

SITES = {
    "01463500": ("Delaware River", "Trenton, NJ"),
    "01474500": ("Schuylkill River", "Philadelphia, PA"),
    "01465798": ("Poquessing Creek", "Grant Avenue, Philadelphia, PA"),
    "01467048": ("Pennypack Creek", "Lower Rhawn Street, Philadelphia, PA"),
    "01467081": ("South Branch Pennsauken Creek", "Cherry Hill, NJ"),
    "01467087": ("Frankford Creek", "Castor Avenue, Philadelphia, PA"),
    "01467150": ("Cooper River", "Haddonfield, NJ"),
    "01477000": ("Chester Creek", "near Chester, PA"),
    "01481500": ("Brandywine Creek", "Wilmington, DE"),
}
INK, MUTED, GRID = "#172e44", "#4b6073", "#dde4ea"
COLORS = ("#c75013", "#007d89", "#7e58a2", "#386fbd", "#967317")
DASHES = ("-", (0, (4, 2)), (0, (1.2, 1.5)), (0, (5, 2, 1, 2)))


def rows(path, runs, required):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"site_no", "run", *required}.issubset(reader.fieldnames or []):
            raise ValueError(f"Unexpected columns in {path.name}")
        for row in reader:
            if row["run"] in runs:
                if row["site_no"] not in SITES:
                    raise ValueError(f"Unexpected station in {path.name}")
                yield (row["site_no"], row["run"]), row


def read_report(directory, runs):
    """Join the two USGS tables by ID and run, keeping leading zeros."""
    daily = {(site, run): {} for site in SITES for run in runs}
    metrics = {}
    columns = ("date", "observed_m3s", "simulated_m3s", "qualifiers")
    for key, row in rows(directory / "matched_daily.csv", runs, columns):
        day = date.fromisoformat(row["date"])
        obs, sim = float(row["observed_m3s"]), float(row["simulated_m3s"])
        if not all(math.isfinite(q) and q >= 0 for q in (obs, sim)):
            raise ValueError(f"Invalid discharge for {key} on {day}")
        if day in daily[key]:
            raise ValueError(f"Duplicate date for {key} on {day}")
        daily[key][day] = (obs, sim, "e" in row["qualifiers"].split("|"))
    fields = ("kge_2009", "pearson_r", "rmse_m3s")
    for key, row in rows(directory / "scores.csv", runs, ("days", *fields)):
        if key in metrics:
            raise ValueError(f"Duplicate scores for {key}")
        values = daily[key]
        if len(values) < 2 or len(values) != int(row["days"]):
            raise ValueError(f"Incorrect paired day count for {key}")
        scores = tuple(float(row[f]) if row[f] else None for f in fields)
        rmse = math.sqrt(math.fsum((s - o)**2 for o, s, _ in values.values()) / len(values))
        if (any(x is not None and not math.isfinite(x) for x in scores)
                or scores[-1] is None or not math.isclose(scores[-1], rmse, rel_tol=1e-10)):
            raise ValueError(f"Invalid or inconsistent scores for {key}")
        metrics[key] = scores
    if metrics.keys() != daily.keys():
        raise ValueError(f"Missing scores for {sorted(daily.keys() - metrics.keys())}")
    for site in SITES:
        baseline = None
        for run in runs:
            observed = {d: (o, e) for d, (o, _, e) in daily[site, run].items()}
            if baseline is not None and observed != baseline:
                raise ValueError(f"Different observed values or dates across runs for {site}")
            baseline = observed
    return daily, metrics


def score_label(value, index):
    if value is None:
        return "—"
    if index == 2 or abs(value) >= 100:
        return f"{value:.3g}"
    return f"{value:.3f}"


def hydrographs(directory, selections):
    labels = dict(selections)
    if (not labels or len(labels) != len(selections)
            or len(set(labels.values())) != len(labels)
            or any(not name.strip() or "\n" in name for name in labels.values())):
        raise ValueError("Use distinct run names and distinct nonempty single-line labels")
    daily, metrics = read_report(directory, labels)
    first = min(min(days) for days in daily.values())
    last = max(max(days) for days in daily.values())
    days = [first + timedelta(days=i) for i in range((last - first).days + 1)]
    # Physical dimensions keep type sizes and chart heights stable as runs are added.
    label_points = max(TextPath((0, 0), name.replace("$", r"\$"), size=9).get_extents().width
                       for name in labels.values())
    col = max(4.55, (label_points + 225) / 72)
    row = 3.18 + .205 * len(labels)
    width, height = 3 * col + 2.12, 3 * row + 1.66
    fig = Figure(figsize=(width, height), facecolor="white")

    def text(x, y, s, size=9, color=INK, **kwargs):
        fig.text(x / width, 1 - y / height, s, va="center", fontsize=size, color=color,
                 parse_math=False, **kwargs)

    def sample(x, y, color, linestyle="-"):
        fig.add_artist(Line2D([x / width, (x + .26) / width], [1 - y / height] * 2,
                              color=color, lw=1.8, ls=linestyle, transform=fig.transFigure))

    text(.56, .32, "Daily discharge in the Delaware watershed", 18, weight="bold")
    period = f"{first:%d %b %Y} – {last:%d %b %Y}"
    text(.56, .65, f"Reconstructed, uncalibrated DHSVM hydrology    ·    {period}"
         "    ·    Eastern civil days", 10.5, MUTED)
    sample(width - 3.26, .34, INK)
    text(width - 2.87, .34, "USGS daily mean (m³/s)", 10)
    if any(e for values in daily.values() for _, _, e in values.values()):
        fig.add_artist(Line2D([1 - 3.13 / width], [1 - .63 / height], marker="o",
                              mfc="white", mec=INK, ms=4, transform=fig.transFigure))
        text(width - 2.87, .63, "USGS estimate", 10)
    for i, (site, (river, location)) in enumerate(SITES.items()):
        x = .64 + (i % 3) * (col + .61)
        y = 1.09 + (i // 3) * row
        values = daily[site, next(iter(labels))]
        text(x, y, f"({chr(97 + i)})  {river}", 11.3, weight="bold")
        text(x + col, y, f"USGS {site}", 9, MUTED, ha="right")
        text(x, y + .23, location, 9, MUTED)
        text(x + col, y + .23, f"{len(values)} paired days", 9, MUTED, ha="right")
        positions = [x + col - off for off in (1.92, 1.15, .02)]
        text(x, y + .54, "Simulation", color=MUTED)
        for pos, field in zip(positions, ("KGE", "r", "RMSE (m³/s)")):
            text(pos, y + .54, field, color=MUTED, ha="right")
        top = y + .78 + .205 * len(labels)
        ax = fig.add_axes([x / width, 1 - (top + 1.86) / height, col / width, 1.86 / height])
        obs = [values[d][0] if d in values else math.nan for d in days]
        estimated = [j for j, d in enumerate(days) if d in values and values[d][2]]
        ax.plot(days, obs, color=INK, lw=1.3, marker="o", ms=2.8,
                mfc="white", mec=INK, mew=.7, markevery=estimated)
        for j, (run, label) in enumerate(labels.items()):
            color, style = COLORS[j % len(COLORS)], DASHES[j % len(DASHES)]
            level = y + .75 + j * .205
            sample(x, level, color, style)
            text(x + .36, level, label)
            for k, (pos, value) in enumerate(zip(positions, metrics[site, run])):
                text(pos, level, score_label(value, k), ha="right")
            vals = daily[site, run]
            ax.plot(days, [vals[d][1] if d in vals else math.nan for d in days],
                    lw=1.05, color=color, linestyle=style)
        ax.set_xlim(first, last)
        ax.set_ylim(0, max(.001, 1.03 * ax.get_ylim()[1]))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=.65)
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=MUTED, labelsize=8.6, length=0, pad=5)
        ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4, min_n_ticks=3))
        ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,g}"))
        if len(days) > 160:
            ax.xaxis.set_major_locator(dates.MonthLocator(interval=2))
            ax.xaxis.set_major_formatter(dates.DateFormatter("%b"))
        else:
            ax.xaxis.set_major_locator(dates.DayLocator(interval=max(1, len(days) // 5)))
            ax.xaxis.set_major_formatter(dates.DateFormatter("%d %b"))
    text(.64, height - .28, "KGE uses the 2009 definition.   r is Pearson correlation."
         "   RMSE is root mean square error.   Discharge scales vary by site."
         "   Similar simulations can overlap.", 9.2, MUTED)
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("usgs", type=Path, help="USGS directory from validate.py")
    parser.add_argument("output", type=Path, help="PDF, SVG or PNG outside the source tree")
    parser.add_argument("--run", action="append", nargs=2, metavar=("NAME", "LABEL"))
    parser.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    args = parser.parse_args(argv)
    if args.output.suffix.lower() not in {".png", ".svg", ".pdf"} or args.dpi <= 0:
        parser.error("Choose a PDF, SVG or PNG file and positive DPI")
    with mpl.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "svg.fonttype": "none", "path.simplify": False}):
        try:
            fig = hydrographs(args.usgs, args.run or [("reference", "PNNL reference")])
            args.output.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(args.output, dpi=args.dpi)
        except (OSError, ValueError) as exc:
            parser.error(str(exc))


if __name__ == "__main__":
    main()

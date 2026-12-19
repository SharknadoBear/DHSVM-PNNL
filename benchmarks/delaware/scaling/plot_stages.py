"""Plot annual stage means from measured.csv and the matching verified runs.csv.

    python plot_stages.py measured.csv runs.csv stages.pdf
"""

import argparse
import csv
from decimal import Decimal
import math
from pathlib import Path
from statistics import median
from typing import NamedTuple

import scaling as s
import verified as q

CASES = {s.BASE: "PNNL strips", s.MPI: "MPI tiles", s.CONTROL: "MPI strips"}
STAGES = (
    ("Setup", "Step setup", "#526c91"),
    ("Vertical", "Vertical balance", "#007d70"),
    ("Subsurface", "Subsurface routing", "#62b7d2"),
    ("Channel", "Channel routing", "#d26a28"),
    ("Surface", "Surface routing", "#8360a3"),
    ("Output", "Output", "#ebbd55"),
)


class Sample(NamedTuple):
    ranks: int
    label: str
    repeat: int
    seconds: float
    means: tuple[float, ...]


def select(measured, runs):
    """Cross-check all 69 slots, then retain one actual repeat per target group."""
    times, builds, identity = s.evidence(runs, s.exclusions(q.HERE / "unsupported-masked.csv"))
    q.require(len(times) == 69 and set(times) == set(q.RUNS.values()), "expected 69 supported slots")
    means = {}
    for name, row in q.timings(measured).items():
        key = q.RUNS[name]
        q.require(row["input_hash"] == identity and row["binary_sha256"] == builds[key[0]]
                  and Decimal(row["seconds"]) == times[key], f"{name}: timing or identity mismatch")
        phases = []
        for stage in q.m.PHASES:
            lo, mid, hi = (float(row[f"{stage}_{stat}_s"]) for stat in ("min", "mean", "max"))
            q.require(0 <= lo <= mid <= hi <= float(times[key]), f"{name}: invalid {stage} times")
            phases.append(mid)
        q.require(math.fsum(phases) <= float(times[key]) + 1e-8, f"{name}: phase means exceed loop")
        means[key] = tuple(phases)

    samples = []
    for p in s.TARGETS:
        for case, label in CASES.items():
            keys = [(*case, p, i) for i in s.REPEATS]
            middle = median(times[k] for k in keys)
            key = next(k for k in keys if times[k] == middle)  # Earliest repeat in a tie.
            samples.append(Sample(p, label, key[-1], float(middle), means[key]))
    return samples


def figure(samples):
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator, FuncFormatter
    from matplotlib.transforms import blended_transform_factory

    ink, muted, grid = "#17324b", "#455e73", "#dce4eb"
    fig = Figure(figsize=(15.6, 8), facecolor="white")
    fig.text(.041, .926, "Delaware River Basin   /   Annual time by model stage",
             color=ink, fontsize=20, weight="bold")
    fig.text(.042, .874, f"April 2013 through March 2014   ·   {s.STEPS:,} steps   ·   "
             "Each row uses the repeat with the median annual loop time among three runs.",
             color=muted, fontsize=11.4)
    handles = [Patch(color=color, label=title) for _, title, color in STAGES]
    handles.append(Line2D([], [], color=ink, marker="|", ms=13, mew=2, ls="", label="Net loop"))
    fig.legend(handles=handles, ncol=len(handles), loc="center left", mode="expand",
               bbox_to_anchor=(.035, .815, .93, 0), borderaxespad=0, frameon=False,
               labelcolor=ink, fontsize=10.7, handlelength=1.5)

    ax = fig.add_axes([.217, .217, .320, .48])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, colors=muted, labelsize=10, pad=7)
    ax.set_yticks([])
    ax.set_ylim(9.5, -.5)
    ax.set_xlim(0, 1.035 * max(r.seconds for r in samples))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:,.0f}" if x >= 100 else f"{x:g}"))
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=grid, lw=.75)
    columns = [.575 + .055*i for i in range(len(STAGES))] + [.939]
    headings = [(.055, "Ranks"), (.117, "Layout"), (.18, "Repeat"), (.377, "Stage means across ranks (s)")]
    headings.extend(zip(columns, [entry[0] for entry in STAGES] + ["Loop (s)"]))
    for x, label in headings:
        fig.text(x, .73, label, ha="center", color=ink, fontsize=10, weight="bold")
    coords = blended_transform_factory(fig.transFigure, ax.transData)
    for y in (-.5, 2.75, 6.25, 9.5):
        fig.add_artist(Line2D([.037, .966], [y, y], transform=coords, lw=.9, color=grid))
    for i, row in enumerate(samples):
        y = i + .5*(i//3)
        if i % 3 == 1:
            fig.text(.055, y, str(row.ranks), transform=coords, ha="center", va="center", color=ink,
                     fontsize=13, weight="bold")
        fig.text(.117, y, row.label, transform=coords, va="center", ha="center", color=ink, fontsize=10.7)
        fig.text(.18, y, str(row.repeat), transform=coords, va="center", ha="center", color=muted, fontsize=10.5)
        left = 0
        for value, (_, _, color) in zip(row.means, STAGES, strict=True):
            ax.barh(y, value, height=.58, left=left, color=color)
            left += value
        ax.vlines(row.seconds, y-.36, y+.36, color=ink, lw=1.9)
        for x, value in zip(columns, (*row.means, row.seconds)):
            text = f"{value:,.1f}" if value >= 1 else f"{value:.2g}"
            fig.text(x, y, text, transform=coords, ha="center", va="center", color=ink,
                     fontsize=10.4, weight="bold" if x == columns[-1] else "normal")
    fig.text(.042, .097, "Colored segments show annual stage means across ranks, in seconds."
             " The dark tick and final column show the largest net loop time across ranks.", fontsize=10.5, color=ink)
    fig.text(.042, .049, "The gap to the tick can include differences among ranks and work outside the six stages."
             " Spin-up, budget audits and snapshots are excluded.", fontsize=10.3, color=muted)
    return fig


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("measured", type=Path)
    p.add_argument("runs", type=Path)
    p.add_argument("output", type=Path, help="Figure (.pdf, .png or .svg)")
    args = p.parse_args(argv)
    if args.output.suffix.lower() not in (".pdf", ".png", ".svg"):
        p.error("choose .pdf, .png or .svg")
    try:
        samples = select(args.measured, args.runs)
        from matplotlib import rc_context
        with rc_context({"pdf.fonttype": 42}):
            figure(samples).savefig(args.output, dpi=200)
    except (ImportError, OSError, csv.Error, ArithmeticError, KeyError, ValueError, TypeError) as exc:
        p.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

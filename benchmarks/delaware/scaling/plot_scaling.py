"""Plot a complete Delaware scaling.py analysis, including a valid FAIL result."""
import argparse
import json
import math
from decimal import Decimal
from pathlib import Path

import scaling as s


def matches(value, expected):
    """Allow rounding when scaling.py serializes Decimal statistics as floats."""
    if isinstance(expected, list):
        return (isinstance(value, list) and len(value) == len(expected)
                and all(matches(a, b) for a, b in zip(value, expected)))
    if isinstance(expected, Decimal):
        return (type(value) in (float, int) and math.isfinite(value)
                and math.isclose(value, expected, rel_tol=1e-11, abs_tol=1e-13))
    return type(value) is type(expected) and value == expected


def check_fields(record, expected):
    for field, value in expected.items():
        if not matches(record[field], value):
            raise ValueError(f"inconsistent {field}")


def validate(report):
    """Check the planned groups, all repeats, derived statistics and decisions."""
    excluded = report["unsupported_reference_masked"]
    if not isinstance(excluded, dict) or not set(excluded) <= set(map(str, s.TARGETS)):
        raise ValueError("invalid MASKED exclusions")
    labels = [report["input_hash"], *excluded.values(),
              *(report["revisions"][v] for v in s.ANCHOR)]
    if not all(isinstance(t, str) and t.strip() for t in labels):
        raise ValueError("missing revision, input hash or exclusion reason")
    slots = list(s.matrix(set(map(int, excluded))))
    check_fields(report, dict(valid_runs=len(slots), timed_steps_per_run=s.STEPS))
    expected = {((v, layout), p) for v, layout, p, i in slots}
    groups = {}
    for g in report["groups"]:
        key = (g["variant"], g["layout"]), g["ranks"]
        if type(g["ranks"]) is not int or key not in expected or key in groups:
            raise ValueError(f"unexpected or duplicate group {key}")
        times = g["seconds"]
        if (not isinstance(times, list) or len(times) != len(s.REPEATS)
                or any(type(t) not in (float, int) or not math.isfinite(t) or t <= 0
                       for t in times)):
            raise ValueError(f"invalid repeat times for {key}")
        groups[key] = [Decimal(str(t)) for t in times]
    if groups.keys() != expected:
        raise ValueError("incomplete scaling matrix")
    stats = {}
    for g in report["groups"]:
        case, p = (g["variant"], g["layout"]), g["ranks"]
        anchor = groups[s.ANCHOR[g["variant"]], 1]
        values = s.stats(groups[case, p], anchor, p)
        check_fields(g, values)
        stats[case, p] = dict(layout=g["layout"], **values)

    comparisons = report["comparisons"]
    if [row["ranks"] for row in comparisons] != list(s.TARGETS):
        raise ValueError("expected one comparison per target in rank order")
    for row in comparisons:
        p = row["ranks"]
        eligible = [stats[c, p] for c in (s.BASE, s.MASKED) if (c, p) in stats]
        fastest = min(eligible, key=lambda g: g["median_seconds"])
        check_fields(row, s.compare(p, fastest, stats[s.MPI, p]))
    wins = sum(row["result"] == "WIN" for row in comparisons)
    veto = any(row["result"] == "REGRESSION" for row in comparisons)
    check_fields(report, dict(wins=wins, regression=veto,
                              status="PASS" if wins >= 2 and not veto else "FAIL"))


def figure(report):
    from matplotlib.figure import Figure
    from matplotlib.ticker import FuncFormatter, NullFormatter

    ink, muted, rule = "#17324B", "#455E73", "#DCE4EB"
    styles = {
        s.BASE: ("Reference STRIPED", "#245795", "o", "-"),
        s.MPI: ("MPI BALANCED", "#007D70", "s", "-"),
        s.MASKED: ("Reference MASKED", "#865BA4", "^", "--"),
        s.CONTROL: ("MPI STRIPED", "#CB5B1C", "D", "--"),
    }
    fig = Figure(figsize=(13.5, 9.5), facecolor="white")
    (time, speed), (eff, target) = fig.subplots(2, 2)
    fig.subplots_adjust(left=.079, right=.948, bottom=.165, top=.78, hspace=.55, wspace=.25)
    fig.text(.048, .942, "Delaware River Basin   /   CPU strong scaling",
             fontsize=20, weight="bold", color=ink)
    fig.text(.95, .944, f'{report["status"]}    {report["wins"]} of {len(s.TARGETS)} wins',
             ha="right", fontsize=15, weight="bold",
             color="#007D70" if report["status"] == "PASS" else "#9F391B")
    fig.text(.05, .906, f'{report["timed_steps_per_run"]:,} timed steps per year'
             f'    ·    {len(s.REPEATS)} matched repeats    ·    {report["valid_runs"]} valid runs',
             color=muted, fontsize=11)
    titles = ("A   Annual wall time", "B   Speedup", "C   Parallel efficiency",
              "D   MPI BALANCED vs. fastest eligible reference")
    for ax, title in zip((time, speed, eff, target), titles):
        ax.set_title(title, loc="left", fontsize=13, weight="bold", color=ink, pad=12)
        ax.spines[:].set_visible(False)
        ax.tick_params(which="both", length=0, colors=muted, pad=6)
        ax.grid(axis="y", color=rule, linewidth=.8)
        ax.set_axisbelow(True)
        ax.set_xlabel("CPU ranks", color=ink, labelpad=7)
        if ax is not target:
            ax.set_xscale("log", base=2)
            ax.set_xticks(s.RANKS, labels=list(map(str, s.RANKS)))
    time.set_ylabel("Median time (s)", color=ink)
    time.set_yscale("log")
    speed.set_ylabel("Speedup over one rank (×)", color=ink)
    speed.set_yscale("log", base=2)
    for ax in (time, speed):
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, pos: f"{y:g}"))
        ax.yaxis.set_minor_formatter(NullFormatter())
    eff.set_ylabel("Speedup / CPU ranks (%)", color=ink)
    ideal, = speed.plot(s.RANKS, s.RANKS, ":", color=muted, label="Ideal scaling")
    eff.axhline(100, linestyle=":", color=muted)
    handles = []
    for (variant, layout), (label, color, marker, line) in styles.items():
        rows = sorted((g for g in report["groups"] if (g["variant"], g["layout"])
                       == (variant, layout)), key=lambda g: g["ranks"])
        if not rows:
            continue
        ranks = [g["ranks"] for g in rows]
        if any(b != 2 * a for a, b in zip(ranks, ranks[1:])):
            line = "none"  # Keep unsupported rank counts visibly empty.
        for ax, field, scale in ((time, "median_seconds", 1), (speed, "speedup", 1),
                                 (eff, "efficiency", 100)):
            curve, = ax.plot(ranks, [g[field] * scale for g in rows], color=color,
                             label=label, marker=marker, linestyle=line, linewidth=1.9,
                             markersize=6, markerfacecolor="white", markeredgewidth=1.5)
            if ax is time:
                handles.append(curve)
                ax.vlines(ranks, [g["min_seconds"] for g in rows],
                          [g["max_seconds"] for g in rows], color=color, linewidth=1.5)
    eff.set_ylim(bottom=0)
    fig.legend(handles=[*handles, ideal], loc="upper left", bbox_to_anchor=(.042, .885),
               ncol=len(handles)+1, frameon=False, labelcolor=ink, fontsize=10)

    rows = report["comparisons"]
    reductions = [100 * row["median_time_reduction"] for row in rows]
    target.bar(range(len(rows)), reductions, width=.48, color=styles[s.MPI][1])
    target.axhline(0, color=muted, linewidth=.9)
    target.axhline(20, color="#9F391B", linestyle="--", linewidth=1.3)
    target.text(1.01, 20, "20%", va="center", color="#9F391B",
                transform=target.get_yaxis_transform())
    target.set_xticks(range(len(rows)),
                      [f'{r["ranks"]} / {r["reference_layout"]}\n{r["result"].replace("_", " ")}'
                       for r in rows])
    target.set_xlabel("CPU ranks / reference layout", color=ink)
    target.set_ylabel("Median time reduction (%)", color=ink)
    target.margins(y=.19)
    for x, val in enumerate(reductions):
        target.annotate(f"{val:+.1f}%", (x, val), xytext=(0, 6 if val >= 0 else -6),
                        textcoords="offset points", ha="center", va="bottom" if val >= 0 else "top",
                        weight="bold", color=ink, bbox=dict(fc="white", ec="none", pad=.6))
    fig.text(.05, .054, "A   Vertical spans show min–max times.     B–C   Each code uses"
             " its own one-rank median.     D   Wins also require efficiency and paired checks.",
             color=muted, fontsize=10)
    omitted = report["unsupported_reference_masked"]
    if omitted:
        counts = ", ".join(str(p) for p in s.TARGETS if str(p) in omitted)
        fig.text(.05, .028, f"Reference MASKED unsupported at {counts} ranks.",
                 color=muted, fontsize=10)
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path, help="scaling.py analyze JSON")
    parser.add_argument("output", type=Path, help="figure (.png, .svg or .pdf)")
    args = parser.parse_args(argv)
    if args.output.suffix.lower() not in (".png", ".svg", ".pdf"):
        parser.error("output must have a .png, .svg or .pdf suffix")
    if args.analysis.resolve() == args.output.resolve():
        parser.error("choose an output separate from the analysis")
    try:
        report = json.loads(args.analysis.read_text(encoding="utf-8-sig"))
        validate(report)
    except (KeyError, TypeError, ValueError, ArithmeticError, OSError) as exc:
        parser.error(f"invalid scaling analysis ({exc})")
    try:
        figure(report).savefig(args.output, dpi=180)
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

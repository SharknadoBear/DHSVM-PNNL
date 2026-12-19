"""Generate and evaluate the paired Delaware CPU strong-scaling experiment."""
import argparse
import csv
import json
import sys
from decimal import Decimal, InvalidOperation
from pathlib import Path
from statistics import median

RANKS = tuple(2**i for i in range(10))
TARGETS = (128, 256, 512)
REPEATS = (1, 2, 3)
STEPS = 2920
BASE = ("reference", "STRIPED")
MPI = ("mpi", "BALANCED")
MASKED = ("reference", "MASKED")
CONTROL = ("mpi", "STRIPED")
ANCHOR = {"reference": BASE, "mpi": MPI}
COLUMNS = ("variant", "layout", "ranks", "repeat", "steps", "seconds",
           "valid", "revision", "input_hash")
META = ("variant", "layout", "ranks", "status", "reason")


def read_csv(path, columns):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream)
        if sorted(rows.fieldnames or []) != sorted(columns):
            raise ValueError(f"{path}: expected fields {','.join(columns)}")
        for row in rows:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{rows.line_num}: wrong number of fields")
            yield {k: v.strip() for k, v in row.items()}


def exclusions(path):
    """Only the optional reference MASKED slots can be pre-declared unsupported."""
    omitted = {}
    if path:
        for row in read_csv(path, META):
            p = int(row["ranks"])
            if ((row["variant"], row["layout"]) != MASKED or p not in TARGETS
                    or row["status"] != "UNSUPPORTED" or not row["reason"] or p in omitted):
                raise ValueError(f"invalid or duplicate MASKED exclusion: {row}")
            omitted[p] = row["reason"]
    return omitted


def matrix(omitted):
    for p in RANKS:
        cases = [BASE, MPI]
        if p in TARGETS:
            cases.append(CONTROL)
            if p not in omitted:
                cases.append(MASKED)
        for repeat in REPEATS:
            for variant, layout in cases:
                yield variant, layout, p, repeat


def evidence(path, omitted):
    required = set(matrix(omitted))
    times, revisions, hashes = {}, {}, set()
    for row in read_csv(path, COLUMNS):
        v, layout = row["variant"], row["layout"]
        key = v, layout, int(row["ranks"]), int(row["repeat"])
        if key not in required:
            raise ValueError(f"{key}: duplicate, excluded or unplanned run")
        required.remove(key)
        if row["valid"].lower() not in ("true", "1") or int(row["steps"]) != STEPS:
            raise ValueError(f"{key}: require valid=true and {STEPS} timed steps")
        try:
            elapsed = Decimal(row["seconds"])
        except InvalidOperation as exc:
            raise ValueError(f"{key}: invalid elapsed time") from exc
        if not elapsed.is_finite() or elapsed <= 0:
            raise ValueError(f"{key}: seconds must be finite and positive")
        revision = row["revision"]
        if not revision or revision != revisions.setdefault(v, revision):
            raise ValueError(f"{key}: missing or inconsistent revision for {v}")
        hashes.add(row["input_hash"])
        if not row["input_hash"] or len(hashes) != 1:
            raise ValueError(f"{key}: missing or inconsistent input_hash")
        times[key] = elapsed
    if required:
        raise ValueError(f"{len(required)} missing runs, including {min(required)}")
    return times, revisions, hashes.pop()


def stats(seconds, anchor, p):
    mid = median(seconds)
    speedup = median(anchor) / mid
    efficiency = [t1 / (p * tp) for t1, tp in zip(anchor, seconds)]
    bounds = ([Decimal(1)] * 2 if p == 1 else
              [min(anchor) / (p * max(seconds)), max(anchor) / (p * min(seconds))])
    return {
        "seconds": seconds, "median_seconds": mid, "min_seconds": min(seconds),
        "max_seconds": max(seconds), "mad_seconds": median(abs(t - mid) for t in seconds),
        "relative_range": (max(seconds) - min(seconds)) / mid,
        "speedup": speedup, "efficiency": speedup / p,
        "paired_efficiency": efficiency, "efficiency_bounds": bounds,
    }


def direction(values):
    if all(d > 0 for d in values):
        return "improved"
    if all(d < 0 for d in values):
        return "regressed"
    if all(d == 0 for d in values):
        return "equal"
    return "inconclusive"


def compare(p, reference, candidate):
    # Positive differences favor BALANCED. Keep the same winning baseline layout
    # for the entire triplet, even when the fastest individual repeat differs.
    seconds_saved = [a - b for a, b in zip(reference["seconds"], candidate["seconds"])]
    efficiency_gain = [b - a for a, b in zip(reference["paired_efficiency"],
                                            candidate["paired_efficiency"])]
    time_direction = direction(seconds_saved)
    eff_direction = direction(efficiency_gain)
    tr, tc = reference["median_seconds"], candidate["median_seconds"]
    delta = candidate["efficiency"] - reference["efficiency"]
    if "regressed" in (time_direction, eff_direction):
        result = "REGRESSION"
    elif "inconclusive" in (time_direction, eff_direction):
        result = "INCONCLUSIVE"
    elif time_direction == eff_direction == "improved" and 5 * tc <= 4 * tr and delta > 0:
        result = "WIN"
    else:
        result = "BELOW_TARGET"
    return {
        "ranks": p, "reference_layout": reference["layout"], "result": result,
        "median_time_reduction": (tr - tc) / tr, "efficiency_gain": delta,
        "paired_seconds_saved": seconds_saved, "paired_efficiency_gain": efficiency_gain,
        "time_direction": time_direction, "efficiency_direction": eff_direction,
        "time_ranges_favor_candidate": candidate["max_seconds"] < reference["min_seconds"],
        "efficiency_bounds_favor_candidate":
            candidate["efficiency_bounds"][0] > reference["efficiency_bounds"][1],
    }


def analyze(path, omitted):
    times, revisions, input_hash = evidence(path, omitted)

    def series(case, p):
        return [times[(*case, p, i)] for i in REPEATS]

    groups = {}
    for variant, layout, p, repeat in matrix(omitted):
        if repeat == 1:
            case = variant, layout
            groups[case, p] = {
                "variant": variant, "layout": layout, "ranks": p,
                **stats(series(case, p), series(ANCHOR[variant], 1), p),
            }
    comparisons = []
    for p in TARGETS:
        eligible = [groups[BASE, p]]
        if p not in omitted:
            eligible.append(groups[MASKED, p])
        fastest = min(eligible, key=lambda row: row["median_seconds"])  # STRIPED wins ties
        comparisons.append(compare(p, fastest, groups[MPI, p]))
    wins = sum(row["result"] == "WIN" for row in comparisons)
    regression = any(row["result"] == "REGRESSION" for row in comparisons)
    return {
        "status": "PASS" if wins >= 2 and not regression else "FAIL",
        "wins": wins, "regression": regression, "valid_runs": len(times),
        "timed_steps_per_run": STEPS, "unsupported_reference_masked": omitted,
        "input_hash": input_hash, "revisions": revisions,
        "comparisons": comparisons, "groups": list(groups.values()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    template = commands.add_parser("matrix", help="print planned run slots as CSV")
    report = commands.add_parser("analyze", help="check completed CSV and print JSON")
    report.add_argument("runs", type=Path)
    for cmd in (template, report):
        cmd.add_argument("--unsupported", type=Path, help="explicit MASKED exclusion CSV")
    args = parser.parse_args()
    try:
        omitted = exclusions(args.unsupported)
        if args.command == "matrix":
            writer = csv.writer(sys.stdout, lineterminator="\n")
            writer.writerow(COLUMNS)
            for key in matrix(omitted):
                writer.writerow((*key, "", "", "", "", ""))
            return 0
        result = analyze(args.runs, omitted)
        print(json.dumps(result, indent=2, default=float, allow_nan=False))
        return int(result["status"] != "PASS")
    except (OSError, csv.Error, ArithmeticError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())

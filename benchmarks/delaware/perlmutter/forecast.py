"""Preliminary launch-time forecast for 69 Delaware runs on exclusive CPU nodes.

python forecast.py pilots.csv --steps 5840 [--reserve-factor 1.25]

Use zero-spin short pilots with variant,layout,ranks,steps,init_s,loop_s,launch_s
and preferably excluded_s. Missing excluded_s charges all remaining launch time
as a per-step diagnostic cost. Supply matched case/build versions. One-core
estimates screen runtime only. Memory use and job success require separate tests.
"""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median

import render

CONFIGS = {("reference", "STRIPED"): render.RANKS, ("mpi", "BALANCED"): render.RANKS,
           ("mpi", "STRIPED"): render.TARGETS}
REPEATS = 3
MAX_S = 48 * 3600


def observations(rows):
    samples = {key: {} for key in CONFIGS}
    for n, row in enumerate(rows, 2):
        key = row["variant"], row["layout"]
        ranks, steps = int(row["ranks"]), int(row["steps"])
        init, loop, launch = (float(row[k]) for k in ("init_s", "loop_s", "launch_s"))
        proxy = row.get("excluded_s") in (None, "")
        audit = max(0., launch - init - loop) if proxy else float(row["excluded_s"])
        if (key not in CONFIGS or ranks not in render.RANKS or not 0 < steps < 2920
                or any(float(row.get(k, 0)) != 0 for k in ("spin_s", "spin"))
                or not all(math.isfinite(x) for x in (init, loop, launch, audit))
                or min(init, audit) < 0 or loop <= 0 or launch <= 0
                or launch + .00051 < init + loop + audit):
            raise ValueError(f"row {n}: invalid configuration or short-pilot clock")
        # Keep process launch/teardown separate from per-cell initialization.
        samples[key].setdefault(ranks, []).append(
            (init, max(0., launch - init - loop - audit), loop / steps, audit / steps, proxy))
    if not any(samples.values()):
        raise ValueError("no pilot rows")
    return samples


def forecast(rows, steps=5840, reserve_factor=None):
    if steps not in (2920, 5840) or (reserve_factor is not None and
                                    (not math.isfinite(reserve_factor) or reserve_factor < 1)):
        raise ValueError("expected 2920 or 5840 steps and a reservation factor of at least 1")
    data = observations(rows)
    estimates, one_core = [], {}
    for (variant, layout), targets in CONFIGS.items():
        measured = data[variant, layout]
        for ranks in targets:
            nodes = (ranks + 127) // 128
            entry = dict(variant=variant, layout=layout, ranks=ranks, nodes=nodes, repeats=REPEATS)
            estimates.append(entry)
            if not measured:
                entry.update(source="no_layout_pilot", launch_s=None)
                if ranks == 1:
                    one_core[variant] = dict(status="unavailable")
                continue
            anchor = max((p for p in measured if p <= ranks), default=min(measured))
            init, overhead, loop, audit, proxy = zip(*measured[anchor])
            scale = anchor / ranks
            # When projecting down, allow for a larger local VARCRESS sort.
            # When projecting up, do not assume initialization gets cheaper.
            fixed = median(t * max(1., scale) + extra for t, extra in zip(init, overhead))
            loop_s, audit_s = median(loop) * scale, median(audit) * scale
            launch = fixed + steps * (loop_s + audit_s)
            source = ("observed_rank" if anchor == ranks else
                      "ideal_scale_up" if anchor < ranks else "provisional_from_higher_rank")
            entry.update(source=source, anchor_ranks=anchor, samples=len(loop),
                         diagnostics_proxy=any(proxy), fixed_s=fixed,
                         loop_s_per_step=loop_s, diagnostic_s_per_step=audit_s, launch_s=launch)
            if ranks == 1:
                one_core[variant] = dict(status="pilot_anchored" if anchor == 1 else "provisional",
                                         launch_hours=launch / 3600,
                                         launch_within_48h=launch <= MAX_S if anchor == 1 else None)
            if reserve_factor is not None:
                limit = math.ceil(launch * reserve_factor / 60) * 60
                entry.update(limit_s=limit, over_48h=limit > MAX_S,
                             requested_node_seconds=REPEATS * nodes * limit)
    known = [r for r in estimates if r["launch_s"] is not None]
    complete = len(known) == len(estimates)
    hours = REPEATS * math.fsum(r["nodes"] * r["launch_s"] for r in known) / 3600
    report = dict(preliminary=True, simulated_steps=steps, runs=REPEATS * len(estimates),
                  estimated_runs=REPEATS * len(known), one_core_time_only=one_core,
                  projected_runs=REPEATS * sum(r["source"] != "observed_rank" for r in known),
                  launch_node_hours=hours if complete else None, configurations=estimates)
    if reserve_factor is not None:
        requested = sum(r["requested_node_seconds"] for r in known)
        report.update(reserve_factor=reserve_factor, requested_node_seconds=requested if complete else None,
                      requested_node_hours=requested / 3600 if complete else None,
                      runs_over_48h=REPEATS * sum(r["over_48h"] for r in known) if complete else None)
    return report


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        required = {"variant", "layout", "ranks", "steps", "init_s", "loop_s", "launch_s"}
        if len(fields) != len(set(fields)) or not required.issubset(fields):
            raise ValueError("missing or repeated pilot columns")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"row {reader.line_num}: column count mismatch")
            yield {k: v.strip() for k, v in row.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilots", type=Path)
    parser.add_argument("--steps", type=int, choices=(2920, 5840), default=5840,
                        help="2920 for restart or 5840 for continuous spin-up and study year")
    parser.add_argument("--reserve-factor", type=float,
                        help="optional headroom for work beyond srun, rounded up to whole job minutes")
    args = parser.parse_args()
    try:
        report = forecast(read(args.pilots), args.steps, args.reserve_factor)
        print(json.dumps(report, indent=2, allow_nan=False))
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        parser.error(str(exc))

"""Verify stream-cache or output-fusion pilots and write a timing CSV.

python stream_summary.py streams-pilot-128 streams-pilot-512 > streams.csv

Each directory holds one streams-ID.log and its sibling streams-ID/ directory.
Annual validation is separate. Loop and phase times cover July–October 2012.
The identical result inventories cover the full 1,712 steps from April 1.
Stage all decks and the base-1 budget. Any additional staged products are hashed.
"""
import argparse
import csv
import math
from pathlib import Path
import re
import sys

import cost_summary as cost
from cost_summary import params, require, seconds
from measure import INVENTORY, inventory, sha

ORDER = ("base-1", "cached-1", "cached-2", "base-2")
FUSED = ("base-1", "fused-1", "fused-2", "base-2")
TOTALS = {"output/" + name: key for name, key in [
    ("Aggregated.Values", "aggregated"), ("Mass.Balance", "balance"),
    ("Mass.Final.Balance", "final"), ("Stream.Flow", "stream")]}


def timing(folder, block, ranks, steps=cost.STEPS):
    require(params(block, "DHSVM_WEIGHTS") == cost.WEIGHTS, "weather signature changed")
    wall = params(block, "DHSVM_WALL")
    row = dict(steps=int(wall["steps"]), init_s=seconds(params(block, "DHSVM_INIT")["seconds"]),
               spin_s=seconds(wall["spin"]), loop_s=seconds(wall["seconds"]),
               excluded_s=seconds(wall["excluded"]), launch_s=seconds(params(block, "DHSVM_LAUNCH")["seconds"]))
    require(row["steps"] == steps and all(0 < row[name] < row["launch_s"]
            for name in ("init_s", "spin_s", "loop_s", "excluded_s")), "invalid pilot clock")
    with (folder / "RankTimings.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        require(next(reader, []) == ["rank", *cost.PHASES], "unexpected phase header")
        data = list(reader)
    require(len(data) == ranks and all(len(r) == 7 and r[0] == str(i) for i, r in enumerate(data))
            and block.count("DHSVM_PHASE ") == len(cost.PHASES), "missing ranks or phases")
    for i, phase in enumerate(cost.PHASES, 1):
        values = [seconds(r[i]) for r in data]
        logged = params(block, "DHSVM_PHASE " + phase)
        for name, value in (("min", min(values)), ("mean", math.fsum(values) / ranks), ("max", max(values))):
            recorded = seconds(logged[name])
            require(math.isclose(recorded, value, abs_tol=1e-9, rel_tol=1e-11)
                    and recorded <= row["loop_s"], f"inconsistent phase {phase}")
            if name != "min":
                row[f"{phase}_{name}_s"] = recorded
    return row


def activity(block, ranks):
    (high, low), = re.findall(r"(?m)^global NumCells = 4116905, local Maximum = (\d+), local Minimum = (\d+)$",
                              block)
    require(0 < int(low) <= cost.v.CELLS / ranks <= int(high), "wrong active cell counts")
    require(block.count("DHSVM_COMM ") == 2, "missing traffic counters")
    counters = [high, low]
    for phase in ("subsurface", "surface"):
        comm = params(block, "DHSVM_COMM type=" + phase)
        require(int(comm["ranks"]) == ranks and int(comm["calls"]) == cost.TOTAL
                and 0 < int(comm["offrank_messages"]) <= int(comm["offrank_floats"])
                and int(comm["offrank_bytes"]) == 4 * int(comm["offrank_floats"]), "wrong traffic counts")
        counters.extend(comm[k] for k in ("offrank_messages", "offrank_bytes", "cross_drains", "self_drains"))
    budget, = [line for line in block.splitlines() if line.startswith("BUDGET ")]
    _, count, residual, precip, outlet = budget.split()
    require(int(count) == cost.TOTAL and math.isfinite(float(residual))
            and min(seconds(precip), seconds(outlet)) > 0, "invalid water budget")
    return counters, budget


def extract(path):
    log = path.with_suffix(".log")
    if not log.is_file():
        log, = [*path.glob("streams-*.log"), *path.glob("fuse-*.log")]
    order = FUSED if log.name.startswith("fuse-") else ORDER
    folder = log.with_suffix("")
    text = log.read_text(errors="replace")
    preamble, *blocks = re.split(r"(?m)^Testing ", text)
    require(len(blocks) == len(ORDER) and preamble.splitlines().count("all.sha256: OK") == 1
            and text.splitlines().count("MATCHED ALL FOUR RUNS") == 1
            and blocks[-1].strip().endswith("PILOT COMPLETE\nMATCHED ALL FOUR RUNS"),
            "incomplete stream pilot")
    raw = INVENTORY.read_bytes().replace(b"\r\n", b"\n")
    states = {k: v for k, v in inventory(raw.decode()).items() if k.startswith("state/")}
    rows, binaries = [], {}
    for spec, block in zip(order, blocks, strict=True):
        trial, repeat = spec.split("-")
        lines = block.splitlines()
        label, layout, count = lines[0].split()
        ranks = int(count)
        require(label == spec and layout == "BALANCED" and 1 < ranks <= 512
                and lines.count("END OF MODEL RUN") == lines.count("PILOT COMPLETE") == 1,
                "wrong run order, layout or completion")
        run = folder / spec
        manifest = (run / "manifest.txt").read_text()
        hashes = inventory(manifest)
        binary, case, *names = hashes
        require(manifest in block and binary.endswith("/model/DHSVM/sourcecode/DHSVM")
                and case.endswith("/all.sha256") and hashes[case] == sha(raw)
                and {k: hashes[k] for k in names} == states, "input manifest mismatch")
        if trial == "base":
            require(preamble.splitlines().count(binary + ": OK") == 1, "unverified baseline executable")
        require(binaries.setdefault(trial, hashes[binary]) == hashes[binary], "binary changed between repeats")
        library, = re.findall(r"(?m)^\s*libmpi_\S+ => (\S+)", block)
        result = inventory((run / "results.sha256").read_text())
        require(set(result) == set(cost.FILES), "invalid result names")
        identity = (ranks, library, (run / "results.sha256").read_bytes(), activity(block, ranks))
        extra = {}
        if order == FUSED:
            totals = inventory((run / "totals.sha256").read_text())
            require(totals.keys() == TOTALS.keys(), "wrong total output names")
            identity += (totals,)
            for name, key in TOTALS.items():
                if (run / name).exists():
                    require(cost.v.sha256(run / name) == totals[name], "total output digest mismatch")
                extra[key + "_sha256"] = totals[name]
        if not rows:
            baseline = identity
            cost.inventory(run, layout)
            cost.hydrology(run)  # Check all timestamps, balances and gauges once per identical budget.
        require(identity == baseline, "different ranks, MPI library, results or activity")
        if rows:
            for name in cost.FILES:
                if name == "run.in" or (run / name).exists():
                    require(cost.v.sha256(run / name) == result[name], "digest mismatch")
        rows.append(dict(ranks=ranks, trial=trial, layout=layout, repeat=int(repeat),
                         **timing(run, block, ranks), binary_sha256=hashes[binary],
                         deck_sha256=result["run.in"], budget_sha256=result["output/Budget.csv"],
                         outlets_sha256=result["output/Outlets.csv"],
                         streamflow_sha256=result["output/Streamflow.Only"], **extra))
    require(len(set(binaries.values())) == 2, "both variants used the same binary")
    return rows


def summarize(paths):
    groups = {}
    for path in paths:
        rows = extract(path)
        ranks = rows[0]["ranks"]
        require(ranks not in groups, "duplicate rank count")
        groups[ranks] = rows
    require(len({rows[0]["deck_sha256"] for rows in groups.values()}) == 1,
            "deck changed between rank counts")
    require(len({rows[1]["trial"] for rows in groups.values()}) == 1,
            "separate stream-cache and output-fusion trials")
    return [row for ranks in sorted(groups) for row in groups[ranks]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", type=Path, nargs="+")
    try:
        data = summarize(parser.parse_args().directories)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        parser.error(str(exc))
    sys.stdout.reconfigure(newline="\n")
    writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)

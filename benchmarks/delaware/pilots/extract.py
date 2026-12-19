"""Verify and summarize the pinned 32-step Delaware MPI07 profiling receipts.

The output whitelist is numeric values, fixed product names, identifiers from
the public gauge request, and validated hashes. Raw logs and paths stay local.
"""

import argparse
import csv
from datetime import datetime
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))
import validate as v

START = datetime(2012, 4, 1)
STEPS = 32
STAMP = "2012040421"
RANKS = (128, 256, 512)
SPECS = {"mpi-BALANCED": "balanced", "mpi-STRIPED": "striped", "reference-STRIPED": "PNNL"}
PHASES = ("step_init", "vertical", "subsurface", "channel", "surface", "output")
FIELDS = ("moist0", "moist1", "moist2", "moist3", "swe", "runoff",
          "iexcess", "satflow", "detention", "canopy")
CASE = "f861e470b232a198ac59e96cd70a7c2f06ce7e60eb4cef3d4776eadaddfaf8bc"
MASK = "4819050d45521e32e8ca303624394ad4b8722c8a2975c3269030ce90a472a00e"
MPI = "bc1d37601561d9595796b520de0c0c0b0681844e53a3086e6819f82d42b9d8d0"
PNNL = "6bf857bb65b501b786d010cf5e1a41e65409e152792750c68804406b1fab953a"
STATE = [
    "586355ccea68c5f66ff98607f81b3030eb9446faaa453ed3a9d1576545bf4261",
    "c9a8663164ce3300fcd5edb1a636969e1a2e9a92a3987b0fad4088562ed12bbe",
    "f8f42417a1c4d968034ad7765172348c21dec5339d4f6894e41d4fc7e3471078",
    "a12d677f546a178ac3ca6625714279082d8599c6d236a92ff717a1f4039dfa0c",
]
DECKS = {"STRIPED": "88b2287011b30709d7172fa4e6ba919edd1c87500569684dede78769994b500d",
         "BALANCED": "55dbd9907e0238a76068900df35d481bfc9ab7bb5fb2af713fb4475ed54f849b"}
RECORDS = {site: "USGS_" + site for site in v.SITES}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def finite(value):
    number = float(value)
    require(math.isfinite(number), "Nonfinite result")
    return number


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def digest(value):
    require(re.fullmatch("[0-9a-f]{64}", value), "Invalid digest")
    return value


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def products(directory, spec, block, *, pnnl=PNNL, mpi=MPI):
    binary = pnnl if spec.startswith("reference") else mpi
    raw = (directory / "manifest.txt").read_text()
    require([line.split()[0] for line in raw.splitlines()] == [binary, CASE, *STATE]
            and raw in block, "Build, case or cold-start provenance mismatch")
    names = ["run.in", "output/Budget.csv", "output/Outlets.csv", "output/Streamflow.Only"]
    hashes = [sha(directory / name) for name in names]
    expected = [f"{h}  {name}" for h, name in zip(hashes, names)]
    require((directory / "results.sha256").read_text().splitlines() == expected,
            "Result file checksum mismatch")
    require(hashes[0] == DECKS[spec.split("-")[1]], "Unexpected deck")
    return dict(binary_sha256=binary, case_sha256=CASE, deck_sha256=hashes[0],
                budget_sha256=hashes[1], outlets_sha256=hashes[2], streamflow_sha256=hashes[3])


def counters(block, prefix):
    entry, = [line for line in block.splitlines() if line.startswith(prefix + " ")]
    return dict(token.split("=", 1) for token in entry.split() if "=" in token)


def profile(block, run, tables):
    ranks = run["ranks"]
    mpi = run["product"] != "PNNL"
    snap = counters(block, "DHSVM_SNAPSHOTS_OK")
    require([int(snap[k]) for k in ("dates", "ranks", "cells", "files")] ==
            [1, ranks, v.CELLS, ranks], "Snapshot inventory mismatch")
    weights = counters(block, "DHSVM_WEIGHTS")
    require([weights[k] for k in ("stations", "consistent", "active", "missing",
                                  "out_of_tolerance", "catalog", "catalog_max",
                                  "weights_xor", "weights_sum")] ==
            ["885", "1", str(v.CELLS), "0", "0", "2197a75293091d6e", "2197a75293091d6e",
             "46ff9b78015b5811", "d39bb302d32c4a75"], "Station or weight mismatch")
    bounds, = re.findall(r"global NumCells = 4116905, local Maximum = (\d+), local Minimum = (\d+)", block)
    wall = counters(block, "DHSVM_WALL")
    require(int(wall["steps"]) == STEPS and finite(wall["spin"]) == 0
            and "RUN COMPLETE" in block and "END OF MODEL RUN" in block, "Incomplete pilot")
    launch = finite(counters(block, "DHSVM_LAUNCH")["seconds"])
    init = finite(counters(block, "DHSVM_INIT")["seconds"])
    loop = finite(wall["seconds"])
    require(min(launch, init, loop) > 0, "Invalid elapsed time")
    tables["timing"].append(dict(**run, min_cells=int(bounds[1]), max_cells=int(bounds[0]),
                                 launch_s=launch, init_s=init, loop_s=loop,
                                 excluded_s=finite(wall["excluded"])))
    for phase in PHASES:
        stats = counters(block, "DHSVM_PHASE " + phase)
        lo, avg, hi = (finite(stats[k]) for k in ("min", "mean", "max"))
        require(0 <= lo <= avg <= hi, "Invalid stage statistics")
        tables["phases"].append(dict(**run, phase=phase, min_s=lo, mean_s=avg, max_s=hi))
    require(block.count("DHSVM_COMM type=") == (2 if mpi else 0), "Missing or extra traffic")
    if mpi:
        for stage in ("surface", "subsurface"):
            stats = counters(block, "DHSVM_COMM type=" + stage)
            require(int(stats["ranks"]) == ranks and int(stats["calls"]) == STEPS,
                    "Traffic count mismatch")
            payload = {k: int(stats[k]) for k in ("offrank_messages", "offrank_bytes",
                                                  "cross_drains", "self_drains")}
            waits = {k: finite(stats[k]) for k in ("wait_min_s", "wait_mean_s", "wait_max_s")}
            require(payload["offrank_bytes"] == 4 * int(stats["offrank_floats"])
                    and 0 <= waits["wait_min_s"] <= waits["wait_mean_s"] <= waits["wait_max_s"],
                    "Invalid traffic values")
            tables["traffic"].append(dict(**run, phase=stage, **payload, **waits))


def hydrology(folder):
    """Use the same step identities and outlet checks as the annual validator."""
    budget, outlets = folder / "Budget.csv", folder / "Outlets.csv"
    terminals = v.check_outlets(budget, outlets)
    outflows = {name: [] for name in sorted(terminals)}
    series = {site: [] for site in RECORDS}
    records = rows(budget)
    require(len(records) == STEPS and set(records[0]) == set(v.HEADER + list(RECORDS.values())),
            "Wrong pilot length or gauge names")
    prev = None
    for i, (row, flow) in enumerate(zip(records, rows(outlets), strict=True)):
        prev, q = v.validate_row(row, prev, RECORDS, START + i * v.DT, i + 1)
        for site, volume in q.items():
            series[site].append(volume)
        for name, volumes in outflows.items():
            amount = finite(flow[name])
            require(amount >= 0, "Negative terminal volume")
            volumes.append(amount)
    totals = {k: math.fsum(float(row[k]) for row in records)
              for k in ("precip_m3", "outlet_m3", *(r + "_residual_m3" for r in v.RESIDUALS))}
    require(totals["precip_m3"] > 0 and totals["outlet_m3"] > 0, "Dry fixture")
    return totals, series, outflows


def compare(run, actual, reference, tables):
    water, gauges, outlets = actual
    ref, base, terminals = reference
    change = water["combined_residual_m3"] - ref["combined_residual_m3"]
    tables["water"].append(dict(**run, **water, signed_change_m3=change,
        signed_residual_pct=100 * water["combined_residual_m3"] / water["precip_m3"],
        signed_change_pct=100 * change / ref["precip_m3"]))
    if run["product"] == "PNNL":
        return
    for site, volumes in gauges.items():
        target = base[site]
        total, original = math.fsum(volumes), math.fsum(target)
        error = max(abs(a - b) for a, b in zip(volumes, target))
        tables["gauges"].append(dict(**run, site_no=site, reference_m3=original,
            volume_m3=total, signed_volume_pct=100 * (total - original) / original,
            reference_peak_m3s=max(target) / 10800, peak_m3s=max(volumes) / 10800,
            max_step_error_m3s=error / 10800, max_error_pct_of_peak=100 * error / max(target)))
    require(outlets.keys() == terminals.keys(), "Mismatch in terminal IDs")
    errors = [(abs(q - terminals[name][i]), int(name[6:]), i + 1)
              for name, flows in outlets.items() for i, q in enumerate(flows)]
    largest, where, step = max(errors)
    tables["outlets"].append(dict(**run, reaches=len(outlets), samples=len(errors),
        reference_m3=ref["outlet_m3"], volume_m3=water["outlet_m3"],
        signed_volume_pct=100 * (water["outlet_m3"] - ref["outlet_m3"]) / ref["outlet_m3"],
        sum_abs_step_errors_m3=math.fsum(e[0] for e in errors),
        max_step_error_m3s=largest / 10800, reach_at_max=where, step_at_max=step))


def fields(root, tables):
    limits_path = root / "pnnl/limits.json"
    limits = json.loads(limits_path.read_bytes())
    checks = json.loads((root / "mpi/comparison.json").read_bytes())
    require(sha(limits_path) == checks["limits_sha256"] and checks["passed"] is True
            and checks["failed_field_samples"] == 0, "Unverified field results")
    source = digest(limits["reference_sha256"][STAMP])
    hashes = {(128, "PNNL"): source}
    for group, report, key, variants in [
            ("pnnl", limits, "repeat_sha256", {"p": "PNNL"}),
            ("mpi", checks, "candidate_sha256", {"s": "striped", "b": "balanced"})]:
        labels = {letter + str(n): (n, product) for letter, product in variants.items()
                  for n in RANKS if (n, product) != (128, "PNNL")}
        require(report["shape"] == [4681, 1931] and report["active_cells"] == v.CELLS
                and report["mask_sha256"] == MASK and report["timestamps"] == [STAMP]
                and report["reference_sha256"] == {STAMP: source}
                and report["rank_counts"] == {"reference": 128, **{k: n for k, (n, _) in labels.items()}},
                "Unexpected field configuration")
        for label, desc in labels.items():
            hashes[desc] = digest(report[key][label][STAMP])
        unseen = {(label, field) for label in labels for field in FIELDS}
        for row in rows(root / group / "fields.csv"):
            label, name = row["run"], row["field"]
            unseen.remove((label, name))
            n, product = labels[label]
            failed = int(row["failed_cells"]) if group == "mpi" else None
            require(row["timestamp"] == STAMP and int(row["cells"]) == v.CELLS
                    and failed in (None, 0), "Failed or incomplete field comparison")
            bounds = limits["limits"][name]
            tables["fields"].append(dict(ranks=n, product=product, field=name,
                max_abs_error=finite(row["max_abs_error"]), rmse=finite(row["rmse"]),
                max_cell=int(row["max_cell"]), atol=finite(bounds["atol"]),
                rtol=finite(bounds["rtol"]), failed_cells=failed))
        require(not unseen, "Incomplete field table")
    for item in tables["products"]:
        item["snapshot_sha256"] = hashes[item["ranks"], item["product"]]


def summarize(profiles, field_root):
    tables = {name: [] for name in ("products", "timing", "phases", "traffic", "water",
                                    "gauges", "outlets", "fields")}
    for n in RANKS:
        folder = profiles[n]
        log = (folder.parent / (folder.name + ".log")).read_text(encoding="utf-8")
        parts = re.split(r"^Testing (\S+) (\d+)\s*$", log, flags=re.M)
        require(parts[1::3] == list(SPECS) and parts[2::3] == [str(n)] * 3
                and "all.sha256: OK" in parts[0], "Invalid run order, rank count or inputs")
        data = {}
        for spec, block in zip(SPECS, parts[3::3], strict=True):
            run = dict(ranks=n, product=SPECS[spec])
            tables["products"].append(dict(**run, **products(folder / spec, spec, block)))
            profile(block, run, tables)
            data[spec] = hydrology(folder / spec / "output")
        for spec, product in SPECS.items():
            compare(dict(ranks=n, product=product), data[spec], data["reference-STRIPED"], tables)
    fields(field_root, tables)
    return tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory or existing tables to check")
    parser.add_argument("--profile", action="append", nargs=2, required=True,
                        metavar=("RANKS", "DIRECTORY"))
    parser.add_argument("--fields", type=Path, required=True, help="Parent of pnnl/ and mpi/")
    parser.add_argument("--check", action="store_true", help="Compare existing tables without writing")
    args = parser.parse_args()
    profiles = {int(n): Path(path) for n, path in args.profile}
    require(len(args.profile) == 3 and sorted(profiles) == list(RANKS), "Supply 128, 256 and 512")
    tables = summarize(profiles, args.fields)
    if not args.check:
        args.output.mkdir(parents=True)
    for name, data in tables.items():
        buffer = io.StringIO()
        writer = csv.DictWriter(buffer, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
        path = args.output / (name + ".csv")
        encoded = buffer.getvalue().encode("ascii")
        if args.check:
            require(encoded == path.read_bytes(), f"{name} table differs")
        else:
            path.write_bytes(encoded)
        print(name, len(data), "rows")


if __name__ == "__main__":
    main()

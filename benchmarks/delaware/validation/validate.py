"""Check a complete Delaware evaluation year against a reference Budget.csv."""

import argparse
import csv
import json
import math
import re
import sys
from datetime import datetime, timedelta
from itertools import accumulate
from pathlib import Path

GAUGES = Path(__file__).resolve().parents[1] / "gauges"
sys.path.insert(0, str(GAUGES))
from fetch import REQUEST, sha256, write_table

SITES = json.loads(REQUEST.read_text(encoding="utf-8"))["sites"]
START = datetime(2013, 4, 1)
DT = timedelta(hours=3)
STEPS = 2920
CELLS = 4116905
AREA = CELLS * 90**2
OUTLETS = 378
LAND = ("soil", "satflow", "surface", "detention", "canopy", "swe")
RESIDUALS = ("land", "channel", "transfer", "combined")
FLUXES = ("precip", "et", "snow_vapor", "canopy_vapor", "delta_land", "land_to_channel",
          "lateral_inflow", "delta_channel", "outlet")
VOLUMES = ("precip", "et", "snow_vapor", "canopy_vapor", *LAND, "land_storage",
           "delta_land", "land_to_channel", "lateral_inflow", "channel_storage",
           "delta_channel", "outlet", *(r + "_residual" for r in RESIDUALS))
HEADER = ["timestamp", "step", "dt_s", "active_cells", "area_m2"] + [v + "_m3" for v in VOLUMES]
GATES = dict(annual_volume=0.0001, synchronous_peak=0.001, annual_balance=0.001,
             signed_balance_change=0.0001)


def validate_row(row, previous, records, when, index=None):
    """Work in m³. Compare identities at the scale of their contributing terms."""
    if None in row or row["timestamp"] != when.isoformat():
        raise ValueError(f"Expected {when.isoformat()} without missing or extra steps")
    if index is not None and int(row["step"]) != index:
        raise ValueError(f"Expected step {index}")
    if int(row["dt_s"]) != 10800 or int(row["active_cells"]) != CELLS or float(row["area_m2"]) != AREA:
        raise ValueError("Wrong timestep or active-domain area")
    v = {key: float(row[key + "_m3"]) for key in VOLUMES}
    q = {site: float(row[name]) for site, name in records.items()}
    if (not all(math.isfinite(x) for x in [*v.values(), *q.values()])
            or min(q.values()) < 0 or v["precip"] < 0):
        raise ValueError("Invalid budget, precipitation or recorded segment volume")

    def check(key, *terms):
        if abs(v[key] - math.fsum(terms)) > 1e-7 + 1e-12 * max(map(abs, terms)):
            raise ValueError(f"Inconsistent {key} at {when.isoformat()}")

    check("land_storage", *(v[c] for c in LAND))
    if previous is not None:
        for name in ("land", "channel"):
            key = name + "_storage"
            check("delta_" + name, v[key], -previous[key])
    weather = (v["et"], -v["precip"], -v["snow_vapor"], -v["canopy_vapor"])
    check("land_residual", v["delta_land"], v["land_to_channel"], *weather)
    check("channel_residual", v["delta_channel"], v["outlet"], -v["lateral_inflow"])
    check("transfer_residual", v["lateral_inflow"], -v["land_to_channel"])
    check("combined_residual", v["delta_land"], v["delta_channel"], v["outlet"], *weather)
    return v, q


def read_budget(path, records, spinup=False):
    series = {key: [] for key in records}
    totals = {key: [] for key in (*FLUXES, *(r + "_residual" for r in RESIDUALS))}
    previous = None
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        if (fields[:len(HEADER)] != HEADER or len(fields) != len(set(fields))
                or not set(records.values()).issubset(fields[len(HEADER):])):
            raise ValueError(f"{path}: malformed budget header or missing gauges")
        if spinup:
            last = None
            for last in reader:
                pass
            if not last:
                raise ValueError(f"{path}: empty spin-up")
            return validate_row(last, None, records, START - DT)[1]
        count = offset = 0
        warmup = None
        for count, row in enumerate(reader, 1):
            if count == 1 and row.get("timestamp") == (START - STEPS * DT).isoformat():
                offset = STEPS
            if count > offset + STEPS:
                raise ValueError(f"{path}: extra row after the final timestep")
            try:
                v, q = validate_row(row, previous, records, START + (count - offset - 1) * DT, count)
            except (TypeError, ValueError, KeyError) as exc:
                raise ValueError(f"{path}, line {reader.line_num}: {exc}") from exc
            previous = v
            if count <= offset:
                if count == offset:
                    warmup = q
                continue
            for key in totals:
                totals[key].append(v[key])
            for key, value in q.items():
                series[key].append(value)
        if count != offset + STEPS:
            raise ValueError(f"{path}: expected {offset + STEPS} steps, found {count}")
    annual = {key: math.fsum(values) for key, values in totals.items()}
    for part in RESIDUALS:
        residuals = totals[part + "_residual"]
        annual[part + "_max_abs_step"] = max(map(abs, residuals))
        annual[part + "_max_abs_drift"] = max(map(abs, accumulate(residuals)))
    if annual["precip"] <= 0:
        raise ValueError(f"{path}: annual precipitation must be positive")
    return annual, series, warmup


def check_outlets(budget, path):
    """Independently sum all terminal-reach volumes, without counting nested gauges."""
    with budget.open(encoding="utf-8-sig", newline="") as b, path.open(encoding="utf-8-sig", newline="") as f:
        out = csv.reader(f)
        header = next(out, [])
        if (header[:2] != ["timestamp", "step"] or len(header) != OUTLETS + 2
                or len(set(header)) != len(header)
                or any(not re.fullmatch("reach_[1-9][0-9]*", k) for k in header[2:])):
            raise ValueError(f"{path}: expected {OUTLETS} distinct terminal reaches")
        for row, volumes in zip(csv.DictReader(b), out, strict=True):
            if (len(volumes) != len(header) or volumes[:2] != [row["timestamp"], row["step"]]):
                raise ValueError(f"{path}: outlet rows differ from the budget")
            total = math.fsum(map(float, volumes[2:]))
            if not math.isclose(total, float(row["outlet_m3"]), rel_tol=1e-12, abs_tol=1e-7):
                raise ValueError(f"{path}: outlet sum mismatch at {row['timestamp']}")
    return set(header[2:])


def check_streamflow(budget, path, records):
    """Match the stock writer's five significant digits, including row one."""
    with budget.open(encoding="utf-8-sig", newline="") as b, path.open(encoding="ascii") as f:
        header = f.readline().split()
        if (not header or header[0] != "DATE" or len(header) != len(records) + 1
                or set(header[1:]) != set(records.values())):
            raise ValueError(f"{path}: expected the recorded gauge names")
        for row, raw in zip(csv.DictReader(b), f, strict=True):
            values = raw.split()
            stamp = datetime.fromisoformat(row["timestamp"]).strftime("%m.%d.%Y-%H:%M:%S")
            if len(values) != len(header) or values[0] != stamp:
                raise ValueError(f"{path}: missing or malformed interval at {stamp}")
            for gauge, value in zip(header[1:], values[1:]):
                if float(value) != float(format(float(row[gauge]), ".5g")):
                    raise ValueError(f"{path}: inconsistent {gauge} at {stamp}")


def budget_check(name, actual, reference):
    stats = {"run": name, **{k + "_m3": value for k, value in actual.items()}}
    for part in RESIDUALS:
        key = part + "_residual"
        residual = actual[key]
        change = residual - reference[key]
        stats[part + "_signed_pct"] = 100 * residual / reference["precip"]
        for suffix in ("_residual", "_max_abs_step", "_max_abs_drift"):
            field = part + suffix
            if field in actual:
                stats[field + "_mm"] = 1000 * actual[field] / AREA
        stats[part + "_change_pct"] = 100 * change / reference["precip"]
        if part == "combined":
            stats["pass"] = (abs(residual) <= GATES["annual_balance"] * reference["precip"]
                             and abs(change) <= GATES["signed_balance_change"] * reference["precip"])
    return stats


def flow_check(name, site, actual, reference):
    if not reference or len(actual) != len(reference):
        raise ValueError("Hydrographs must be nonempty and paired")
    volume, ref_volume = math.fsum(actual), math.fsum(reference)
    peak, ref_peak = max(actual), max(reference)
    errors = [abs(x - y) for x, y in zip(actual, reference)]
    largest = max(errors)
    dv = volume - ref_volume
    at = START + errors.index(largest) * DT
    return dict(run=name, site_no=site, steps=len(actual), reference_volume_m3=ref_volume,
                volume_m3=volume, volume_difference_m3=dv,
                signed_volume_pct=100 * dv / ref_volume if ref_volume else None,
                reference_peak_m3s=ref_peak / DT.total_seconds(), peak_m3s=peak / DT.total_seconds(),
                peak_time_shift_h=3 * (actual.index(peak) - reference.index(ref_peak)),
                peak_magnitude_error_m3s=abs(peak - ref_peak) / DT.total_seconds(),
                max_step_error_m3s=largest / DT.total_seconds(), max_error_time=at.isoformat(),
                max_error_pct_of_peak=100 * largest / ref_peak if ref_peak else None,
                passed=(abs(dv) <= GATES["annual_volume"] * ref_volume
                        and largest <= GATES["synchronous_peak"] * ref_peak))


def write_stream(path, records, warmup, series):
    """Bridge the precise Budget.csv volumes into the daily comparison script."""
    with path.open("w", encoding="ascii", newline="\n") as stream:
        print("DATE", *records.values(), file=stream)
        for i in range(-1, STEPS):
            when = START + i * DT
            values = (warmup[key] if i < 0 else series[key][i] for key in records)
            print(f"{when:%m.%d.%Y-%H:%M:%S}", *(format(x, ".17g") for x in values), file=stream)


def validate(reference, cases, output, mapping=None, observations=None, spinup=None,
             require_outlets=False, baseline_only=False):
    if spinup and not observations:
        raise ValueError("--spinup supplies the USGS day boundary and requires --observations")
    if any(not re.fullmatch("[a-zA-Z0-9_-]+", name) for name in cases):
        raise ValueError("Use alphanumeric run names, underscores or hyphens")
    if bool(cases) == baseline_only or len({s.casefold() for s in [*cases, "reference"]}) != len(cases) + 1:
        raise ValueError("Choose baseline-only or supply distinct candidate names")
    if mapping:
        from compare import read_mapping
        records = read_mapping(mapping, SITES)
    else:
        records = {key: f"USGS_{key}" for key in SITES}
    warmup = read_budget(spinup, records, spinup=True) if spinup else None
    output.mkdir(exist_ok=False, parents=True)
    budgets, flows, streams, hashes, offsets = [], [], {}, {}, {}
    outlet_hashes, stream_hashes, reach_set = {}, {}, None
    for name, path in {"reference": reference, **cases}.items():
        actual, series, prior = read_budget(path, records)
        stream = path.with_name("Streamflow.Only")
        if stream.is_file():
            check_streamflow(path, stream, records)
            stream_hashes[name] = sha256(stream)
        offsets[name] = STEPS if prior else 0
        outlets = path.with_name("Outlets.csv")
        if require_outlets or outlets.exists():
            reaches = check_outlets(path, outlets)
            if reach_set is not None and reaches != reach_set:
                raise ValueError(f"{outlets}: terminal reach IDs changed between layouts")
            reach_set = reaches
            outlet_hashes[name] = sha256(outlets)
        if name == "reference":
            ref_budget, ref_series = actual, series
        budgets.append(budget_check(name, actual, ref_budget))
        flows.extend(flow_check(name, key, series[key], ref_series[key]) for key in records)
        hashes[name] = sha256(path)
        if observations:
            if not (prior or warmup):
                raise ValueError(f"{path}: provide --spinup to cover the first USGS civil day")
            streams[name] = output / f"{name}.Streamflow.Only"
            write_stream(streams[name], records, prior or warmup, series)
    write_table(output / "budgets.csv", budgets)
    write_table(output / "discharge.csv", flows)
    passed = all(r["pass"] for r in budgets) and all(r["passed"] for r in flows)
    if observations:
        from compare import compare
        mapping = output / "mapping.csv"
        write_table(mapping, [dict(site_no=k, record_name=v) for k, v in records.items()])
        compare(observations, mapping, streams, output / "usgs", -5, 3, "start", False)
    report = dict(passed=passed, baseline_only=baseline_only, steps=STEPS, interval_start=START.isoformat(),
                  interval_end_exclusive=(START + STEPS * DT).isoformat(), model_utc_offset_hours=-5,
                  thresholds_as_fractions=GATES, records=records, budget_sha256=hashes,
                  spinup_steps_in_input=offsets,
                  outlets_sha256=outlet_hashes, streamflow_sha256=stream_hashes,
                  spinup_sha256=sha256(spinup) if spinup else None,
                  failed_budgets=[row["run"] for row in budgets if not row["pass"]],
                  failed_gauges=[(row["run"], row["site_no"]) for row in flows if not row["passed"]])
    (output / "validation.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return passed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="reference Budget.csv")
    parser.add_argument("output", type=Path, help="new results directory")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--run", nargs=2, action="append", default=[], metavar=("NAME", "BUDGET"))
    group.add_argument("--baseline-only", action="store_true",
                       help="score the reconstructed reference before comparing candidates")
    parser.add_argument("--mapping", type=Path, help="optional site_no,record_name CSV")
    parser.add_argument("--observations", type=Path, help="USGS observation directory")
    parser.add_argument("--spinup", type=Path, help="common spin-up Budget.csv")
    parser.add_argument("--require-outlets", action="store_true", help="require each Outlets.csv")
    args = parser.parse_args()
    runs = {name: Path(path) for name, path in args.run}
    if len(runs) != len(args.run):
        parser.error("Duplicate run names")
    result = validate(args.reference, runs, args.output, args.mapping, args.observations,
                      args.spinup, args.require_outlets, args.baseline_only)
    print("PASS" if result else "FAIL", args.output / "validation.json")
    raise SystemExit(0 if result else 1)

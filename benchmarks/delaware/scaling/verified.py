"""Join complete formal timings, hydrology validation and frozen field comparisons."""
import argparse
import csv
from itertools import product
import json
import math
from pathlib import Path
import re
import sys

import scaling as s

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / d) for d in ("perlmutter", "validation", "fields")]
import fields as f
import measure as m
import validate as v
from measure import require

DATES = list(m.render.DATES)
CASE = m.INVENTORY.read_bytes().replace(b"\r\n", b"\n")
MASK = m.inventory(CASE.decode())["input/mask.bin"]
RECORDS = {k: "USGS_" + k for k in v.SITES}
PREFIX = {s.BASE: "p", s.MPI: "b", s.CONTROL: "s"}
RUNS = {("reference" if key == (*s.BASE, 1, 1) else f"{PREFIX[key[:2]]}{key[2]}r{key[3]}"): key
        for key in s.matrix(s.exclusions(HERE / "unsupported-masked.csv"))}


def digest(value):
    return isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value)


def report(path):
    return json.loads(path.read_bytes())


def table(path, keys, expected):
    required, rows = set(expected), {}
    with path.open(encoding="utf-8-sig", newline="") as src:
        reader = csv.DictReader(src)
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames),
                f"{path.name}: missing or duplicate columns")
        for row in reader:
            key = tuple(row[k] for k in keys)
            require(None not in row and None not in row.values() and key in required,
                    f"{path.name}: unexpected or repeated row {key}")
            required.remove(key)
            rows[key] = row
    require(not required, f"{path.name}: {len(required)} missing rows")
    return rows


def timings(path):
    labels = {tuple(map(str, key)): name for name, key in RUNS.items()}
    indexed = table(path, s.COLUMNS[:4], labels)
    rows = {labels[key]: r for key, r in indexed.items()}
    shared, scripts = {}, set()
    for name, r in rows.items():
        variant, layout, p, _ = RUNS[name]
        mode = r["mode"]
        require("group_shim_sha256" in r, f"{name}: missing group shim column")
        shim = r["group_shim_sha256"]
        if shim:
            require((variant, layout) == s.BASE and p in (1, 2) and mode == "continuous"
                    and digest(shim) and shared.setdefault("group_shim", shim) == shim,
                    f"{name}: unsupported or inconsistent group shim")
        if (variant, layout) == s.BASE and p in (1, 2):
            require(shared.setdefault(("group_shim", p), shim) == shim,
                    f"{name}: mixed group shim use across repeats")
        require(mode in m.render.EXPERIMENT and r["script_verified"] == "1"
                and r["bulk_files_verified"] == "3" and int(r["nodes"]) == (p + 127) // 128
                and int(r["snapshot_files"]) == len(DATES) * p and int(r["active_cells"]) == v.CELLS
                and int(r["budget_rows"]) == (5840 if mode == "continuous" else 2920)
                and int(r["steps"]) == s.STEPS and 0 < float(r["seconds"]) < math.inf
                and r["case_sha256"] == m.sha(CASE), f"{name}: incomplete annual measurement")
        for key in ("input_hash", "state_sha256", "binary_sha256", "deck_sha256", "script_sha256",
                    "budget_sha256", "outlets_sha256", "streamflow_sha256"):
            require(digest(r[key]), f"{name}: malformed {key}")
        for key, value in (("mode", mode), ("input", r["input_hash"]), ("state", r["state_sha256"]),
                           (variant, r["binary_sha256"]), (layout, r["deck_sha256"])):
            require(shared.setdefault(key, value) == value, f"{name}: inconsistent {key}")
        require(r["script_sha256"] not in scripts, f"{name}: repeated job script")
        scripts.add(r["script_sha256"])
    require(shared["reference"] != shared["mpi"], "identical executables for both variants")
    return rows


def hydrology(root, rows):
    checks = report(root / "validation.json")
    offset = s.STEPS if rows["reference"]["mode"] == "continuous" else 0
    require(checks["passed"] is True and checks["baseline_only"] is False
            and checks["failed_budgets"] == checks["failed_gauges"] == []
            and checks["steps"] == s.STEPS and checks["model_utc_offset_hours"] == -5
            and checks["interval_start"] == v.START.isoformat()
            and checks["interval_end_exclusive"] == (v.START + v.DT * s.STEPS).isoformat()
            and checks["thresholds_as_fractions"] == v.GATES and checks["records"] == RECORDS
            and checks["spinup_steps_in_input"] == dict.fromkeys(rows, offset)
            and (offset or digest(checks["spinup_sha256"])), "failed or incompatible annual validation")
    for key in ("budget_sha256", "outlets_sha256", "streamflow_sha256"):
        require(checks[key] == {name: r[key] for name, r in rows.items()}, f"{key} mismatch")
    scores = report(root / "usgs/comparison.json")
    require(scores["records"] == RECORDS and scores["model_utc_offset_hours"] == -5
            and scores["observation_zone"] == "America/New_York" and scores["timestamp_label"] == "start"
            and scores["timestep_hours"] == 3 and scores["exclude_estimated"] is False
            and digest(scores["observations_sha256"]) and scores["model_sha256"] ==
            {name: v.sha256(root / f"{name}.Streamflow.Only") for name in rows}, "USGS provenance mismatch")
    for (name,), r in table(root / "budgets.csv", ("run",), product(rows)).items():
        require(r["pass"] == "True" and abs(float(r["combined_signed_pct"])) <= 100 * v.GATES["annual_balance"]
                and abs(float(r["combined_change_pct"])) <= 100 * v.GATES["signed_balance_change"],
                f"{name}: failed water balance")
    for filename in ("discharge.csv", "usgs/scores.csv"):
        records = table(root / filename, ("run", "site_no"), product(rows, RECORDS))
        for key, r in records.items():
            if filename == "discharge.csv":
                ok = (r["passed"] == "True" and int(r["steps"]) == s.STEPS
                      and abs(float(r["signed_volume_pct"])) <= 100 * v.GATES["annual_volume"]
                      and 0 <= float(r["max_error_pct_of_peak"]) <= 100 * v.GATES["synchronous_peak"])
            else:
                ok = int(r["days"]) == 365 and all(math.isfinite(float(r[k])) for k in (
                    "observed_mean_m3s", "simulated_mean_m3s", "bias_m3s", "pbias_pct", "rmse_m3s",
                    "pearson_r", "nse", "kge_2009"))
            require(ok, f"{filename}: failed or incomplete result at {key}")


def snapshots(calibration, comparison):
    frozen = calibration / "limits.json"
    spec, result = report(frozen), report(comparison / "comparison.json")
    limits, reference = f.read_limits(frozen, MASK, f.SHAPE, DATES)
    require(spec["schema"] == f.SCHEMA and result["limits_sha256"] == v.sha256(frozen)
            and result["passed"] is True and result["failed_field_samples"] == 0,
            "unmatched field limits or failed samples")
    ranks = {name: key[2] for name, key in RUNS.items()}
    pnnl = {name: p for name, p in ranks.items() if RUNS[name][:2] == s.BASE}
    for data, folder, expected, key in ((spec, calibration, pnnl, "repeat_sha256"),
                                        (result, comparison, ranks, "candidate_sha256")):
        values = data[key]
        require(data["shape"] == list(f.SHAPE) and data["mask_sha256"] == MASK
                and data["timestamps"] == DATES and data["active_cells"] == v.CELLS
                and data["rank_counts"] == expected and data["reference_sha256"] == reference
                and set(values) == set(expected) - {"reference"}, "wrong snapshot domain or runs")
        for hashes in (reference, *values.values()):
            require(set(hashes) == set(DATES) and all(map(digest, hashes.values())), "bad snapshot digests")
        samples = table(folder / "fields.csv", ("run", "timestamp", "field"), product(values, DATES, f.FIELDS))
        for label, r in samples.items():
            require(int(r["cells"]) == v.CELLS and r["failed_cells"] == ("" if data is spec else "0")
                    and not r["first_failure"], f"{label}: failed field sample")
            for k in ("max_abs_error", "rmse", "ref_rms") + (("near_abs", "far_rel") if data is spec else ()):
                r[k] = float(r[k])
                require(0 <= r[k] < math.inf, f"{label}: invalid field statistic")
        if data is spec:
            require(limits == f.proposed_limits(samples.values(), spec["safety"], spec["precision_multiplier"]),
                    "limits differ from PNNL-only calibration")
    require(all(result["candidate_sha256"][n] == h for n, h in spec["repeat_sha256"].items()),
            "PNNL calibration samples changed")


def verified(timing, validation, calibration, comparison):
    rows = timings(timing)
    hydrology(validation, rows)
    snapshots(calibration, comparison)
    return [(*key, s.STEPS, rows[name]["seconds"], "true", rows[name]["binary_sha256"],
             rows[name]["input_hash"]) for name, key in RUNS.items()]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("timing", "validation", "calibration", "comparison"):
        parser.add_argument(arg, type=Path)
    try:
        output = verified(**vars(parser.parse_args()))
    except (OSError, csv.Error, KeyError, TypeError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(s.COLUMNS)
    writer.writerows(output)

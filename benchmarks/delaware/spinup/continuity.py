"""Compare an uninterrupted Delaware run against a year restarted April 1, 2013.

    python continuity.py /data/continuous/Budget.csv /data/restart/Budget.csv /reports/new

The continuous file must contain both years. The restart must contain just
the 2,920 evaluation steps. Supply --spinup with the separate 2,920-step
checkpoint-producing Budget.csv when available. Use --check-outputs to require
and check adjacent Outlets.csv and Streamflow.Only for every input.
"""

import argparse
import csv
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))
import validate as v

GAUGES = {site: "USGS_" + site for site in v.SITES}
STORES = (*v.LAND, "land_storage", "channel_storage", "total_storage")
TERMS = (*STORES, *v.FLUXES, *(s + "_residual" for s in v.RESIDUALS))


def read(path, role, check_outputs=False):
    """Apply the annual validator's identities, checking every spin-up row too."""
    first = v.START if role == "restart" else v.START - v.STEPS * v.DT
    expected = v.STEPS * (2 if role == "continuous" else 1)
    data = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        if fields[:len(v.HEADER)] != v.HEADER or sorted(fields[len(v.HEADER):]) != sorted(GAUGES.values()):
            raise ValueError(f"Unexpected {role} columns")
        for i, raw in enumerate(reader):
            if i >= expected:
                raise ValueError(f"Extra {role} interval")
            row, gauges = v.validate_row(raw, data[-1] if data else None, GAUGES, first + i * v.DT, i + 1)
            row["total_storage"] = row["land_storage"] + row["channel_storage"]
            row.update(gauges)
            data.append(row)
    if len(data) != expected or math.fsum(r["precip"] for r in data[-v.STEPS:]) <= 0:
        raise ValueError(f"Expected {expected} {role} rows and positive precipitation")
    outlets = None
    if check_outputs:
        outlets = v.check_outlets(path, path.with_name("Outlets.csv"))
        v.check_streamflow(path, path.with_name("Streamflow.Only"), GAUGES)
    return data, outlets


def differences(key, ref, run):
    """Stores describe states. Only fluxes and residuals can be added over time."""
    values = [b[key] - a[key] for a, b in zip(ref, run, strict=True)]
    peak = max(range(len(values)), key=lambda i: abs(values[i]))
    flux = key not in STORES
    result = dict(term=key, kind="interval" if flux else "store",
                  first_continuous_m3=ref[0][key], first_restart_m3=run[0][key],
                  first_diff_m3=values[0], max_abs_diff_m3=abs(values[peak]),
                  diff_at_max_m3=values[peak],
                  interval_start_at_max=(v.START + peak * v.DT).isoformat() if values[peak] else "",
                  end_continuous_m3=ref[-1][key], end_restart_m3=run[-1][key], end_diff_m3=values[-1])
    result.update(total_continuous_m3=math.fsum(r[key] for r in ref) if flux else None,
                  total_restart_m3=math.fsum(r[key] for r in run) if flux else None,
                  total_diff_m3=math.fsum(values) if flux else None,
                  sum_abs_diff_m3=math.fsum(map(abs, values)) if flux else None)
    return result


def boundary(prior, checkpoint, run, terms):
    """Recover loaded totals from first-step end storage minus measured change."""
    details = {}
    for part in ("land", "channel"):
        key = part + "_storage"
        loaded = run[0][key] - run[0]["delta_" + part]
        jump = loaded - checkpoint[key]
        details[part] = dict(continuous_before_m3=prior[key], source_before_m3=checkpoint[key],
                             inferred_restart_before_m3=loaded, jump_from_source_m3=jump,
                             jump_from_source_mm=1000 * jump / v.AREA,
                             before_diff_vs_continuous_m3=loaded - prior[key])
    # The standard reader clears both stores. The first row cannot prove
    # which individual components changed during a particular restore.
    reset = -checkpoint["satflow"] - checkpoint["detention"]
    details["land"].update(source_components_m3={k: checkpoint[k] for k in v.LAND},
                           reset_only_prediction_m3=reset,
                           remainder_after_reset_m3=details["land"]["jump_from_source_m3"] - reset)
    initial = math.fsum(details[p]["before_diff_vs_continuous_m3"] for p in ("land", "channel"))
    net = math.fsum(terms[k]["total_diff_m3"] * sign for k, sign in
                    (("precip", 1), ("snow_vapor", 1), ("canopy_vapor", 1), ("et", -1), ("outlet", -1)))
    residual = terms["combined_residual"]["total_diff_m3"]
    final = terms["total_storage"]["end_diff_m3"]
    details["annual_reconciliation_m3"] = dict(initial_storage_diff=initial,
        net_external_input_diff=net, residual_diff=residual, final_storage_diff=final,
        closure_error=math.fsum([initial, net, residual, -final]))
    return details


def save(path, rows):
    with path.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compare(continuous, restart, output, spinup=None, check_outputs=False):
    paths = dict(continuous=continuous, restart=restart)
    if spinup:
        paths["spinup"] = spinup
    data, reaches = {}, {}
    for role, path in paths.items():
        data[role], reaches[role] = read(path, role, check_outputs)
        if reaches[role] != reaches["continuous"]:
            raise ValueError("Outlet identifiers differ")
    ref, run = data["continuous"][v.STEPS:], data["restart"]
    prior = data["continuous"][v.STEPS - 1]
    checkpoint = data["spinup"][-1] if spinup else prior
    terms = {k: differences(k, ref, run) for k in TERMS}
    gauges = [v.flow_check("restart", site, [r[site] for r in run], [r[site] for r in ref])
              for site in GAUGES]
    report = dict(budget_sha256={role: v.sha256(path) for role, path in paths.items()},
                  checkpoint_source="spinup" if spinup else "continuous endpoint as proxy",
                  checked_adjacent_outputs=check_outputs, evaluation_steps=v.STEPS, area_m2=v.AREA,
                  boundary_time=v.START.isoformat(), clock="interval start, fixed UTC-05:00",
                  differences="restart minus continuous, stores at interval end, fluxes per interval",
                  interpretation="Loaded component stores are unobserved. The reset prediction assumes "
                                 "only signed SatFlow and detention are set to zero.",
                  **boundary(prior, checkpoint, run, terms))
    output.mkdir(parents=True)
    save(output / "terms.csv", list(terms.values()))
    save(output / "gauges.csv", gauges)
    (output / "boundary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                         encoding="utf-8", newline="\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("continuous", "restart", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--spinup", type=Path)
    parser.add_argument("--check-outputs", action="store_true")
    print(json.dumps(compare(**vars(parser.parse_args())), indent=2))

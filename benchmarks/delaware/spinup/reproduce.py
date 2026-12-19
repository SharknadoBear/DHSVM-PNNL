"""Recreate the ordinary versus wet-start pilot tables with Python 3.11+.

    python reproduce.py /data/ordinary/output /data/wet/output

The default compares bytes against the published tables without writing.
Use --output /data/new-directory to save fresh CSVs. Each input directory
must contain the two-year Budget.csv, Outlets.csv and Streamflow.Only.
"""

import argparse
import csv
import io
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent / "pilots/tables"
sys.path.insert(0, str(HERE.parent / "validation"))
import validate as v

STORES = (*v.LAND, "land_storage", "channel_storage")
GAUGES = {key: "USGS_" + key for key in v.SITES}


def storage(ordinary, wet):
    """Sample interval-end stores at step one and every local standard midnight."""
    with ordinary.open(newline="") as a, wet.open(newline="") as b:
        for ref, alt in zip(csv.DictReader(a), csv.DictReader(b), strict=True):
            step = int(ref["step"])
            if step != 1 and step % 8:
                continue
            row = dict(timestamp=ref["timestamp"], step=step)
            delta = [float(alt[k + "_m3"]) - float(ref[k + "_m3"]) for k in STORES]
            for k, value in zip(STORES, delta):
                row["delta_" + k + "_mm"] = format(1000 * value / v.AREA, ".12g")
            row["delta_all_mm"] = format(1000 * sum(delta[-2:]) / v.AREA, ".12g")
            yield row


def reproduce(ordinary, wet):
    flows = []
    for label, folder in (("reference", ordinary), ("wet", wet)):
        budget = folder / "Budget.csv"
        totals, series, prior = v.read_budget(budget, GAUGES)
        if prior is None:
            raise ValueError("The full spin-up and evaluation years are required")
        reaches = v.check_outlets(budget, folder / "Outlets.csv")
        v.check_streamflow(budget, folder / "Streamflow.Only", GAUGES)
        if label == "reference":
            baseline, targets, terminals = totals, series, reaches
        if reaches != terminals or not v.budget_check(label, totals, baseline)["pass"]:
            raise ValueError("Terminal reaches changed or the annual water budget failed")
        # Gauge differences are the diagnostic of interest. Retain failed screens.
        flows.extend(v.flow_check(label, k, series[k], targets[k]) for k in GAUGES)
    return {"start-sensitivity.csv": flows,
            "storage-sensitivity.csv": list(storage(ordinary / "Budget.csv", wet / "Budget.csv"))}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ordinary", type=Path)
    parser.add_argument("wet", type=Path)
    parser.add_argument("--output", type=Path, help="Write copies into a new directory")
    args = parser.parse_args()
    reports = reproduce(args.ordinary, args.wet)
    if args.output:
        args.output.mkdir(parents=True)
    for name, rows in reports.items():
        text = io.StringIO()
        writer = csv.DictWriter(text, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        data = text.getvalue().encode("ascii")
        if args.output:
            (args.output / name).write_bytes(data)
        elif data != (TABLES / name).read_bytes():
            raise ValueError(f"{name} differs from published table")
        print(name, len(rows), "rows", "written" if args.output else "matched exactly")


if __name__ == "__main__":
    main()

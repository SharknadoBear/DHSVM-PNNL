"""Extract paired 32-step profiles for timing estimates and numerical checks.

Use for low-rank pilot pairs and high-rank profiles with an extra MPI STRIPED
control. Repeat --profile if needed. Supply both independently verified binary
hashes. Each input log must be next to the corresponding job directory.
"""
import argparse
import csv
from pathlib import Path
import re
import sys

import extract as x


def summarize(folder, pnnl, mpi):
    log = folder.with_suffix(".log").read_text(encoding="utf-8")
    parts = re.split(r"^Testing (\S+) (\d+)\s*$", log, flags=re.M)
    labels = parts[1::3]
    expected = {"reference-STRIPED", "mpi-BALANCED"}
    x.require(set(labels) in (expected, set(x.SPECS)) and len(set(labels)) == len(labels)
              and len(set(parts[2::3])) == 1 and "all.sha256: OK" in parts[0],
              "Missing, duplicate or unmatched pilot configurations")
    ranks = int(parts[2])
    x.require(ranks in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512), "Unexpected rank count")
    results, data = {}, {}
    for spec, block in zip(labels, parts[3::3], strict=True):
        run = dict(ranks=ranks, product=x.SPECS[spec])
        tables = {k: [] for k in ("timing", "phases", "traffic")}
        folder_run = folder / spec
        files = x.products(folder_run, spec, block, pnnl=pnnl, mpi=mpi)
        x.profile(block, run, tables)
        data[spec] = x.hydrology(folder_run / "output")
        x.v.check_streamflow(folder_run / "output/Budget.csv",
                             folder_run / "output/Streamflow.Only", x.RECORDS)
        variant, layout = spec.split("-")
        results[spec] = dict(variant=variant, layout=layout, steps=x.STEPS,
                             **tables["timing"][0], **files)
    for spec, row in results.items():
        tables = {k: [] for k in ("water", "gauges", "outlets")}
        x.compare(dict(ranks=ranks, product=row["product"]), data[spec],
                  data["reference-STRIPED"], tables)
        row["residual_pct"] = tables["water"][0]["signed_residual_pct"]
        row["residual_change_pct"] = tables["water"][0]["signed_change_pct"]
        row["max_volume_pct"] = max((abs(g["signed_volume_pct"]) for g in tables["gauges"]), default=0)
        row["max_step_pct_of_peak"] = max((g["max_error_pct_of_peak"] for g in tables["gauges"]), default=0)
    return list(results.values())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pnnl", required=True, type=x.digest)
    p.add_argument("--mpi", required=True, type=x.digest)
    p.add_argument("--profile", required=True, action="append", type=Path)
    a = p.parse_args()
    if len({f.resolve() for f in a.profile}) != len(a.profile):
        p.error("Repeated job directory")
    rows = [row for path in a.profile for row in summarize(path, a.pnnl, a.mpi)]
    writer = csv.DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

"""Compare short engineering fixtures. Never count them as annual replicates."""
import argparse
import csv
from pathlib import Path
import numpy as np


def load(folder):
    with (folder / "Budget.csv").open() as src:
        data = list(csv.DictReader(src))
    steps = [int(r["step"]) for r in data]
    if not data or steps != list(range(1, len(data) + 1)):
        raise ValueError("incomplete budget")
    values = {k: np.array([float(r[k]) for r in data]) for k in data[0] if k != "timestamp"}
    if not all(np.isfinite(v).all() for v in values.values()) or not (values["dt_s"] == 10800).all():
        raise ValueError("invalid records")
    with (folder / "Outlets.csv").open() as src:
        out = list(csv.DictReader(src))
    if len(out) != len(data):
        raise ValueError("outlet length")
    reaches = sorted(k for k in out[0] if k.startswith("reach_"))
    if not reaches:
        raise ValueError("no terminal reach")
    for a, b in zip(data, out):
        if a["timestamp"] != b["timestamp"] or a["step"] != b["step"]:
            raise ValueError("outlet timestamps")
        if not np.isclose(sum(float(b[k]) for k in reaches),float(a["outlet_m3"]), rtol=1e-12):
            raise ValueError("outlet sum")
    return [r["timestamp"] for r in data], values, reaches


def compare(ref, run):
    ts, a, outlets = ref
    times, b, reaches = load(run)
    gauges = [k for k in a if k.startswith("USGS_") or k=="Chiwawa"]
    if not gauges or ts != times or outlets != reaches or a.keys()!=b.keys():
        raise ValueError("record mismatch")
    if not np.array_equal(a["active_cells"],b["active_cells"]):
        raise ValueError("cell mismatch")
    peak = max(np.max(abs(b[k]-a[k]))/max(np.max(a[k]),1e-30) for k in gauges)
    volume = max(abs(b[k].sum()-a[k].sum())/max(a[k].sum(),1e-30) for k in gauges)
    residual = b["combined_residual_m3"].sum()
    print(run, "steps", len(ts), "gauges", len(gauges), "outlets", len(outlets),
          "max_step_fraction", peak, "max_volume_fraction",volume,
          "residual_m3",residual,"residual_fraction",residual/a["precip_m3"].sum())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("others",type=Path,nargs="+")
    args=parser.parse_args()
    ref=load(args.reference)
    compare(ref,args.reference)
    for path in args.others:
        compare(ref,path)

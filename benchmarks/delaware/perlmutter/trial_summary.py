"""Summarize paired 120-step tuning trials and verify each recorded digest."""
import argparse
import csv
from datetime import datetime, timedelta
import hashlib
from pathlib import Path
import re
import sys

ORDER = ("base", "raster", "land", "combined", "control")
START = datetime(2012, 4, 1)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def extract(path):
    log = path.with_suffix(".log").read_text(errors="replace")
    parts = re.split(r"(?m)^Testing ", log)[1:]
    expected = [*ORDER, *reversed(ORDER)]
    if len(parts) != len(expected):
        raise ValueError("expecting two trial passes")
    baseline = None
    for i, (part, kind) in enumerate(zip(parts, expected)):
        first, content = part.split("\n", 1)
        trial, layout, ranks, repeat = first.split()
        if (trial != kind or int(repeat) != i//5+1 or
                layout != ("STRIPED" if kind=="control" else "BALANCED")):
            raise ValueError("trial order differs")
        def one(prefix):
            matches = [line for line in content.splitlines() if line.startswith(prefix)]
            if len(matches) != 1:
                raise ValueError(f"expected one {prefix} in {first}")
            return matches[0]
        def params(prefix):
            return dict(item.split("=",1) for item in one(prefix)[len(prefix):].split())
        one("RUN COMPLETE")
        clock = params("DHSVM_WALL ")
        weights = one("DHSVM_WEIGHTS ")
        if i == 0:
            identity = (ranks, weights)
        if (clock["steps"]!="120" or (ranks, weights)!=identity
                or "stations=885 consistent=1" not in weights
                or "active=4116905 " not in weights or "missing=0 out_of_tolerance=0" not in weights):
            raise ValueError("trial changed the meteorology or interval count")
        directory = path / (kind + "-" + repeat)
        hashes = {}
        for line in (directory/"results.sha256").read_text().splitlines():
            sha, name = line.split()
            if not re.fullmatch("[0-9a-f]{64}", sha) or name in hashes:
                raise ValueError("bad output inventory")
            hashes[name] = sha
        for name in ("run.in", "output/Budget.csv", "output/Outlets.csv", "output/Streamflow.Only"):
            file = directory/name
            if (name in ("run.in","output/Budget.csv") or file.exists()) and digest(file)!=hashes[name]:
                raise ValueError("digest mismatch")
        with (directory/"output/Budget.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        if len(rows)!=120 or any(row["timestamp"]!=(START+timedelta(hours=3*k)).isoformat()
                                 for k,row in enumerate(rows)):
            raise ValueError("wrong trial timestamps")
        if not baseline:
            baseline = hashes
        yield dict(ranks=ranks, trial=trial, layout=layout, repeat=repeat,
                   init_s=params("DHSVM_INIT ")["seconds"], loop_s=clock["seconds"],
                   launch_s=params("DHSVM_LAUNCH ")["seconds"], excluded_s=clock["excluded"],
                   step_init_max_s=params("DHSVM_PHASE step_init ")["max"],
                   vertical_max_s=params("DHSVM_PHASE vertical ")["max"],
                   subsurface_max_s=params("DHSVM_PHASE subsurface ")["max"],
                   residual_m3=sum(float(row["combined_residual_m3"]) for row in rows),
                   identical_to_base=baseline==hashes, budget_sha256=hashes["output/Budget.csv"],
                   outlets_sha256=hashes["output/Outlets.csv"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories",type=Path,nargs="+")
    args=parser.parse_args()
    data=[row for folder in args.directories for row in extract(folder)]
    writer=csv.DictWriter(sys.stdout,fieldnames=list(data[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)

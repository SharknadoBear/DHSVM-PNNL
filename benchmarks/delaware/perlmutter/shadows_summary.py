"""Check repeated-month shading trials before the Delaware benchmark.

Use each shadows-ID directory with its sibling log and the full output budget
from base-1. Keep all manifests, both sets of file digests, state inventories,
run.in and rank timing files. Additional staged outputs are verified if present.
"""
import argparse
import csv
from datetime import datetime
from pathlib import Path
import re
import sys

import cost_summary as cost
from cost_summary import require
from measure import INVENTORY, inventory, sha
import stream_summary as stream


def extract(path):
    log = path.with_suffix(".log").read_text(errors="replace")
    preamble, *blocks = re.split(r"(?m)^Testing ", log)
    require(len(blocks) == 4 and log.strip().endswith("MATCHED ALL FOUR RUNS")
            and preamble.splitlines().count("all.sha256: OK") == 1
            and preamble.splitlines().count("seed01.sha256: OK") == 1, "incomplete shade experiment")
    raw = INVENTORY.read_bytes().replace(b"\r\n", b"\n")
    seed = INVENTORY.with_name("seed01.sha256").read_bytes().replace(b"\r\n", b"\n")
    states = {k: v for k, v in inventory(raw.decode()).items() if k.startswith("state/")}
    binaries, rows = {}, []
    for spec, block in zip(stream.ORDER, blocks, strict=True):
        trial, repeat = spec.split("-")
        folder = path / spec
        lines = block.splitlines()
        label, layout, size = lines[0].split()
        ranks = int(size)
        require(spec == label and layout == "BALANCED" and ranks in (128, 256, 512)
                and lines.count("PILOT COMPLETE") == lines.count("END OF MODEL RUN") == 1,
                "unexpected layout or incomplete run")
        manifest = (folder / "manifest.txt").read_text()
        files = inventory(manifest)
        binary, case, lead, state, *names = files
        state_file = (folder / state).read_bytes() if state == "state.sha256" else b""
        require(manifest in block and binary.endswith(f"/{trial}/model/DHSVM/sourcecode/DHSVM")
                and f"{files[binary]}  {binary}" in preamble.splitlines()
                and case.endswith("/all.sha256") and files[case] == sha(raw)
                and lead.endswith("/seed01.sha256") and files[lead] == sha(seed)
                and state_file and files[state] == sha(state_file)
                and inventory(state_file.decode()) == {name: files[name] for name in names} == states,
                "input mismatch")
        require(binaries.setdefault(trial, files[binary]) == files[binary], "changed executable")
        library, = re.findall(r"(?m)^\s*libmpi_\S+ => (\S+)", block)
        products = inventory((folder / "results.sha256").read_text())
        totals = inventory((folder / "totals.sha256").read_text())
        require(products.keys() == set(cost.FILES) and totals.keys() == stream.TOTALS.keys(),
                "unexpected files")
        for name, digest in (products | totals).items():
            if name == "run.in" or (folder / name).exists():
                require(cost.v.sha256(folder / name) == digest, f"changed product {name}")
        deck = (folder / "run.in").read_text(encoding="latin-1")
        for key, value in [("Model Start", "04/01/2010-00"), ("Model End", "03/31/2012-21"),
                           ("Shading", "TRUE"), ("Decomposition", "BALANCED")]:
            require(re.findall(rf"(?mi)^{key}\s*=\s*(\S+)", deck) == [value], f"wrong {key}")
        identity = (ranks, library, products, totals)
        if not rows:
            baseline = identity
            _, budget = cost.hydrology(folder, start=datetime(2010, 4, 1), spin=2920, steps=2928)
        require(identity == baseline, "changed rank count, runtime, deck or model output")
        rows.append(dict(ranks=ranks, trial=trial, repeat=int(repeat),
                         **stream.timing(folder, block, ranks, steps=2928), **budget,
                         binary_sha256=files[binary], deck_sha256=products["run.in"],
                         budget_sha256=products["output/Budget.csv"],
                         outlets_sha256=products["output/Outlets.csv"],
                         streamflow_sha256=products["output/Streamflow.Only"],
                         **{key + "_sha256": totals[name] for name, key in stream.TOTALS.items()}))
    require(len(set(binaries.values())) == 2, "same binary for both options")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", type=Path, nargs="+")
    data = [r for directory in parser.parse_args().directories for r in extract(directory)]
    writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)

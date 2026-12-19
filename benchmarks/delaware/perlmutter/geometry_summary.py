"""Read a 512-rank geometry experiment. Use the directory with a sibling .log."""
import argparse
import csv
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
    order = ("strips-1", "tiles-1", "tiles-2", "strips-2")
    require(len(blocks) == len(order) and log.strip().endswith("GEOMETRY COMPLETE")
            and preamble.splitlines().count("all.sha256: OK") == 1, "incomplete experiment")
    raw = INVENTORY.read_bytes().replace(b"\r\n", b"\n")
    states = {k: v for k, v in inventory(raw.decode()).items() if k.startswith("state/")}
    rows = []
    for spec, block in zip(order, blocks, strict=True):
        folder = path / spec
        trial, repeat = spec.split("-")
        layout = "STRIPED" if trial == "strips" else "BALANCED"
        lines = block.splitlines()
        require(lines[0] == f"{spec} {layout} 512" and
                lines.count("PILOT COMPLETE") == lines.count("END OF MODEL RUN") == 1,
                "unexpected order or incomplete run")
        manifest = (folder / "manifest.txt").read_text()
        files = inventory(manifest)
        binary, case, *names = files
        require(manifest in block and binary.endswith("/model/DHSVM/sourcecode/DHSVM")
                and preamble.splitlines().count(binary + ": OK") == 1
                and case.endswith("/all.sha256") and files[case] == sha(raw)
                and {name: files[name] for name in names} == states, "input mismatch")
        library, = re.findall(r"(?m)^\s*libmpi_\S+ => (\S+)", block)
        deck, hashes = cost.inventory(folder, layout)
        values, water = cost.hydrology(folder)
        counts, _ = stream.activity(block, cost.RANKS)
        require(counts[:2] == (["9314", "6759"] if trial == "strips" else ["8184", "7904"]),
                "active cells differ from the screened partition")
        clocks = cost.timings(folder, block)
        identity = (files, library, deck)
        if not rows:
            baseline, controls = values, identity
        require(controls == identity, "models differ beyond decomposition")
        rows.append(dict(ranks=cost.RANKS, layout=layout, repeat=int(repeat),
                         **(clocks | stream.timing(folder, block, cost.RANKS)), **water,
                         **cost.errors(values, baseline), binary_sha256=files[binary],
                         deck_sha256=hashes["run.in"], budget_sha256=hashes["output/Budget.csv"],
                         outlets_sha256=hashes["output/Outlets.csv"],
                         streamflow_sha256=hashes["output/Streamflow.Only"]))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    rows = extract(parser.parse_args().directory)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

"""Check the six 512-rank cost pilots. Run python cost_summary.py cost-ID > summary.csv.

Stage the sibling cost-ID.log and each run's run.in, results.sha256, RankTimings.csv
and output/Budget.csv. Optional outlet and streamflow copies are hashed if present.
Keep tiles.log (grep '^TILE' run.log) to verify the cost map was applied. Individual
tile lines can be lost to interleaved rank output. The CSV reports observed counts.
Only phases and gauges use July–October 2012. MPI counters include April–June.
"""
import argparse
import csv
from datetime import datetime
import json
import math
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))
import validate as v

ORDER = ("ordinary-1", "weighted-1", "strips-1", "strips-2", "weighted-2", "ordinary-2")
START = datetime(2012, 4, 1)
SPIN, STEPS, RANKS = 728, 984, 512
TOTAL = SPIN + STEPS
PHASES = ("step_init", "vertical", "subsurface", "channel", "surface", "output")
FILES = ("run.in", "output/Budget.csv", "output/Outlets.csv", "output/Streamflow.Only")
GAUGES = {site: "USGS_" + site for site in v.SITES}
WEIGHTS = dict(stations="885", consistent="1", catalog="2197a75293091d6e",
               catalog_max="2197a75293091d6e", active=str(v.CELLS), nonzero="9141608",
               weight_sum="1049822547", missing="0", out_of_tolerance="0",
               weights_xor="46ff9b78015b5811", weights_sum="d39bb302d32c4a75")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def params(block, prefix):
    line, = [line for line in block.splitlines() if line.startswith(prefix + " ")]
    pairs = line[len(prefix):].split()
    values = dict(pair.split("=", 1) for pair in pairs)
    require(len(values) == len(pairs), f"duplicate {prefix} counter")
    return values


def seconds(value):
    value = float(value)
    require(math.isfinite(value) and value >= 0, "invalid time")
    return value


def training(preamble):
    stamp = params(preamble, "DHSVM_COST")
    manifest, _ = json.JSONDecoder().raw_decode(preamble[preamble.index("\n{") + 1:])
    pilot, = manifest["pilots"]
    sha = manifest["cost_sha256"]
    require(re.fullmatch("[0-9a-f]{64}", sha) and
            stamp == dict(cells=str(v.CELLS), pilots="1", sha256=sha)
            and manifest["phase"] == "vertical" and manifest["shape"] == [4681, 1931]
            and manifest["active_cells"] == v.CELLS and pilot["ranks"] == RANKS
            and pilot["steps"] == SPIN and pilot["first_date"] == "2012-04-01"
            and pilot["last_date"] == "2012-06-30", "wrong training window or cost map")
    return sha, manifest["diagnostics"]["sum_integer_cost"]


def inventory(folder, layout):
    hashes = {}
    for line in (folder / "results.sha256").read_text().splitlines():
        sha, name = line.split()
        require(name in FILES and name not in hashes and re.fullmatch("[0-9a-f]{64}", sha),
                "invalid checksum inventory")
        hashes[name] = sha
    require(set(hashes) == set(FILES), "incomplete checksum inventory")
    for name in FILES:
        path = folder / name
        if name in FILES[:2] or path.exists():
            require(v.sha256(path) == hashes[name], f"digest mismatch for {name}")
    deck = (folder / "run.in").read_text(encoding="latin-1")
    expected = {"Model Start": "04/01/2012-00", "Model End": "10/31/2012-21",
                "Time Step": "3", "Decomposition": layout, "Number of Model States": "0"}
    for key, value in expected.items():
        matches = re.findall(rf"(?mi)^[ \t]*{key}[ \t]*=[ \t]*([^#\n]*)", deck)
        require([s.strip() for s in matches] == [value], f"unexpected deck {key}")
    normalized = re.sub(r"(?mi)^([ \t]*Decomposition[ \t]*=).*", r"\1", deck)
    return normalized, hashes


def tile_counts(folder, trial, total_cost):
    path = folder / "tiles.log"
    if not path.exists():
        path = folder / "run.log"
    if not path.exists():
        return None, None
    text = path.read_text(errors="replace")
    counts = {}
    for key, width in (("TILE", 6), ("TILE_COST", 2)):
        rows = {}
        for line in text.splitlines():
            fields = line.split()
            if fields[:1] != [key] or len(fields) != width + 1 or not all(
                    item.isdecimal() for item in fields[1:]):
                continue
            rank, *values = map(int, fields[1:])
            require(0 <= rank < RANKS and rank not in rows and values[-1] > 0,
                    f"invalid {key} rank or weight")
            rows[rank] = values[-1]
        expected = trial == "weighted" if key == "TILE_COST" else trial != "strips"
        require(bool(rows) == expected, f"unexpected or missing {key}")
        if len(rows) == RANKS:
            require(sum(rows.values()) == (total_cost if key == "TILE_COST" else v.CELLS),
                    f"{key} sum mismatch")
        counts[key] = len(rows)
    return counts["TILE"], counts["TILE_COST"]


def timings(folder, block):
    require(params(block, "DHSVM_WEIGHTS") == WEIGHTS, "meteorology mismatch")
    clock = params(block, "DHSVM_WALL")
    require(clock["steps"] == str(STEPS), "wrong held-out clock")
    row = dict(steps=STEPS, init_s=seconds(params(block, "DHSVM_INIT")["seconds"]),
               spin_s=seconds(clock["spin"]), loop_s=seconds(clock["seconds"]),
               excluded_s=seconds(clock["excluded"]),
               launch_s=seconds(params(block, "DHSVM_LAUNCH")["seconds"]))
    require(0 < row["loop_s"] < row["launch_s"] and row["spin_s"] > 0
            and row["init_s"] > 0 and row["excluded_s"] > 0, "inconsistent clocks")
    with (folder / "RankTimings.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        require(next(reader, []) == ["rank", *PHASES], "wrong rank header")
        values = []
        for rank, fields in enumerate(reader):
            require(len(fields) == 7 and fields[0] == str(rank), "wrong rank sequence")
            values.append(list(map(seconds, fields[1:])))
    require(len(values) == RANKS and block.count("DHSVM_PHASE ") == len(PHASES),
            "missing ranks or phases")
    for phase, column in zip(PHASES, zip(*values)):
        logged = params(block, "DHSVM_PHASE " + phase)
        mean, peak = math.fsum(column) / RANKS, max(column)
        for stat, x in (("min", min(column)), ("mean", mean), ("max", peak)):
            require(math.isclose(seconds(logged[stat]), x, abs_tol=1e-9, rel_tol=1e-11),
                    f"{phase} differs from rank timings")
        require(0 < mean <= peak <= row["loop_s"] + 1e-9, "phase exceeds clock")
        row[phase + "_max_s"] = peak
        if phase == "vertical":
            row.update(vertical_mean_s=mean, vertical_max_over_mean=peak / mean)
    require(block.count("DHSVM_COMM ") == 2, "expected two communication profiles")
    row["comm_steps"] = TOTAL
    for phase in ("subsurface", "surface"):
        comm = params(block, "DHSVM_COMM type=" + phase)
        messages, floats, size = (int(comm["offrank_" + k]) for k in ("messages", "floats", "bytes"))
        lo, mean, hi = (seconds(comm["wait_" + k + "_s"]) for k in ("min", "mean", "max"))
        require(int(comm["ranks"]) == RANKS and int(comm["calls"]) == TOTAL and
                0 < messages <= floats and size == 4 * floats and lo <= mean <= hi
                and not messages % TOTAL and not floats % TOTAL, f"invalid {phase} counters")
        row.update({phase + "_messages": messages, phase + "_bytes": size,
                    phase + "_wait_mean_s": mean, phase + "_wait_max_s": hi})
    return row


def hydrology(folder, *, start=START, spin=SPIN, steps=STEPS):
    series = {site: [] for site in GAUGES}
    residual, precip, outlet = [], [], []
    previous = None
    with (folder / "output/Budget.csv").open(newline="") as stream:
        reader = csv.DictReader(stream)
        header = reader.fieldnames or []
        require(header[:len(v.HEADER)] == v.HEADER and len(header) == len(v.HEADER) + len(GAUGES)
                and set(header[len(v.HEADER):]) == set(GAUGES.values()), "wrong budget schema")
        for k, record in enumerate(reader):
            previous, gauge = v.validate_row(record, previous, GAUGES, start + k * v.DT, k + 1)
            if k >= spin:
                residual.append(previous["combined_residual"])
                precip.append(previous["precip"])
                outlet.append(previous["outlet"])
                for site, volume in gauge.items():
                    series[site].append(volume)
    require(len(residual) == steps and math.fsum(precip) > 0 and math.fsum(outlet) > 0,
            "incomplete or dry budget")
    return series, dict(residual_m3=math.fsum(residual), precip_m3=math.fsum(precip),
                        outlet_m3=math.fsum(outlet))


def errors(series, baseline):
    volume, peak, discharge = [], [], []
    for site, ref in baseline.items():
        require(max(ref) > 0, f"zero reference flow for {site}")
        test = series[site]
        volume.append(abs(math.fsum(test) - math.fsum(ref)) / math.fsum(ref))
        worst = max(abs(x - y) for x, y in zip(test, ref, strict=True))
        peak.append(worst / max(ref))
        discharge.append(worst / v.DT.total_seconds())
    return dict(gauges=len(series), max_abs_volume_pct=100 * max(volume),
                max_step_pct_of_peak=100 * max(peak), max_abs_step_m3s=max(discharge))


def extract(path):
    preamble, *blocks = re.split(r"(?m)^Testing ", path.with_suffix(".log").read_text(errors="replace"))
    require(len(blocks) == len(ORDER), "expected six cost pilots")
    cost_hash, total_cost = training(preamble)
    rows = []
    for spec, block in zip(ORDER, blocks):
        trial, repeat = spec.split("-")
        layout = "STRIPED" if trial == "strips" else "BALANCED"
        lines = block.splitlines()
        require(lines[0] == f"{spec} {layout}" and lines.count("PILOT COMPLETE") == 1
                and lines.count("END OF MODEL RUN") == 1, "unexpected order or incomplete run")
        folder = path / spec
        deck, hashes = inventory(folder, layout)
        tiles, costs = tile_counts(folder, trial, total_cost)
        clocks = timings(folder, block)
        series, budget = hydrology(folder)
        if not rows:
            reference_deck, baseline = deck, series
        require(deck == reference_deck, "input differs beyond decomposition")
        rows.append(dict(ranks=RANKS, trial=trial, layout=layout, repeat=int(repeat),
                         tiles_seen=tiles, tile_costs_seen=costs, **clocks, **budget,
                         **errors(series, baseline), cost_sha256=cost_hash if trial == "weighted" else "",
                         deck_sha256=hashes["run.in"], budget_sha256=hashes["output/Budget.csv"]))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    try:
        data = extract(parser.parse_args().directory)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        parser.error(str(exc))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)

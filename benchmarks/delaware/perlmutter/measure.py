"""Verify one formal Delaware receipt and print one timing CSV row.

python measure.py annual-ID run.json [--script run.sbatch] [--require-outputs]

Keep annual-ID.log next to the directory. Use the JSON printed by render.py.
Stage manifest.txt, state.sha256, results.sha256, snapshots.sha256 and run.in.
Stage all field files or leave them on the cluster. Bulk output files
are checked whenever present. Group-shim runs also need --script and run.log.
'seconds' is the annual net rank maximum. Add
revision and validation results separately before using scaling.py.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import render

INVENTORY = Path(__file__).resolve().parents[1] / "manifests/all.sha256"
CELLS = 4116905
PHASES = ("step_init", "vertical", "subsurface", "channel", "surface", "output")
PRODUCTS = {"run.in": "deck", "output/Budget.csv": "budget", "output/Outlets.csv": "outlets",
            "output/Streamflow.Only": "streamflow"}
WEIGHTS = dict(stations="885", consistent="1", catalog="2197a75293091d6e",
               catalog_max="2197a75293091d6e", active=str(CELLS), nonzero="9141608",
               weight_sum="1049822547", missing="0", out_of_tolerance="0",
               weights_xor="46ff9b78015b5811", weights_sum="d39bb302d32c4a75")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def file_sha(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def inventory(text):
    result = {}
    for line in text.splitlines():
        value, sep, name = line.partition("  ")
        require(sep and name and name not in result and re.fullmatch("[a-f0-9]{64}", value),
                "malformed or duplicate SHA-256 entry")
        result[name] = value
    return result


def one(lines, prefix):
    matches = [line for line in lines if line.startswith(prefix)]
    require(len(matches) == 1, f"expected exactly one {prefix}")
    return matches[0]


def params(lines, key):
    fields = one(lines, key + " ").split()[len(key.split()):]
    values = dict(token.split("=", 1) for token in fields)
    require(len(values) == len(fields), f"duplicate {key} counter")
    return values


def manifest(folder, lines, year, seed_inventory=None):
    # Normalize Git checkouts with CRLF. The model consumes the LF inventory.
    raw = INVENTORY.read_bytes().replace(b"\r\n", b"\n")
    frozen = inventory(raw.decode())
    data = (folder / "manifest.txt").read_text()
    require(data.splitlines() == [s for s in lines if re.match("[a-f0-9]{64}  ", s)],
            "run log and inner manifest disagree")
    recorded = inventory(data)
    binary, case, state, *names = recorded
    require(binary.endswith("/model/DHSVM/sourcecode/DHSVM") and case.endswith("/all.sha256")
            and state == "state.sha256" and recorded[case] == sha(raw), "wrong case or executable")
    for key in ("all.sha256", binary, state):
        require(lines.count(key + ": OK") == 1, "missing or repeated digest confirmation")
    files = (folder / state).read_bytes()
    expected = [f"state/{kind}.State.04.01.{year}.00.00.00" + ("" if kind == "Channel" else ".bin")
                for kind in ("Channel", "Interception", "Snow", "Soil")]
    require(names == expected and files == "".join(f"{recorded[n]}  {n}\n" for n in names).encode()
            and recorded[state] == sha(files), "state inventory or digest mismatch")
    if seed_inventory is not None:
        require(year == 2012, "a lead-in state requires continuous mode")
        # Pin the selected PNNL seed output independently of the launch receipt.
        source = inventory(seed_inventory.read_bytes().decode().replace("\r\n", "\n"))
        require(source == {n.replace("state/", "output/", 1): recorded[n] for n in names},
                "state differs from selected lead-in")
    elif year == 2012:
        require(all(recorded[n] == frozen[n] for n in names), "wrong cold start")
    return recorded[binary], recorded[case], recorded[state], frozen["spinup.in"]


def snapshots(folder, lines, ranks, script):
    """Bind the rank-file inventory to the Slurm log, even for compact transfers."""
    path = folder / "snapshots.sha256"
    token = "DHSVM_FIELD_RECEIPT"
    if (not path.exists() and not any(token in line for line in lines)
            and (script is None or token.encode() not in script.read_bytes())):
        return  # Development receipts predate the snapshot manifest.
    require(path.is_file(), "missing snapshots.sha256")
    raw = path.read_bytes()
    require(one(lines, token) == f"{token} {sha(raw)}  snapshots.sha256",
            "snapshot receipt digest or filename mismatch")
    hashes = inventory(raw.decode("ascii"))
    expected = [f"output/fields-{date}-r{rank:06d}.bin"
                for date in sorted(render.DATES) for rank in range(ranks)]
    require(list(hashes) == expected, "snapshot names or rank order differ from the frozen schedule")
    staged = {p.relative_to(folder).as_posix() for p in (folder / "output").glob("fields-*")}
    if staged:
        require(staged == hashes.keys(), "incomplete or unexpected staged snapshots")
        for name, digest in hashes.items():
            require(file_sha(folder / name) == digest, f"wrong digest for {name}")


def products(folder, lines, layout, year, original, require_outputs):
    hashes = inventory((folder / "results.sha256").read_text())
    require(hashes.keys() == PRODUCTS.keys(), "wrong set of result files")
    checked = 0
    for name in PRODUCTS:
        path = folder / name
        if name == "run.in" or require_outputs or path.exists():
            require(file_sha(path) == hashes[name], f"wrong digest for {name}")
            checked += name != "run.in"

    # Undo only the four edits permitted by annual.sbatch.in and verify every
    # remaining byte against the archived spin-up deck.
    deck = (folder / "run.in").read_bytes()
    for key, actual, before in (("Model Start", f"04/01/{year}-00", "04/01/2012-00"),
                                ("Model End", "03/31/2014-21", "03/31/2013-21"),
                                ("Decomposition", layout, None), ("Number of Model States", "0", "1")):
        entry = f"{key} = {actual}"
        require(one(lines, key + " ") == entry and deck.splitlines().count(entry.encode()) == 1,
                f"unexpected {key}")
        deck = deck.replace((entry + "\n").encode(), b"" if before is None else f"{key} = {before}\n".encode())
    require(sha(deck) == original, "deck differs from the frozen case")
    return dict(bulk_files_verified=checked, **{k + "_sha256": hashes[n] for n, k in PRODUCTS.items()})


def renderer(report, script, lines, run, binary, case, state):
    # Infer the renderer's common input identity from the actual linked MPICH,
    # met-weight signature and verified case and initial-state inventories.
    libs = [s for s in lines if "libmpi_" in s]
    require(len(libs) == 1, "expected one linked MPI library")
    version, = re.findall(r"/mpich/([0-9]+\.[0-9]+\.[0-9]+)/", libs[0])
    secs = report["requested_node_seconds"]
    nodes = (run["ranks"] + 127) // 128
    require(type(secs) is int and secs % (nodes * 60) == 0, "invalid requested allocation")
    hours, minutes = divmod(secs // (nodes * 60), 60)
    config = dict(mode=run["mode"], version=version, snapshots=",".join(render.DATES),
                  sha=case, state_hash=state, catalog=WEIGHTS["catalog"], wxor=WEIGHTS["weights_xor"],
                  wsum=WEIGHTS["weights_sum"], case="case", state="state", tools="tools")
    build = "build"
    require(re.fullmatch("[0-9a-f]{64}", report["script_sha256"]), "invalid script digest")
    require(("group_shim_sha256" in report) == ("group_shim_path" in report),
            "incomplete group shim metadata")
    if "group_shim_sha256" in report:
        require(script is not None, "a group shim requires the submitted script")
    if script is not None:
        raw = script.read_bytes()
        require(sha(raw) == report["script_sha256"], "script digest mismatch")
        text = raw.decode()
        for key, var in (("case", "casepath"), ("state", "state")):
            config[key], = re.findall(rf'^{var}="\$root/([^"]+)"$', text, re.M)
        build, = re.findall(r'^bin="\$root/([^"]+)/model/DHSVM/sourcecode/DHSVM"$', text, re.M)
        config["tools"], = re.findall(r'python3 "\$root/([^"]+)/collate_snapshots.py"', text)
        if "group_shim_sha256" in report:
            config["group_shim_path"], = re.findall(r'^group_shim="\$root/([^"]+)"$', text, re.M)
            config["group_shim_sha256"] = report["group_shim_sha256"]
    config[run["variant"]] = dict(path=build, hash=binary)
    _, expected = render.make_job(config, run["variant"], run["layout"], run["ranks"],
                                  run["repeat"], f"{hours:02}:{minutes:02}:00")
    for key, value in expected.items():
        if key != "script_sha256" or script is not None:
            require(type(report[key]) is type(value) and report[key] == value, f"report differs at {key}")
    return dict(nodes=nodes, input_hash=expected["input_hash"], binary_sha256=binary,
                case_sha256=case, state_sha256=state, script_sha256=report["script_sha256"],
                group_shim_sha256=expected.get("group_shim_sha256", ""),
                script_verified=int(script is not None))


def group_lifetime(folder, lines, ranks, digest):
    """The loader can ignore a preload. Require active PMPI confirmation on each rank."""
    receipts = [s for s in lines if "DHSVM_GROUP_SHIM" in s]
    require(receipts == ([f"DHSVM_GROUP_SHIM sha256={digest}"] if digest else []),
            "unexpected or missing group shim digest")
    path = folder / "run.log"
    if not digest and not path.exists():
        return
    require(path.is_file(), "group lifetime confirmation requires run.log")
    pending = set(range(ranks)) if digest else set()
    with path.open(errors="replace") as raw:
        for line in raw:
            if "DHSVM_GROUP_LIFETIME" not in line:
                continue
            match = re.fullmatch(r"DHSVM_GROUP_LIFETIME rank=([01]) acquired=([1-9][0-9]*) released=\2",
                                 line.rstrip("\r\n"))
            require(match and int(match[1]) in pending, "invalid or unexpected group lifetime receipt")
            pending.remove(int(match[1]))
    require(not pending, "missing group lifetime confirmation")


def activity(lines, ranks, continuous):
    active = one(lines, "global NumCells")
    match = re.fullmatch(r"global NumCells = (\d+), local Maximum = (\d+), local Minimum = (\d+)", active)
    require(match, "missing active-cell counts")
    count, hi, lo = map(int, match.groups())
    require(count == CELLS and 0 < lo <= hi and hi + (ranks - 1) * lo <= count <= lo + (ranks - 1) * hi,
            "inconsistent active-cell counts")
    require(params(lines, "DHSVM_WEIGHTS") == WEIGHTS, "weather signature mismatch")
    dates = len(render.DATES)
    snapshot = params(lines, "DHSVM_SNAPSHOTS_OK")
    require(snapshot == dict(dates=str(dates), ranks=str(ranks), cells=str(CELLS), files=str(dates * ranks),
                             linked=str(dates * (ranks - 1))), "snapshot count or layout mismatch")
    _, rows, residual, precip, outlet = one(lines, "BUDGET ").split()
    require(int(rows) == (5840 if continuous else 2920)
            and all(math.isfinite(float(x)) for x in (residual, precip, outlet))
            and float(precip) > 0 and float(outlet) > 0, "bad budget summary")
    for text in ("END OF MODEL RUN", "RUN COMPLETE"):
        require(one(lines, text) == text, "incomplete model or job")
    return dict(active_cells=count, local_min=lo, local_max=hi, snapshot_files=dates * ranks,
                budget_rows=int(rows))


def clocks(lines, continuous):
    wall = params(lines, "DHSVM_WALL")
    row = dict(steps=int(wall["steps"]), seconds=float(wall["seconds"]), spin_s=float(wall["spin"]),
               excluded_s=float(wall["excluded"]), init_s=float(params(lines, "DHSVM_INIT")["seconds"]),
               launch_s=float(params(lines, "DHSVM_LAUNCH")["seconds"]))
    require(row["steps"] == 2920 and all(math.isfinite(t) for t in row.values())
            and (row["spin_s"] > 0 if continuous else row["spin_s"] == 0)
            and all(0 < row[key] < row["launch_s"] for key in ("seconds", "init_s", "excluded_s"))
            and row["spin_s"] < row["launch_s"], "wrong clock or annual step count")
    require(sum(s.startswith("DHSVM_PHASE ") for s in lines) == len(PHASES), "wrong phase count")
    for phase in PHASES:
        stats = params(lines, "DHSVM_PHASE " + phase)
        lo, mean, hi = (float(stats[name]) for name in ("min", "mean", "max"))
        require(0 <= lo <= mean <= hi <= row["seconds"], f"invalid {phase} statistics")
        for name in ("min", "mean", "max"):
            row[phase + "_" + name + "_s"] = float(stats[name])
    # Distinct ranks can set the individual phase maxima. Only add means.
    require(math.fsum(row[k + "_mean_s"] for k in PHASES) <= row["seconds"] + 1e-8,
            "sum of mean phase times exceeds elapsed time")
    return row


def extract(folder, report, script=None, require_outputs=False, seed_inventory=None):
    lines = folder.with_suffix(".log").read_text(errors="replace").splitlines()
    run = params(lines, "DHSVM_RUN")
    require(set(run) == {"variant", "layout", "ranks", "repeat", "mode"}
            and run["repeat"] in ("1", "2", "3") and run["mode"] in render.EXPERIMENT
            and run["variant"] in ("mpi", "reference"), "expected a formal annual repeat")
    run["ranks"], run["repeat"] = int(run["ranks"]), int(run["repeat"])
    require(run["ranks"] in render.RANKS, "wrong rank count")
    continuous = run["mode"] == "continuous"
    year = 2012 if continuous else 2013
    binary, case, state, original = manifest(folder, lines, year, seed_inventory)
    meta = json.loads(report.read_text(encoding="utf-8-sig"))
    identity = renderer(meta, script, lines, run, binary, case, state)
    group_lifetime(folder, lines, run["ranks"], identity["group_shim_sha256"])
    snapshots(folder, lines, run["ranks"], script)
    return dict(variant=run["variant"], layout=run["layout"], ranks=run["ranks"], repeat=run["repeat"],
                mode=run["mode"], **clocks(lines, continuous), **activity(lines, run["ranks"], continuous),
                **identity, **products(folder, lines, run["layout"], year, original, require_outputs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("report", type=Path, help="JSON from render.py")
    parser.add_argument("--script", type=Path, help="verify exact rendered Slurm script")
    parser.add_argument("--seed-inventory", type=Path, help="states.sha256 from the selected lead-in run")
    parser.add_argument("--require-outputs", action="store_true", help="require all three bulk files")
    args = parser.parse_args()
    try:
        row = extract(args.directory, args.report, args.script, args.require_outputs, args.seed_inventory)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
    writer.writeheader()
    writer.writerow(row)

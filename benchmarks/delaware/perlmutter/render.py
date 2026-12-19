"""Render a reproducible Slurm job without submitting it or charging an account."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
RANKS = tuple(2**i for i in range(10))
TARGETS = (128, 256, 512)
DATES = ("2013060721", "2013100621", "2014021321", "2014033121")
COLD = {"spin", "wet"}
EXPERIMENT = {"year", "continuous"}


def checked(value, pattern):
    if not isinstance(value, str) or not re.fullmatch(pattern, value):
        raise ValueError(f"invalid setting {value!r}")
    return value


def relative(value):
    path = checked(value, r"[a-zA-Z0-9_.-]+(?:/[a-zA-Z0-9_.-]+)*")
    if ".." in path.split("/") or path.startswith("-"):
        raise ValueError("paths must stay below the submission directory")
    return path


def wallminutes(value):
    h, m, s = map(int, checked(value, r"[0-9]{2}:[0-5][0-9]:00").split(":"))
    minutes = 60*h + m
    if not 1 <= minutes <= 2880:
        raise ValueError("expected a 1 minute to 48 hour regular CPU reservation")
    return minutes


def group_shim(script, path, digest):
    """Change only opted-in launches. Keep the preload local to each model process."""
    edits = (
        ('cd "$casepath"', f'group_shim="$root/{path}"\n'
         f'echo "{digest}  $group_shim" | sha256sum --quiet -c -\n'
         f'echo "DHSVM_GROUP_SHIM sha256={digest}"\ncd "$casepath"'),
        ('bash rank.sh "$bin"', 'bash rank.sh "$bin" "$group_shim"'),
        ('exec "$1" "$dir/run.in"', 'exec env LD_PRELOAD="$2" "$1" "$dir/run.in"'),
    )
    for before, after in edits:
        if script.count(before) != 1:
            raise ValueError(f"expected one annual launch fragment {before}")
        script = script.replace(before, after)
    return script


def make_job(config, variant, layout, ranks, repeat, limit):
    minutes = wallminutes(limit)
    mode = config["mode"]
    if mode not in COLD | EXPERIMENT | {"restart"}:
        raise ValueError("unknown mode")
    if ranks not in RANKS or variant not in ("mpi", "reference"):
        raise ValueError("unplanned variant or rank count")
    allowed = {"STRIPED"} if variant == "reference" else {"BALANCED"}
    if variant == "mpi" and ranks in TARGETS:
        allowed.add("STRIPED")
    if layout not in allowed:
        raise ValueError("unplanned or unsupported layout on the Delaware mask")
    if repeat == 0:
        if variant != "reference" or mode == "year":
            raise ValueError("repeat zero is for PNNL input diagnostics")
    elif repeat not in (1, 2, 3) or mode not in EXPERIMENT:
        raise ValueError("expected a formal annual or continuous repeat 1 to 3")
    dates = config["snapshots"].split(",")
    if len(dates) != len(set(dates)):
        raise ValueError("duplicate dates")
    for date in dates:
        datetime.strptime(checked(date, r"[0-9]{10}"), "%Y%m%d%H")
    if repeat and tuple(dates) != DATES:
        raise ValueError("formal comparisons require the four frozen snapshot dates")
    build = config[variant]
    digest = r"[0-9a-f]{64}"
    nodes = (ranks+127)//128
    params = {
        "NODES": nodes, "RANKS": ranks, "LAYOUT": layout, "VARIANT": variant,
        "LIMIT": limit, "MODE": mode, "REPEAT": repeat,
        "BIN": relative(build["path"]), "BIN_HASH": checked(build["hash"], digest),
        "CASE": relative(config["case"]), "SHA": checked(config["sha"], digest),
        "STATE": relative(config["state"]), "STATE_HASH": checked(config["state_hash"], digest),
        "VERSION": checked(config["version"], r"[0-9]+\.[0-9]+\.[0-9]+"),
        "SNAPSHOTS": ",".join(dates), "TOOLS": relative(config["tools"]),
    }
    for key in ("catalog", "wxor", "wsum"):
        params[key.upper()] = checked(config[key], r"[0-9a-f]{16}")
    script = (HERE / "annual.sbatch.in").read_text()
    for k, v in params.items():
        if f"@{k}@" not in script:
            raise ValueError(f"template is missing {k}")
        script = script.replace(f"@{k}@", str(v))
    if re.search("@[A-Z_]+@", script):
        raise ValueError("unfilled template")
    runtime = {}
    if "group_shim_path" in config or "group_shim_sha256" in config:
        if (variant != "reference" or layout != "STRIPED" or ranks not in (1, 2)
                or mode != "continuous" or repeat not in (1, 2, 3)):
            raise ValueError("group shim requires a formal continuous PNNL strip run at one or two ranks")
        path = relative(config.get("group_shim_path"))
        runtime["group_shim_path"] = path
        runtime["group_shim_sha256"] = checked(config.get("group_shim_sha256"), digest)
        script = group_shim(script, path, runtime["group_shim_sha256"])
    # Same identity across layouts. The actual generated deck differs ONLY by decomposition.
    common = {k: params[k] for k in ("SHA", "STATE_HASH", "MODE", "CATALOG", "WXOR",
                                     "WSUM", "SNAPSHOTS", "VERSION")}
    encoded = json.dumps(common, sort_keys=True, separators=(",", ":")).encode()
    meta = {"variant": variant, "layout": layout, "ranks": ranks, "repeat": repeat,
            "mode": mode, "nodes": nodes, "requested_node_seconds": nodes*minutes*60,
            "input_hash": hashlib.sha256(encoded).hexdigest(),
            "binary_sha256": build["hash"], "script_sha256": hashlib.sha256(script.encode()).hexdigest(),
            **runtime}
    return script, meta


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("config", type=Path, help="JSON with frozen case, state and binary identities")
    p.add_argument("variant", choices=("mpi", "reference"))
    p.add_argument("layout", choices=("BALANCED", "STRIPED"))
    p.add_argument("ranks", type=int)
    p.add_argument("repeat", type=int)
    p.add_argument("limit", help="HH:MM:00")
    p.add_argument("output", type=Path, help="new .sbatch path")
    a = p.parse_args()
    script, report = make_job(json.loads(a.config.read_text(encoding="utf-8-sig")), a.variant,
                              a.layout, a.ranks, a.repeat, a.limit)
    with a.output.open("xb") as stream:
        stream.write(script.encode())
    print(json.dumps(report, indent=2))

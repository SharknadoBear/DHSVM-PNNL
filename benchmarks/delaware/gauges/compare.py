"""Aggregate DHSVM Streamflow.Only volumes and score runs on common USGS days."""

import argparse
import csv
import json
import math
from datetime import date, datetime, time, timedelta, timezone
from pathlib import Path
from statistics import fmean
from zoneinfo import ZoneInfo

from fetch import DAY, REQUEST, sha256, write_table

EASTERN = ZoneInfo("America/New_York")


def boundaries(start, end):
    """USGS civil midnights in UTC. Subtractions in local time would ignore DST."""
    return [datetime.combine(start + i * DAY, time.min, EASTERN).astimezone(timezone.utc)
            for i in range((end - start).days + 2)]


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def read_mapping(path, sites):
    rows = read_csv(path)
    mapping = {r["site_no"]: r["record_name"].strip() for r in rows}
    if (len(rows) != len(mapping) or set(mapping) != set(sites)
            or "" in mapping.values() or len(set(mapping.values())) != len(mapping)):
        raise ValueError("Expected exactly one distinct Streamflow.Only record per USGS site")
    return mapping


def daily_means(path, mapping, edges, offset_hours, step, label):
    """Partition each step volume over its overlapping civil days at a uniform rate."""
    clock = timezone(timedelta(hours=offset_hours))
    if step <= timedelta(0) or label not in ("start", "end"):
        raise ValueError("Invalid step length or timestamp convention")
    day_seconds = [(b - a).total_seconds() for a, b in zip(edges, edges[1:])]
    seconds = [0.0] * len(day_seconds)
    totals = {key: [0.0] * len(seconds) for key in mapping}
    previous, index = None, 0
    with path.open(encoding="utf-8-sig") as stream:
        header = stream.readline().split()
        if (not header or header[0] != "DATE" or len(set(header)) != len(header)
                or not set(mapping.values()).issubset(header[1:])):
            raise ValueError(f"{path}: missing or ambiguous Streamflow.Only record names")
        columns = {key: header.index(name) for key, name in mapping.items()}
        for line_num, line in enumerate(stream, 2):
            fields = line.split()
            if not fields:
                continue
            timestamp = datetime.strptime(fields[0], "%m.%d.%Y-%H:%M:%S").replace(tzinfo=clock)
            start = timestamp if label == "start" else timestamp - step
            end = start + step
            if previous is not None and start != previous:
                raise ValueError(f"{path}:{line_num}: gap, duplicate or wrong timestep")
            previous = end
            if end <= edges[0] or start >= edges[-1]:
                continue  # The stock writer can emit a timestamp-only first warm-up row.
            if len(fields) != len(header):
                raise ValueError(f"{path}:{line_num}: incomplete step in evaluation window")
            volumes = {key: float(fields[j]) for key, j in columns.items()}
            if not all(math.isfinite(q) and q >= 0 for q in volumes.values()):
                raise ValueError(f"{path}:{line_num}: nonfinite or negative outflow")
            cursor = max(start, edges[0])
            while cursor < min(end, edges[-1]):
                while edges[index + 1] <= cursor:
                    index += 1
                stop = min(end, edges[index + 1])
                overlap = (stop - cursor).total_seconds()
                seconds[index] += overlap
                for key, volume in volumes.items():
                    totals[key][index] += volume * overlap / step.total_seconds()
                cursor = stop
    if seconds != day_seconds:
        raise ValueError(f"{path}: incomplete model coverage, include padding around civil days")
    return {key: [v / s for v, s in zip(volumes, seconds)] for key, volumes in totals.items()}


def scores(obs, sim):
    """Unweighted daily metrics. Positive bias means simulated discharge is higher."""
    if len(obs) != len(sim) or len(obs) < 2:
        raise ValueError("Need at least two paired observations")
    mo, ms = fmean(obs), fmean(sim)
    so = math.fsum((v - mo)**2 for v in obs)
    ss = math.fsum((v - ms)**2 for v in sim)
    sse = math.fsum((y - x)**2 for x, y in zip(obs, sim))
    r = kge = None
    if so and ss:
        cross = math.fsum((x - mo) * (y - ms) for x, y in zip(obs, sim))
        r = cross / math.sqrt(so * ss)
        if mo:
            kge = 1 - math.hypot(r - 1, math.sqrt(ss / so) - 1, ms / mo - 1)
    return dict(days=len(obs), observed_mean_m3s=mo, simulated_mean_m3s=ms,
                bias_m3s=ms - mo, pbias_pct=100 * (ms - mo) / mo if mo else None,
                rmse_m3s=math.sqrt(sse / len(obs)), pearson_r=r,
                nse=1 - sse / so if so else None, kge_2009=kge)


def compare(root, crosswalk, runs, output, offset, step_hours, label, exclude_estimated):
    manifest = json.loads((root / "source_manifest.json").read_text(encoding="utf-8"))
    request = json.loads(REQUEST.read_text(encoding="utf-8"))
    if request != manifest["request"]:
        raise ValueError("Observation request differs from reference")
    sites = request["sites"]
    mapping = read_mapping(crosswalk, sites)
    start, end = map(date.fromisoformat, (request["start"], request["end"]))
    edges = boundaries(start, end)
    models = {name: daily_means(path, mapping, edges, offset, timedelta(hours=step_hours), label)
              for name, path in runs.items()}
    daily, summary = [], []
    for key in sites:
        name = f"daily/{key}.csv"
        if sha256(root / name) != manifest["outputs_sha256"][name]:
            raise ValueError(f"Observation checksum failed for {key}")
        obs = read_csv(root / name)
        if (len(obs) != len(edges) - 1 or any(r["site_no"] != key or
                r["date"] != (start + i * DAY).isoformat() for i, r in enumerate(obs))):
            raise ValueError(f"Observation grid mismatch for {key}")
        indices = [i for i, r in enumerate(obs) if r["use"] == "1"
                   and not (exclude_estimated and r["estimated"] == "1")]
        observed = [float(obs[i]["discharge_m3s"]) for i in indices]
        for run, series in models.items():
            simulated = [series[key][i] for i in indices]
            summary.append(dict(site_no=key, run=run, **scores(observed, simulated)))
            for i, value, model in zip(indices, observed, simulated):
                daily.append(dict(site_no=key, date=obs[i]["date"], run=run,
                                  day_seconds=int((edges[i + 1] - edges[i]).total_seconds()),
                                  qualifiers=obs[i]["qualifiers"], observed_m3s=value,
                                  simulated_m3s=model, error_m3s=model - value))
    provenance = dict(model_utc_offset_hours=offset, timestep_hours=step_hours,
                      timestamp_label=label, observation_zone=EASTERN.key,
                      exclude_estimated=exclude_estimated, records=mapping,
                      observations_sha256=sha256(root / "source_manifest.json"),
                      model_sha256={k: sha256(v) for k, v in runs.items()})
    output.mkdir(parents=True, exist_ok=False)
    write_table(output / "scores.csv", summary)
    write_table(output / "matched_daily.csv", daily)
    (output / "comparison.json").write_text(json.dumps(provenance, indent=2) + "\n",
                                            encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations", type=Path)
    parser.add_argument("crosswalk", type=Path)
    parser.add_argument("output", type=Path, help="new comparison directory")
    parser.add_argument("--run", action="append", nargs=2, required=True,
                        metavar=("NAME", "STREAMFLOW_ONLY"))
    parser.add_argument("--utc-offset-hours", type=int, required=True,
                        help="fixed model clock offset from UTC, e.g., -5 for EST")
    parser.add_argument("--step-hours", type=int, default=3)
    parser.add_argument("--label", choices=["start", "end"], default="start")
    parser.add_argument("--exclude-estimated", action="store_true")
    args = parser.parse_args()
    cases = {name: Path(path) for name, path in args.run}
    if len(cases) != len(args.run):
        parser.error("Run names must be unique")
    compare(args.observations, args.crosswalk, cases, args.output,
            args.utc_offset_hours, args.step_hours, args.label, args.exclude_estimated)

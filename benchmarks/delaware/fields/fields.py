"""Verify all active DHSVM cells independently of rank layout and snapshot record order."""

import argparse
import csv
import hashlib
import json
import math
import re
from datetime import datetime
from pathlib import Path

import numpy as np

FIELDS = ("moist0", "moist1", "moist2", "moist3", "swe", "runoff",
          "iexcess", "satflow", "detention", "canopy")
RECORD = np.dtype([("cell", "<u4"), ("values", "<f4", (len(FIELDS),))])
PATTERN = re.compile(r"fields-([0-9]{10})-r([0-9]{6})\.bin")
SHAPE = (4681, 1931)
CHUNK = 131072
SCHEMA = "delaware_field_limits_v1"


def inventory(directory):
    """Ranks may differ between runs. Each run must use a consistent set of ranks."""
    snapshots = {}
    for path in sorted(directory.glob("fields-*.bin")):
        match = PATTERN.fullmatch(path.name)
        if not match:
            raise ValueError(f"Invalid snapshot name {path.name}")
        when, rank = match.groups()
        if datetime.strptime(when, "%Y%m%d%H").strftime("%Y%m%d%H") != when:
            raise ValueError(f"Invalid timestamp {when}")
        ranks = snapshots.setdefault(when, [])
        if int(rank) != len(ranks):
            raise ValueError(f"{path}: missing rank before {rank}")
        if path.stat().st_size % RECORD.itemsize:
            raise ValueError(f"Truncated record in {path}")
        ranks.append(path)
    if not snapshots or len({len(paths) for paths in snapshots.values()}) != 1:
        raise ValueError(f"{directory}: no snapshots or inconsistent rank counts")
    return snapshots


def active_index(mask, shape):
    n = math.prod(shape)
    if min(shape) <= 0 or n > np.iinfo(np.int32).max or mask.stat().st_size != n:
        raise ValueError("Expected a one-byte mask on the requested rectangular grid")
    raw = np.fromfile(mask, dtype=np.uint8)
    if raw.max() != 1:
        raise ValueError("Mask must contain active cells and have codes 0 and 1")
    cells = np.flatnonzero(raw).astype(np.int32)
    lookup = np.full(n, -1, dtype=np.int32)
    lookup[cells] = np.arange(cells.size, dtype=np.int32)
    return lookup, cells.size, hashlib.sha256(raw).hexdigest()


def blocks(files, lookup, count, digest):
    """Constrain transient allocations to one chunk of records."""
    seen = np.zeros(count, dtype=bool)
    for path in files:
        with path.open("rb") as stream:
            while data := stream.read(CHUNK * RECORD.itemsize):
                digest.update(data)
                records = np.frombuffer(data, dtype=RECORD)
                cells = records["cell"]
                values = records["values"]
                if cells.max() >= lookup.size:
                    raise ValueError(f"{path}: cell number outside grid")
                indices = lookup[cells]
                if (indices < 0).any():
                    raise ValueError(f"{path}: inactive cell present")
                if (seen[indices].any() or (np.any(cells[1:] <= cells[:-1])
                        and np.unique(cells).size != cells.size)):
                    raise ValueError(f"{path}: duplicate active cell")
                if not np.isfinite(values).all():
                    raise ValueError(f"{path}: nonfinite field value")
                seen[indices] = True
                yield cells, indices, values
    missing = count - int(seen.sum())
    if missing:
        raise ValueError(f"{files[0]}: missing {missing} active cells")


def load_reference(paths, lookup, count):
    values = np.empty((count, len(FIELDS)), dtype="<f4")
    for _, indices, block in blocks(paths, lookup, count, hashlib.sha256()):
        values[indices] = block
    # Canonical digest is independent of rank boundaries and input record ordering.
    digest = hashlib.sha256(values).hexdigest()
    rms = np.sqrt(np.einsum("ij,ij->j", values, values, dtype=np.float64) / count)
    return values, digest, rms


def measure(paths, lookup, ref, rms, limits):
    """Reduce each comparison to per-field results without storing candidate grids."""
    digest = hashlib.sha256()
    stats = [dict(max_abs_error=-1.0, sum_sq=0.0, failed_cells=0,
                  near_abs=0.0, far_rel=0.0, first_failure=None) for _ in FIELDS]
    for cells, indices, block in blocks(paths, lookup, len(ref), digest):
        expected = ref[indices]
        for j, field in enumerate(FIELDS):
            row = stats[j]
            base = expected[:, j].astype(np.float64)
            value = block[:, j].astype(np.float64)
            delta = np.abs(value - base)
            magnitude = np.abs(base)
            k = int(delta.argmax())
            if delta[k] > row["max_abs_error"]:
                row.update(max_abs_error=float(delta[k]), max_cell=int(cells[k]),
                           reference_at_max=float(base[k]), actual_at_max=float(value[k]))
            row["sum_sq"] += float(np.sum(delta * delta))
            if limits is None:
                near = magnitude <= rms[j]
                row["near_abs"] = max(row["near_abs"], float(delta[near].max(initial=0)))
                ratios = delta[~near] / magnitude[~near]
                row["far_rel"] = max(row["far_rel"], float(ratios.max(initial=0)))
            else:
                entry = limits[field]
                tolerance = entry["atol"] + entry["rtol"] * magnitude
                bad = delta > tolerance
                row["failed_cells"] += int(bad.sum())
                if bad.any() and row["first_failure"] is None:
                    i = int(bad.argmax())
                    row.update(first_failure=int(cells[i]), first_error=float(delta[i]),
                               first_limit=float(tolerance[i]))
    for j, row in enumerate(stats):
        row["rmse"] = math.sqrt(row.pop("sum_sq") / len(ref))
        row["ref_rms"] = float(rms[j])
        row.setdefault("first_error", None)
        row.setdefault("first_limit", None)
        if limits is None:
            row["failed_cells"] = None
        else:
            del row["near_abs"], row["far_rel"]
    return stats, digest.hexdigest()


def proposed_limits(rows, safety, ulps):
    if not math.isfinite(safety) or safety < 1 or not math.isfinite(ulps) or ulps < 1:
        raise ValueError("Safety factor and precision multiplier must be finite and at least one")
    eps = float(np.finfo(np.float32).eps)
    least = float(np.finfo(np.float32).smallest_subnormal)
    limits = {}
    for field in FIELDS:
        samples = [r for r in rows if r["field"] == field]
        scale = max(r["ref_rms"] for r in samples)
        near = max(r["near_abs"] for r in samples)
        far = max(r["far_rel"] for r in samples)
        absolute_floor = ulps * max(least, eps * scale)
        relative_floor = ulps * eps
        limits[field] = dict(atol=max(absolute_floor, safety * near),
                             rtol=max(relative_floor, safety * far),
                             max_reference_rms=scale, max_near_absolute_spread=near,
                             max_far_relative_spread=far, absolute_floor=absolute_floor,
                             relative_floor=relative_floor)
    return limits


def read_limits(path, mask_hash, shape, timestamps):
    spec = json.loads(path.read_bytes())
    if (spec.get("schema", SCHEMA) != SCHEMA
            or spec.get("mask_sha256", mask_hash) != mask_hash
            or spec.get("shape", list(shape)) != list(shape)
            or spec.get("timestamps", timestamps) != timestamps):
        raise ValueError("Tolerance calibration is for a different mask, grid or snapshot set")
    limits = spec.get("limits", {})
    if set(limits) != set(FIELDS):
        raise ValueError("Need limits for exactly the ten recorded fields")
    for field, item in limits.items():
        for key in ("atol", "rtol"):
            value = item.get(key)
            if type(value) not in (float, int) or not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid {key} for {field}")
    return limits, spec.get("reference_sha256")


def evaluate(mask, reference, runs, output, *, shape=SHAPE, limit_file=None,
             expected=None, safety=2.0, ulps=8.0):
    if not runs or "reference" in runs:
        raise ValueError("Specify at least one uniquely named comparison run")
    lookup, count, mask_hash = active_index(mask, shape)
    baseline = inventory(reference)
    timestamps = sorted(baseline)
    if expected is not None and sorted(expected) != timestamps:
        raise ValueError("Expected snapshot set differs from reference")
    catalogs = {}
    for name, directory in runs.items():
        catalogs[name] = inventory(directory)
        if sorted(catalogs[name]) != timestamps:
            raise ValueError(f"{name}: missing or extra snapshot")
    limits = pinned = None
    if limit_file is not None:
        limits, pinned = read_limits(limit_file, mask_hash, shape, timestamps)
    else:
        inputs = [reference.resolve()] + [p.resolve() for p in runs.values()]
        if len(set(inputs)) != len(inputs):
            raise ValueError("Calibration requires distinct PNNL repeat directories")
    rows, reference_hashes = [], {}
    hashes = {name: {} for name in runs}
    for when in timestamps:
        ref, fingerprint, rms = load_reference(baseline[when], lookup, count)
        if pinned is not None and pinned.get(when) != fingerprint:
            raise ValueError(f"{when}: reference field values differ from calibration")
        reference_hashes[when] = fingerprint
        for name, snapshots in catalogs.items():
            stats, hashes[name][when] = measure(snapshots[when], lookup, ref, rms, limits)
            for field, row in zip(FIELDS, stats):
                rows.append(dict(run=name, timestamp=when, field=field, cells=count, **row))
        del ref
    result = dict(shape=list(shape), mask_sha256=mask_hash, active_cells=count,
                  timestamps=timestamps, reference_sha256=reference_hashes,
                  rank_counts={k: len(v[timestamps[0]]) for k, v in
                               {"reference": baseline, **catalogs}.items()})
    if limits is None:
        report = "limits.json"
        result.update(schema=SCHEMA, purpose="Proposed limits from PNNL repeats only",
                      safety=safety, precision_multiplier=ulps, repeat_sha256=hashes,
                      limits=proposed_limits(rows, safety, ulps))
        success = True
    else:
        report = "comparison.json"
        failed = sum(row["failed_cells"] for row in rows)
        success = failed == 0
        result.update(passed=success, failed_field_samples=failed, candidate_sha256=hashes,
                      limits_sha256=hashlib.sha256(limit_file.read_bytes()).hexdigest())
    output.mkdir(parents=True, exist_ok=False)
    with (output / "fields.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (output / report).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                 encoding="utf-8")
    print(output / report)
    return success


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True, dest="mode")
    for mode in ("calibrate", "compare"):
        command = commands.add_parser(mode)
        command.add_argument("mask", type=Path)
        command.add_argument("reference", type=Path)
        command.add_argument("output", type=Path, help="new output directory")
        command.add_argument("--shape", type=int, nargs=2, metavar=("ROWS", "COLS"), default=SHAPE)
        command.add_argument("--expect", action="append", metavar="YYYYMMDDHH",
                             help="comma-separated snapshot dates or one option per date")
        if mode == "calibrate":
            command.add_argument("--repeat", dest="cases", nargs=2, action="append",
                                 required=True, metavar=("NAME", "PNNL_DIRECTORY"))
            command.add_argument("--safety", type=float, default=2)
            command.add_argument("--precision-multiplier", type=float, default=8)
        else:
            command.add_argument("--run", dest="cases", nargs=2, action="append",
                                 required=True, metavar=("NAME", "CANDIDATE_DIRECTORY"))
            command.add_argument("--limits", type=Path, required=True)
    args = parser.parse_args()
    runs = {name: Path(directory) for name, directory in args.cases}
    if len(runs) != len(args.cases):
        parser.error("Duplicate labels")
    options = (dict(safety=args.safety, ulps=args.precision_multiplier)
               if args.mode == "calibrate" else dict(limit_file=args.limits))
    expected = [s for group in args.expect for s in group.split(",")] if args.expect else None
    passed = evaluate(args.mask, args.reference, runs, args.output, shape=args.shape,
                      expected=expected, **options)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())

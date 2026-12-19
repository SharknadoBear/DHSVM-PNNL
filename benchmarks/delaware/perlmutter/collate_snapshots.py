"""Hardlink completed rank-local field snapshots into a run's output directory.

Run after srun, or against an earlier completed run. Already collected files
are checked in place. Use fields/fields.py for mask membership, cell uniqueness,
finite values and scientific comparisons.
"""
import argparse
from datetime import datetime
import os
from pathlib import Path
import re
import stat
import struct

DELAWARE_CELLS = 4_116_905
RECORD_BYTES = struct.calcsize("<I10f")  # diagnostics/fields.h
PATTERN = re.compile(r"fields-([0-9]{10})-r([0-9]{6})\.bin")


def parse_dates(text):
    dates = text.split(",")
    if len(dates) != len(set(dates)):
        raise ValueError("duplicate snapshot date")
    for date in dates:
        if not re.fullmatch("[0-9]{10}", date):
            raise ValueError("expected comma-separated YYYYMMDDHH dates")
        datetime.strptime(date, "%Y%m%d%H")
    return dates


def inventory(directory, owner=None):
    files = {}
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError(f"expected an output directory at {directory}")
    for path in directory.iterdir():
        if not path.name.startswith("fields-"):
            continue
        match = PATTERN.fullmatch(path.name)
        if not match or not stat.S_ISREG(path.lstat().st_mode):
            raise ValueError(f"invalid snapshot name or file type: {path}")
        date, rank = match.groups()
        if owner is not None and rank != f"{owner:06d}":
            raise ValueError(f"snapshot belongs to another rank: {path}")
        files[date, int(rank)] = path
    return files


def verify_existing(source, target):
    if source.samefile(target):
        return
    # A previous collection may have copied a regular file. Check its bytes
    # before accepting that file, even if timestamp and length match.
    with source.open("rb") as left, target.open("rb") as right:
        while True:
            chunk = left.read(1024 * 1024)
            if chunk != right.read(1024 * 1024):
                raise ValueError(f"existing file differs from {source}: {target}")
            if not chunk:
                return


def collate(run, ranks, dates, cells=DELAWARE_CELLS):
    if not 1 <= ranks <= min(cells, 1_000_000):
        raise ValueError("expected positive rank and cell counts with at least one cell per rank")
    dates = parse_dates(dates)
    output = run / "output"
    collected = inventory(output)
    sources = {}
    replicas = run / "replicas"
    if replicas.is_symlink():
        raise ValueError(f"unexpected symlink: {replicas}")
    if replicas.exists():
        for replica in replicas.iterdir():
            directory = replica / "output"
            if not directory.exists():
                continue
            if (replica.is_symlink() or not re.fullmatch("[1-9][0-9]*", replica.name)
                    or int(replica.name) >= ranks):
                raise ValueError(f"unexpected replica directory: {replica}")
            sources.update(inventory(directory, int(replica.name)))

    expected = {(date, rank) for date in dates for rank in range(ranks)}
    present = set(collected) | set(sources)
    if expected != present:
        missing, extra = sorted(expected - present), sorted(present - expected)
        raise ValueError(f"snapshot set mismatch: missing {missing[:3]}, unexpected {extra[:3]}")

    # Validate the entire run before creating the first link. Each rank owns
    # the same active cells at every snapshot in this fixed decomposition.
    counts = {}
    pending = []
    for date in dates:
        total = 0
        for rank in range(ranks):
            key = date, rank
            source = sources.get(key) or collected[key]
            count, remainder = divmod(source.stat().st_size, RECORD_BYTES)
            if not count or remainder:
                raise ValueError(f"empty or truncated snapshot: {source}")
            if counts.setdefault(rank, count) != count:
                raise ValueError(f"rank {rank} changed cell count at {date}")
            total += count
            if key not in collected:
                pending.append(source)
            elif key in sources:
                verify_existing(source, collected[key])
        if total != cells:
            raise ValueError(f"{date}: expected {cells} cells, found {total}")

    for source in pending:
        # Atomic creation fails if anything already occupies the destination.
        # Do not replace a file or silently copy across filesystems.
        os.link(source, output / source.name)
    final = inventory(output)
    if set(final) != expected:
        raise ValueError("output snapshot set changed during collation")
    for (_, rank), path in final.items():
        if path.stat().st_size != counts[rank] * RECORD_BYTES:
            raise ValueError(f"snapshot changed during collation: {path}")
    return f"DHSVM_SNAPSHOTS_OK dates={len(dates)} ranks={ranks} cells={cells} files={len(final)} linked={len(pending)}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="completed run containing output/ and optional replicas/")
    parser.add_argument("--ranks", type=int, required=True)
    parser.add_argument("--dates", required=True, help="comma-separated DHSVM_SNAPSHOTS dates")
    parser.add_argument("--cells", type=int, default=DELAWARE_CELLS, help="total active cells per date")
    args = parser.parse_args()
    try:
        print(collate(args.run, args.ranks, args.dates, args.cells))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

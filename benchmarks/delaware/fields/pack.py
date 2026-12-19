"""Lossless rank snapshot archives. See archive.md for the on-disk format."""

import argparse
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np

if __package__:
    from . import fields as f
else:
    import fields as f

SCHEMA = "dhsvm-snapshots-xor-1"
WORDS = np.dtype("<u4")
BLOCK = 32768  # Part of the archive format, independent of the file I/O chunk.


def labels(names):
    if not names or len({name.lower() for name in names}) != len(names):
        raise ValueError("Need unique run labels")
    for name in names:
        if (not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,95}", name)
                or re.fullmatch(r"CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9]", name, re.I)):
            raise ValueError(f"Unsafe run label {name!r}")


def collect(files, lookup, values):
    """Gather into canonical cell order and fingerprint the original bytes in one pass."""
    ids = np.empty(len(values), dtype=WORDS)
    seen = np.zeros(len(values), dtype=bool)
    start, sizes, hashes = 0, [], []
    for path in files:
        digest = sha256()
        first, last = start, -1
        with path.open("rb") as stream:
            while raw := stream.read(f.CHUNK * f.RECORD.itemsize):
                digest.update(raw)
                records = np.frombuffer(raw, dtype=f.RECORD)
                cells = records["cell"]
                if int(cells[0]) <= last or np.any(cells[1:] <= cells[:-1]):
                    raise ValueError(f"{path}: expected strictly increasing cell IDs within rank")
                last = int(cells[-1])
                if last >= lookup.size:
                    raise ValueError(f"{path}: cell outside mask")
                loc = lookup[cells]
                if np.any(loc < 0) or seen[loc].any():
                    raise ValueError(f"{path}: inactive or duplicate cell")
                if not np.isfinite(records["values"]).all():
                    raise ValueError(f"{path}: nonfinite field")
                seen[loc] = True
                values[loc] = records["values"].view(WORDS)
                ids[start:start+len(cells)] = cells
                start += len(cells)
        sizes.append(start - first)
        hashes.append(digest.hexdigest())
    if start != len(values):
        raise ValueError(f"Missing {len(values)-start} active cells")
    # Difference across the entire concatenation, including rank boundaries.
    # Unsigned subtraction wraps and recovers exactly under uint32 cumsum.
    np.subtract(ids[1:], ids[:-1], out=ids[1:])
    return ids, {"counts": sizes, "sha256": hashes}


def planes(array):
    """Expose blocks of little-endian words as one row per byte position."""
    for i in range(0, len(array), BLOCK):
        rows = array[i:i+BLOCK]
        yield rows.view(np.uint8).reshape(len(rows), -1).T


def store(z, kind, array):
    digest = sha256(array).hexdigest()
    key = f"{kind}/{digest}"
    if key not in z.namelist():
        with z.open(key, "w") as stream:
            for block in planes(array):
                stream.write(block.tobytes())
    return digest


def member(z, key, size):
    if z.getinfo(key).file_size != size:
        raise ValueError(f"Incorrect size for {key}")
    return z.open(key)


def load(z, kind, digest, array):
    if not re.fullmatch("[a-f0-9]{64}", digest):
        raise ValueError("Invalid member digest")
    with member(z, f"{kind}/{digest}", array.nbytes) as stream:
        for block in planes(array):
            block[:] = np.frombuffer(stream.read(block.nbytes), np.uint8).reshape(block.shape)
    if sha256(array).hexdigest() != digest:
        raise ValueError(f"Incorrect SHA-256 for {kind}/{digest}")


def status(step, count, label, when, message):
    print(f"[{step}/{count}] {label} {when}  {message}", file=sys.stderr, flush=True)


def pack(mask, output, runs, shape=f.SHAPE, expect=None):
    labels(list(runs))
    if len(shape) != 2 or min(shape) <= 0 or shape[0] * shape[1] > np.prod(f.SHAPE):
        raise ValueError("Unsupported mask dimensions")
    lookup, n, mask_hash = f.active_index(mask, shape)
    catalog = {name: f.inventory(path) for name, path in runs.items()}
    reference = next(iter(catalog))
    dates = sorted(catalog[reference])
    if ((expect is not None and sorted(expect) != dates)
            or any(sorted(run) != dates for run in catalog.values())):
        raise ValueError("Missing or extra snapshot dates")
    info = dict(schema=SCHEMA, fields=f.FIELDS, shape=shape, mask_sha256=mask_hash,
                active_cells=n, reference=reference, dates=dates, runs={name: {} for name in runs})
    base = np.empty((n, len(f.FIELDS)), dtype=WORDS)
    work = np.empty_like(base)
    total = len(dates) * len(catalog)
    step = 0
    with ZipFile(output, "x", compression=ZIP_DEFLATED, compresslevel=3) as z:
        z.writestr("mask.bin", (lookup >= 0).tobytes())
        for when in dates:
            for name, sources in catalog.items():
                values = base if name == reference else work
                ids, row = collect(sources[when], lookup, values)
                row["layout"] = store(z, "ids", ids)
                del ids
                if name != reference:
                    np.bitwise_xor(work, base, out=work)
                row["data"] = store(z, "words", values)
                info["runs"][name][when] = row
                step += 1
                status(step, total, name, when, f"{z.fp.tell()/1e9:.3f} GB written")
        z.writestr("manifest.json", json.dumps(info, indent=2) + "\n")


def metadata(z):
    if len(set(z.namelist())) != len(z.namelist()) or z.getinfo("manifest.json").file_size > 64 << 20:
        raise ValueError("Duplicate archive members or excessive manifest size")
    info = json.loads(z.read("manifest.json"))
    if info["schema"] != SCHEMA or info["fields"] != list(f.FIELDS):
        raise ValueError("Unexpected snapshot format")
    runs, dates = info["runs"], info["dates"]
    labels(list(runs))
    if info["reference"] not in runs or not dates or dates != sorted(set(dates)):
        raise ValueError("Invalid reference or date list")
    for when in dates:
        if (not re.fullmatch(r"[0-9]{10}", when)
                or datetime.strptime(when, "%Y%m%d%H").strftime("%Y%m%d%H") != when):
            raise ValueError("Invalid snapshot date")
    for run in runs.values():
        if sorted(run) != dates or len({len(row["counts"]) for row in run.values()}) != 1:
            raise ValueError("Inconsistent dates or ranks")
    ny, nx = info["shape"]
    if type(ny) is not int or type(nx) is not int or min(ny, nx) <= 0 or ny * nx > np.prod(f.SHAPE):
        raise ValueError("Unsupported mask dimensions")
    with member(z, "mask.bin", ny*nx) as stream:
        raw = stream.read()
    mask = np.frombuffer(raw, dtype=np.uint8)
    n = int(mask.sum())
    if (sha256(raw).hexdigest() != info["mask_sha256"] or mask.max() != 1
            or n != info["active_cells"]):
        raise ValueError("Mask or count mismatch")
    lookup = np.cumsum(mask, dtype=np.int32) - 1
    lookup[mask == 0] = -1
    return info, raw, lookup


def restore(z, row, when, values, lookup, target):
    counts, hashes = row["counts"], row["sha256"]
    if (not 0 < len(counts) == len(hashes) <= 1000000
            or any(type(c) is not int or c < 0 for c in counts) or sum(counts) != len(values)):
        raise ValueError("Invalid rank counts")
    ids = np.empty(len(values), dtype=WORDS)
    load(z, "ids", row["layout"], ids)
    np.cumsum(ids, dtype=WORDS, out=ids)
    seen = np.zeros(len(values), dtype=bool)
    start = 0
    for rank, count in enumerate(counts):
        filename = f"fields-{when}-r{rank:06d}.bin"
        cells = ids[start:start+count]
        start += count
        if count and (cells[-1] >= len(lookup) or np.any(cells[1:] <= cells[:-1])):
            raise ValueError(f"Invalid cell IDs in {filename}")
        indices = lookup[cells]
        if np.any(indices < 0) or seen[indices].any():
            raise ValueError(f"Inactive or duplicate cell in {filename}")
        seen[indices] = True
        fragment = np.empty(count, dtype=f.RECORD)
        fragment["cell"] = cells
        fragment["values"].view(WORDS)[:] = values[indices]
        if sha256(fragment).hexdigest() != hashes[rank]:
            raise ValueError(f"SHA-256 mismatch for {filename}")
        if target is not None:
            with (target / filename).open("xb") as stream:
                stream.write(fragment)


def reconstruct(archive, output=None, selected=None):
    """Without an output directory, verify reconstructed bytes in memory."""
    with ZipFile(archive) as z:
        info, mask, lookup = metadata(z)
        runs, dates, reference = info["runs"], info["dates"], info["reference"]
        names = list(runs) if selected is None else selected
        labels(names)
        if set(names) - set(runs):
            raise ValueError("Unknown run label")
        if output is not None:
            output.mkdir(parents=True, exist_ok=False)
            with (output / "mask.bin").open("xb") as out:
                out.write(mask)
            for name in names:
                (output / name).mkdir()
        base = np.empty((info["active_cells"], len(f.FIELDS)), dtype=WORDS)
        work = np.empty_like(base)
        step = 0
        for when in dates:
            load(z, "words", runs[reference][when]["data"], base)
            for name in names:
                row = runs[name][when]
                values = base
                if name != reference:
                    load(z, "words", row["data"], work)
                    np.bitwise_xor(base, work, out=work)
                    values = work
                restore(z, row, when, values, lookup, output / name if output else None)
                step += 1
                status(step, len(dates)*len(names), name, when, f"verified {len(row['counts'])} ranks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    create = commands.add_parser("pack")
    create.add_argument("mask", type=Path)
    create.add_argument("archive", type=Path)
    create.add_argument("--run", nargs=2, action="append", required=True, metavar=("LABEL", "DIRECTORY"),
                        help="Repeat for each input, with the reference first")
    create.add_argument("--shape", nargs=2, type=int, default=f.SHAPE, metavar=("ROWS", "COLS"))
    create.add_argument("--expect", help="Expected dates, comma separated")
    for mode in ("verify", "unpack"):
        read = commands.add_parser(mode)
        read.add_argument("archive", type=Path)
        if mode == "unpack":
            read.add_argument("output", type=Path, help="New directory")
        read.add_argument("--run", action="append", metavar="LABEL", help="Repeat to select runs")
    args = parser.parse_args()
    if args.mode == "pack":
        labels([name for name, _ in args.run])
        pack(args.mask, args.archive, {name: Path(path) for name, path in args.run},
             args.shape, args.expect.split(",") if args.expect else None)
    else:
        reconstruct(args.archive, getattr(args, "output", None), args.run)


if __name__ == "__main__":
    main()

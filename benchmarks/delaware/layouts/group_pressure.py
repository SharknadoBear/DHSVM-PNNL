"""Count per-rank window-group requests from PNNL impervious drains."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import sys
import tarfile

import numpy as np
import screen


def counts(active, vegetation, channel_xy, ranks):
    # Only classes 2 through 5 have positive Impervious Fraction in this deck.
    drains = active & (vegetation >= 2) & (vegetation <= 5)
    x, y = channel_xy.T
    if np.any((x < 0) | (x >= active.shape[1]) | (y < 0) | (y >= active.shape[0])):
        raise ValueError("channel outside grid")
    drains[y, x] = False
    edges = screen.find_splits(active.sum(axis=1), ranks)
    return np.add.reduceat(drains.sum(axis=1), edges[:-1])


def load(source):
    names = {"input/mask.bin", "input/veg.bin", "input/stream.map.dat"}
    inventory = Path(__file__).resolve().parents[1] / "manifests/all.sha256"
    hashes = {name: sha for sha, name in map(str.split, inventory.read_text().splitlines())}
    if source.is_dir():
        parts = {name: (source / Path(name).name).read_bytes() for name in names}
    else:
        parts = {}
        with tarfile.open(source, "r|gz", bufsize=2**20) as archive:
            for item in archive:
                name = item.name.removeprefix("./")
                if name in names and item.isfile():
                    parts[name] = archive.extractfile(item).read()
                if parts.keys() == names:
                    break
    if parts.keys() != names or any(hashlib.sha256(parts[k]).hexdigest() != hashes[k] for k in names):
        raise ValueError("expected frozen mask, vegetation and stream map")
    mask, veg = (np.frombuffer(parts["input/" + k + ".bin"], "u1").reshape(screen.DELAWARE)
                 for k in ("mask", "veg"))
    channels = np.loadtxt(io.BytesIO(parts["input/stream.map.dat"]), dtype="i4", usecols=(0, 1))
    return mask != 0, veg, channels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="extracted input directory or static02.tgz")
    data = load(parser.parse_args().source)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("ranks", "busiest_rank", "drains_per_step", "drains_5840_steps", "steps_to_2pow31"))
    for power in range(10):
        n = 2**power
        by_rank = counts(*data, n)
        peak = int(by_rank.max())
        out.writerow((n, int(by_rank.argmax()), peak, peak * 5840, f"{2**31 / peak:.3f}"))

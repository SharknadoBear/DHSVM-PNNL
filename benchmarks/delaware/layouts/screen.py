"""Preflight PNNL STRIPED, GA-selected MASKED and the C BALANCED splitter."""
import argparse
import csv
import hashlib
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

# SHA-256 of the uncompressed, row-major uint8 model input (outside value 0).
DELAWARE = (4681, 1931)
MASK_SHA256 = "4819050d45521e32e8ca303624394ad4b8722c8a2975c3269030ce90a472a00e"


def ga_shape(nx, ny, ranks):
    """GA 5.9.2 ddb_h2 for this benchmark's unit chunks and powers of two."""
    if ranks <= 0 or ranks & (ranks - 1) or ranks > min(nx, ny):
        raise ValueError("expected a power of two no greater than either map dimension")
    # C [Y,X] is reversed inside GA. Each prime factor is 2, bias=0,
    # threshold=0. Assign it to the axis with smaller fractional remainder.
    px = py = 1
    for step in range(ranks.bit_length() - 1):
        rx = (nx % (2 * px)) / nx
        ry = (ny % (2 * py)) / ny
        if rx < ry or (rx == ry and step % 2 == 0):
            px *= 2
        else:
            py *= 2
    return px, py


def find_splits(counts, parts):
    """PNNL find_splits, with an extra exclusive endpoint for slicing."""
    if parts == 1:
        return np.array([0, len(counts)])
    if not 0 < sum(map(int, counts)) <= 2**24:
        raise ValueError("expected nonempty mask with exact float32 cumulative counts")
    prefix = np.cumsum(counts, dtype=np.float32)  # GA_Scan_add(excl=0)
    prefix *= np.float32(1.0 / float(prefix.max()))
    cuts = [0]
    start = 1
    for f in range(1, parts):
        frac = np.float32(f / parts)
        for i in range(start, len(counts) - 1):
            if prefix[i] > frac:
                start = i - 1
                break
        else:
            raise ValueError(f"missing PNNL split {f}/{parts}")
        if start <= cuts[-1]:
            raise ValueError(f"non-increasing PNNL split {f}/{parts} at {start}")
        cuts.append(start)
    return np.array([*cuts, len(counts)])


def integral(mask):
    """Padded summed-area table, indexed by exclusive rectangle endpoints."""
    a = np.zeros((mask.shape[0] + 1, mask.shape[1] + 1), np.int64)
    np.cumsum(mask, axis=0, out=a[1:, 1:])
    np.cumsum(a, axis=1, out=a)
    return a


def grid(a, px, py):
    xs = find_splits(np.diff(a[-1, :]), px)
    ys = find_splits(np.diff(a[:, -1]), py)
    cells = np.diff(np.diff(a[np.ix_(ys, xs)], axis=0), axis=1)
    return xs, ys, cells


def read_layouts(path):
    layouts = defaultdict(dict)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        if next(rows, None) != "ranks,rank,x0,y0,x1,y1,active".split(","):
            raise ValueError("expected the CSV header from DHSVM/parallel/tests/layout.c")
        for row in rows:
            n, r, x0, y0, x1, y1, count = map(int, row)
            if not 0 <= r < n or r in layouts[n]:
                raise ValueError(f"bad or duplicate C rank {r}/{n}")
            layouts[n][r] = x0, y0, x1, y1, count
    return layouts


def balanced(a, ranks, layout):
    """Recount each C tile and check exact coverage, including inactive cells."""
    ny, nx = a.shape[0] - 1, a.shape[1] - 1
    if len(layout) != ranks:
        raise ValueError(f"expected {ranks} tiles from C, found {len(layout)}")
    seen = np.zeros((ny, nx), bool)
    counts, areas = [], []
    for r in range(ranks):
        x0, y0, x1, y1, count = layout[r]
        if not (0 <= x0 < x1 <= nx and 0 <= y0 < y1 <= ny):
            raise ValueError(f"C rank {r}/{ranks} has invalid bounds")
        if seen[y0:y1, x0:x1].any():
            raise ValueError(f"C rank {r}/{ranks} overlaps another tile")
        seen[y0:y1, x0:x1] = True
        actual = a[y1, x1] - a[y0, x1] - a[y1, x0] + a[y0, x0]
        if actual != count:
            raise ValueError(f"C rank {r}/{ranks} reports {count}, counted {actual}")
        counts.append(actual)
        areas.append((x1 - x0) * (y1 - y0))
    if not seen.all():
        raise ValueError(f"{ranks} C rectangles leave a gap")
    return np.array(counts), max(areas)


def summary(method, ranks, px, py, counts, max_area):
    empty = int(np.count_nonzero(counts == 0))
    return (method, ranks, px, py, empty, counts.min(), counts.max(),
            f"{counts.max() / counts.mean():.6f}", max_area)


def screen(mask, layouts, sizes, enumerate_grids=False):
    ny, nx = mask.shape
    a = integral(mask)
    for ranks in sizes:
        striped = (1, ranks) if ny > nx else (ranks, 1)
        masked = ga_shape(nx, ny, ranks)
        grids = [("STRIPED", striped), ("MASKED", masked)]
        if enumerate_grids:
            for px in range(1, ranks + 1):
                if ranks % px == 0 and (px, ranks // px) not in (striped, masked):
                    grids.append(("ALTERNATE", (px, ranks // px)))
        for method, (px, py) in grids:
            xs, ys, counts = grid(a, px, py)
            yield summary(method, ranks, px, py, counts, np.diff(xs).max() * np.diff(ys).max())
        counts, area = balanced(a, ranks, layouts.get(ranks, {}))
        yield summary("BALANCED", ranks, "", "", counts, area)


def check_chiwawa(raw, log):
    """Check cuts, observed extents and cell counts from a four-rank STRIPED log."""
    mask = np.frombuffer(raw, dtype=np.uint8).reshape(425, 300) != 0
    xs, ys, counts = grid(integral(mask), 1, 4)
    for d, cuts in enumerate((ys, xs)):
        line = re.search(rf"^0: {d}\({len(cuts)-1}\): ([0-9, ]+)", log, re.M)
        if not line or list(map(int, re.findall(r"\d+", line[1]))) != list(cuts[:-1]):
            raise ValueError(f"Chiwawa split mismatch on axis {d}")
    matches = re.findall(r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)"
                         r"\s+[\d.-]+\s+[\d.-]+\s+(\d+)\s*$", log, re.M)
    expected = [(r, 300, ys[r+1] - ys[r], 0, ys[r], counts[r, 0]) for r in range(4)]
    if sorted(tuple(map(int, row)) for row in matches) != expected:
        raise ValueError("Chiwawa rank extents or active counts differ")


def check_transport(mask, ranks, log):
    """Match each observed PNNL rectangle to the independent mask prediction."""
    ny, nx = mask.shape
    a = integral(mask)
    modes = {"STRIPED": (1, ranks) if ny > nx else (ranks, 1),
             "MASKED": ga_shape(nx, ny, ranks)}
    for mode, (px, py) in modes.items():
        xs, ys, cells = grid(a, px, py)
        prefix = f"SCREEN_TILE mode={mode} "
        records = [s for s in log.splitlines() if s.startswith(prefix)]
        if len(records) != ranks:
            raise ValueError(f"{mode}: expected exactly {ranks} tile records")
        for r, actual in enumerate(records):
            y, x = divmod(r, px)
            expected = (f"{prefix}ranks={ranks} rank={r} x0={xs[x]} y0={ys[y]} "
                        f"nx={xs[x+1]-xs[x]} ny={ys[y+1]-ys[y]} active={cells[y,x]}")
            if actual != expected:
                raise ValueError(f"Expected {expected}, found {actual}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mask", type=Path, help="Delaware input/mask.bin")
    p.add_argument("layouts", type=Path, help="CSV output of tests/layout.c")
    p.add_argument("--ranks", type=int, nargs="+", default=[2**i for i in range(10)])
    p.add_argument("--enumerate", action="store_true", help="include all other Cartesian factors")
    p.add_argument("--check-chiwawa", type=Path, nargs=2, metavar=("MASK_BIN", "RUN_LOG"))
    p.add_argument("--transport", type=Path, help="directory containing screen-<ranks>.log per requested count")
    args = p.parse_args()
    if args.check_chiwawa:
        raw, log = args.check_chiwawa
        check_chiwawa(raw.read_bytes(), log.read_text(errors="replace"))
    raw = args.mask.read_bytes()
    if hashlib.sha256(raw).hexdigest() != MASK_SHA256:
        p.error("expected the frozen Delaware binary mask (4,116,905 active cells)")
    mask = np.frombuffer(raw, dtype=np.uint8).reshape(DELAWARE) != 0
    if args.transport:
        for ranks in args.ranks:
            check_transport(mask, ranks, (args.transport / f"screen-{ranks}.log").read_text(errors="replace"))
    rows = list(screen(mask, read_layouts(args.layouts), args.ranks, args.enumerate))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("method", "ranks", "px", "py", "empty", "min_active", "max_active",
                     "max_over_mean", "max_rectangle_cells"))
    writer.writerows(rows)


if __name__ == "__main__":
    main()

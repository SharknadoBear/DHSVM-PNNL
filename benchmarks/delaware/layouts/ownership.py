"""Verify Delaware rank ownership from complete DHSVM startup logs."""
import argparse
import csv
import hashlib
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

if __package__:
    from . import screen
else:
    import screen


LAYOUTS = Path(__file__).resolve().parents[1] / "manifests" / "layouts.csv"
HEADER = "Proc NX NY OffsetX OffsetY Xorig Yorig NumCells"
ROW = re.compile(r"(?:global|\d+) \d+ \d+ \d+ \d+ -?\d+\.\d{2} -?\d+\.\d{2} \d+")


def _expected(a, layouts, layout, ranks):
    ny, nx = screen.DELAWARE
    if ranks not in layouts:
        raise ValueError(f"unknown rank count {ranks}")
    if layout == "BALANCED":
        tiles = layouts[ranks]
        screen.balanced(a, ranks, tiles)  # recount mask and verify exact cover
    elif layout == "STRIPED":
        # The Delaware raster's long axis is Y.
        _, ys, cells = screen.grid(a, 1, ranks)
        tiles = {r: (0, ys[r], nx, ys[r + 1], cells[r, 0]) for r in range(ranks)}
    else:
        raise ValueError("expected STRIPED or BALANCED")

    def row(rank, x0, y0, x1, y1, count):
        # DomainSummary prints the map origins to the nearest centimetre.
        x, y = 380574.07 + 90 * x0, 4702136.30 - 90 * y0
        return f"{rank} {x1-x0} {y1-y0} {x0} {y0} {x:.2f} {y:.2f} {count}"

    counts = [int(tile[-1]) for tile in tiles.values()]
    total, low, high = int(a[-1, -1]), min(counts), max(counts)
    if low <= 0 or sum(counts) != total:
        raise ValueError("empty or incomplete decomposition")
    lines = [HEADER, row("global", 0, 0, nx, ny, total),
             f"global NumCells = {total}, local Maximum = {high}, local Minimum = {low}"]
    for r, tile in tiles.items():
        lines += [row(r, *tile), f"{r}: local NumCells = {tile[-1]}"]
        # InitTerrainMaps uses the full simple domain on one rank for both modes.
        if layout == "BALANCED" and ranks > 1:
            lines.append(" ".join(map(str, ("TILE", r, *tile))))
    return Counter(lines), dict(layout=layout, ranks=ranks, active_cells=total,
                                min_active=low, max_active=high)


def _observed(stream):
    # Slurm can deliver the global row before the last processor, or a
    # processor before the header. Count complete records across the log.
    # GA_Print_distribution describes the backing array, not cell ownership.
    for raw in stream:
        line = " ".join(raw.split())
        if ("NumCells" in line or line.startswith(("TILE ", "TILE_COST "))
                or ROW.fullmatch(line)):
            yield line


def check_runs(mask_path, runs, layouts_path=LAYOUTS):
    """Check (layout, ranks, run.log path) tuples, returning summaries in order."""
    raw = Path(mask_path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != screen.MASK_SHA256:
        raise ValueError("expected the frozen Delaware mask.bin")
    a = screen.integral(np.frombuffer(raw, np.uint8).reshape(screen.DELAWARE) != 0)
    layouts = screen.read_layouts(Path(layouts_path))
    cache, results = {}, []
    for i, (layout, ranks, path) in enumerate(runs, 1):
        key = layout, int(ranks)
        if key not in cache:
            cache[key] = _expected(a, layouts, *key)
        expected, summary = cache[key]
        with Path(path).open(encoding="utf-8", errors="replace") as log:
            observed = Counter(_observed(log))
        if expected != observed:
            detail = next(iter(expected - observed), None)
            why = f"missing or changed {detail}" if detail else "extra or duplicate records"
            raise ValueError(f"run {i} ({layout}, {ranks} ranks): {why}")
        results.append(summary.copy())
    if not results:
        raise ValueError("no runs supplied")
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mask", type=Path)
    p.add_argument("--layouts", type=Path, default=LAYOUTS)
    p.add_argument("--run", action="append", required=True, nargs=3,
                   metavar=("LAYOUT", "RANKS", "RUN_LOG"))
    args = p.parse_args()
    try:
        rows = check_runs(args.mask, args.run, args.layouts)
    except (ValueError, OSError) as exc:
        p.error(str(exc))
    out = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    out.writeheader()
    out.writerows(rows)


if __name__ == "__main__":
    main()

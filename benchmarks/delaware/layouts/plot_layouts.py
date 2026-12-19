"""Plot 128-rank Delaware partitions and 128/512-rank workload statistics.

From the repository root, with NumPy and Matplotlib installed, run

    python benchmarks/delaware/layouts/plot_layouts.py "$case/input/mask.bin" "$out/decomposition"

The default CSV is the checked-in C splitter output. Use --layouts for a fresh
copy from layout.c. STRIPED and MASKED are reconstructed by screen.py using the
PNNL split convention and GA 5.9.2 grid choice, without timing the model.
"""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from matplotlib import rc_context
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

if __package__:
    from . import screen
else:
    import screen

DEFAULT_CSV = Path(__file__).resolve().parents[1] / "manifests/layouts.csv"
METHODS = ("STRIPED", "MASKED", "BALANCED")
NAVY, GREY, RUST = "#182e43", "#486173", "#b24417"
PALETTE = ("#265181", "#67bda8", "#8872ad", "#e1bc5b", "#57a4c9", "#527955")
DX_KM = 0.09


def partitions(mask_path, csv_path):
    raw = mask_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != screen.MASK_SHA256:
        raise ValueError("Expected the frozen Delaware input/mask.bin")
    mask = np.frombuffer(raw, dtype=np.uint8).reshape(screen.DELAWARE) != 0
    ny, nx = mask.shape
    a = screen.integral(mask)
    layouts = screen.read_layouts(csv_path)
    tiles, stats = {}, {}
    for ranks in (128, 512):
        for method, shape in zip(METHODS[:2], [(1, ranks), screen.ga_shape(nx, ny, ranks)]):
            xs, ys, counts = screen.grid(a, *shape)
            tiles[method, ranks] = [
                (xs[x], ys[y], xs[x+1], ys[y+1], counts[y, x])
                for y, x in np.ndindex(counts.shape)
            ]
        tiles["BALANCED", ranks] = [layouts[ranks][i] for i in range(ranks)]
        for method in METHODS:
            # Apply the same coverage and active-count tests to all three maps.
            rectangles = dict(enumerate(tiles[method, ranks]))
            counts, _ = screen.balanced(a, ranks, rectangles)
            stats[method, ranks] = (counts.max() / counts.mean(), np.count_nonzero(counts == 0))
    return mask, tiles, stats


def ownership(mask, rectangles):
    """Reuse categorical colors, keeping edge-adjacent active ranks distinct."""
    neighbors = [set() for _ in rectangles]
    for i, (x0, y0, x1, y1, count) in enumerate(rectangles):
        if not count:
            continue
        for j, (a, b, c, d, n) in enumerate(rectangles[:i]):
            across = (x0 == c or x1 == a) and max(y0, b) < min(y1, d)
            along = (y0 == d or y1 == b) and max(x0, a) < min(x1, c)
            if n and (across or along):
                neighbors[i].add(j)
                neighbors[j].add(i)
    colors = np.full(len(rectangles), -1)
    used = np.zeros(len(PALETTE), dtype=int)
    rgb = np.full((*mask.shape, 3), [243, 247, 250], dtype=np.uint8)
    for i in sorted(range(len(rectangles)), key=lambda k: -len(neighbors[k])):
        x0, y0, x1, y1, count = rectangles[i]
        if count:
            choices = set(range(len(PALETTE))) - {colors[j] for j in neighbors[i]}
            color = min(choices, key=lambda k: (used[k], k))
            colors[i] = color
            used[color] += 1
            active = mask[y0:y1, x0:x1]
            rgb[y0:y1, x0:x1][active] = np.round(255 * np.array(to_rgb(PALETTE[color])))
    return rgb


def draw_map(axis, mask, rectangles):
    ny, nx = mask.shape
    axis.imshow(ownership(mask, rectangles), origin="upper", extent=(0, nx, ny, 0),
                aspect="equal", interpolation="hanning")
    lines = []
    for x0, y0, x1, y1, count in rectangles:
        lines.append([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])
        if not count:
            axis.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, facecolor="#ffeadc",
                                     edgecolor=RUST, linewidth=.65, hatch="///", zorder=3))
    axis.add_collection(LineCollection(lines, colors="#8a9cab", lw=.25, alpha=.44))
    axis.set(xlim=(0, nx), ylim=(ny, 0))
    axis.set_axis_off()


def plot(mask, tiles, stats):
    ny, nx = mask.shape
    width, height = 12.3, 11.2
    fig = Figure(figsize=(width, height), facecolor="white")
    fig.text(.052, .949, "How 128 MPI ranks divide the Delaware watershed",
             fontsize=21, color=NAVY, weight="bold")
    fig.text(.052, .909, f"Reconstructed basin   ·   {mask.sum():,} active cells   ·   90 m grid   ·   "
             "Colors distinguish adjacent ranks and repeat across the basin.", fontsize=11.3, color=GREY)

    y0, h = .234, .574
    w = h * height / width * nx / ny
    px, py = screen.ga_shape(nx, ny, 128)
    descriptions = ("PNNL horizontal strips", f"PNNL {px} × {py} grid at 128 ranks", "Recursive rectangular splits")
    for i, (method, description) in enumerate(zip(METHODS, descriptions)):
        center = .19 + .31 * i
        axis = fig.add_axes([center-w/2, y0, w, h])
        draw_map(axis, mask, tiles[method, 128])
        fig.text(center, .858, f"{'abc'[i]}   {method}", fontsize=14.4, color=NAVY,
                 weight="bold", ha="center")
        fig.text(center, .831, description, fontsize=10.7, color=GREY, ha="center")
        if i == 0:
            # Grid north. The model projection is UTM zone 18N.
            axis.annotate("", (-.115, .964), (-.115, .895), xycoords="axes fraction",
                          arrowprops={"arrowstyle": "-|>", "color": NAVY, "lw": 1.2})
            axis.text(-.115, .972, "N", ha="center", transform=axis.transAxes,
                      fontsize=10.3, weight="bold", color=NAVY)
            scale = 50 / DX_KM / ny
            axis.plot([-.115, -.115], [.026, .026+scale], color=NAVY, lw=2.1,
                      solid_capstyle="butt",
                      transform=axis.transAxes, clip_on=False)
            axis.text(-.155, .026+scale/2, "50 km", rotation=90, ha="right", va="center",
                      transform=axis.transAxes, fontsize=9.8, color=NAVY)
        for shift, label in zip((-.079, 0, .079), ("Ranks", "Max / mean", "Empty")):
            fig.text(center+shift, .201, label, color=GREY, ha="center", fontsize=10)
        for ranks, y in ((128, .173), (512, .145)):
            ratio, empty = stats[method, ranks]
            for j, value in enumerate((str(ranks), f"{ratio:.3f}×", str(empty))):
                fig.text(center + .079*(j-1), y, value, color=RUST if empty and j == 2 else NAVY,
                         ha="center", weight="bold" if ranks == 128 else "normal", fontsize=11.4)

    fig.text(.052, .091, "Independent row and column cuts leave the hatched tiles outside the basin."
             " PNNL expects at least one active cell per rank.", fontsize=10.6, color=RUST)
    fig.text(.052, .055, "Max / mean compares the largest active-cell count with the mean across all ranks."
             " Measure speed separately to include communication and I/O.", fontsize=10.6, color=GREY)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("mask", type=Path, help="Frozen Delaware input/mask.bin")
    parser.add_argument("output", type=Path, help="Path for both figures, without a file extension")
    parser.add_argument("--layouts", type=Path, default=DEFAULT_CSV)
    args = parser.parse_args()
    mask, tiles, stats = partitions(args.mask, args.layouts)
    with rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "hatch.linewidth": .6}):
        fig = plot(mask, tiles, stats)
        args.output.parent.mkdir(exist_ok=True, parents=True)
        for extension in (".pdf", ".png"):
            fig.savefig(args.output.with_suffix(extension), dpi=240)


if __name__ == "__main__":
    main()

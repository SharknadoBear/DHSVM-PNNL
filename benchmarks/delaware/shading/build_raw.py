"""Rebuild Delaware shadow fields from the exact staged DEM without rasterio.

python build_raw.py elev.f32.xz input/mask.bin input/shadow --cc cc --jobs 32
Requires Python 3.11+, NumPy and a C11 compiler with libm. Input paths are
positional. The elevation file may be raw float32 or XZ compressed. Use
--program to point at DHSVM/program when staging only the necessary sources.
"""

import argparse
import ctypes
import hashlib
import json
import lzma
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SHAPE = (4681, 1931)
N = SHAPE[0] * SHAPE[1]
RAW_SHA = "ee5e685e3440383696959e85d0f6fefb51a65b70d6c5dc18b50b746bc55cb680"
MASK_SHA = "4819050d45521e32e8ca303624394ad4b8722c8a2975c3269030ce90a472a00e"
SOLAR = (-75.2476, 40.603, -75.0)
STEP_M = 90
PROGRAMS = ("skyviewBin", "make_shade_maps_bin", "average_shadow_bin")
SUFFIX = ".exe" if os.name == "nt" else ""
LIB = "sky_rows.dll" if os.name == "nt" else "sky_rows.so"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def stage(elevation, mask, work):
    if sys.byteorder != "little":
        raise ValueError("The stock utilities require a little-endian host")
    if mask.stat().st_size != N or digest(mask) != MASK_SHA:
        raise ValueError("Expected the final Delaware mask.bin")
    active = np.fromfile(mask, dtype="u1").reshape(SHAPE) == 1
    raw = work / "elev.f32"
    opener = lzma.open if elevation.suffix == ".xz" else open
    with opener(elevation, "rb") as src, raw.open("wb") as dest:
        shutil.copyfileobj(src, dest, length=1024 * 1024)
    if raw.stat().st_size != 4 * N or digest(raw) != RAW_SHA:
        raise ValueError("Expected the unconditioned Delaware shading elev.f32 grid")
    return np.fromfile(raw, dtype="<f4").reshape(SHAPE), active


def compile_all(cc, program, work, output):
    compiler = [cc, "cc"] if Path(cc).stem == "zig" else [cc]
    flags = ["-std=c11", "-O3", "-fno-fast-math", "-ffp-contract=off"]
    sources = [program / (name + ".c") for name in PROGRAMS] + [HERE / "sky_rows.c"]
    with (output / "compiler.log").open("w") as log:
        subprocess.run(compiler + ["--version"], cwd=work, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
        for source in sources:
            dll = source.stem == "sky_rows"
            extra = (["-shared"] if os.name == "nt" else ["-shared", "-fPIC"]) if dll else []
            target = LIB if dll else source.stem + SUFFIX
            cmd = compiler + flags + extra + [str(source), "-o", target, "-lm"]
            print("Compiling", source.name, flush=True)
            print(cmd, file=log, flush=True)
            subprocess.run(cmd, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)
    return {src.name: digest(src) for src in sources}


def stock(work, log, name, *args):
    # Stock utilities use 255-character filename buffers, so pass relative names.
    cmd = [str(work / (name + SUFFIX)), *map(str, args)]
    subprocess.run(cmd, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)


def sky_view(work, z, jobs):
    library = ctypes.CDLL(str(work / LIB))
    kernel = library.sky_rows
    grid = np.ctypeslib.ndpointer(dtype=np.float32, ndim=2, flags="C_CONTIGUOUS")
    kernel.argtypes = [grid, grid, ctypes.c_int, ctypes.c_int, ctypes.c_float,
                       ctypes.c_float, ctypes.c_int, ctypes.c_int]
    kernel.restype = None

    def evaluate(array):
        result = np.empty_like(array)
        height = array.shape[0]
        highest = float(array.max())

        def rows(first):
            kernel(array, result, *array.shape, STEP_M, highest, first, min(height, first + 16))

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(rows, range(0, height, 16)))
        return result

    try:
        sample = np.ascontiguousarray(z[128:320, 960:1216])
        sample.tofile(work / "sample.f32")
        with (work / "stock.log").open("w") as log:
            stock(work, log, "skyviewBin", "sample.f32", "stock.f32", 8, *sample.shape, STEP_M)
        check = np.fromfile(work / "stock.f32", dtype="<f4").reshape(sample.shape)
        np.testing.assert_array_equal(evaluate(sample), check)
        print("Sky view verified on stock sample. Computing full grid.", flush=True)
        result = evaluate(z)
        if not (np.isfinite(result).all() and result.min() >= 0 and result.max() <= 1
                and (result[z <= 0] == 0).all() and (result[z > 0] > 0).all()):
            raise ValueError("Invalid sky view")
        return result
    finally:
        if os.name == "nt":
            import _ctypes
            _ctypes.FreeLibrary(library._handle)


def month_file(work, output, logs, active, month):
    name = f"Shadow.{month:02d}"
    hourly = work / (name + ".hourly.bin")
    final = work / (name + ".bin")
    with (logs / (name + ".log")).open("w") as log:
        stock(work, log, "make_shade_maps_bin", "elev.f32", hourly.name, *SHAPE,
              STEP_M, *SOLAR, 2000, month, 15, 1.0)
        if hourly.stat().st_size != 24 * N:
            raise ValueError(f"Invalid hourly field size for {name}")
        stock(work, log, "average_shadow_bin", hourly.name, final.name, 24, 8, *SHAPE)
    if final.stat().st_size != 8 * N:
        raise ValueError(f"Invalid three-hour field size for {name}")
    hourly.unlink()
    data = np.memmap(final, mode="r", dtype="u1", shape=(8, *SHAPE))
    means = [float(a[active].mean()) for a in data]
    del data
    if means[0] or means[-1] or min(means[3:5]) <= 0:
        raise ValueError(f"Invalid day/night pattern for {name}")
    path = output / final.name
    shutil.move(str(final), str(path))
    print(path.name, [round(x, 4) for x in means], flush=True)
    return dict(file=path.name, sha256=digest(path), mean_active_by_step=means)


def compare_existing(output, original):
    """Report compiler differences without assuming an a priori numerical tolerance."""
    report = {}
    for name in ["SkyView.bin"] + [f"Shadow.{i:02d}.bin" for i in range(1, 13)]:
        dtype = "<f4" if name == "SkyView.bin" else "u1"
        a = np.memmap(output / name, mode="r", dtype=dtype)
        b = np.memmap(original / name, mode="r", dtype=dtype)
        if a.size != b.size:
            raise ValueError(f"Size mismatch for {name}")
        count, maximum = 0, 0.
        for first in range(0, a.size, 1 << 20):
            sl = slice(first, first + (1 << 20))
            diff = np.abs(a[sl].astype(np.float64) - b[sl])
            count += int(np.count_nonzero(diff))
            maximum = max(maximum, float(diff.max()))
        report[name] = dict(different=count, max_abs=maximum, total=a.size)
    return report


def build(args):
    output = args.output.resolve()
    if args.jobs < 1:
        raise ValueError("Expected at least one worker")
    output.mkdir(parents=True, exist_ok=True)
    if any(output.glob("Shadow.*.bin")) or (output / "SkyView.bin").exists():
        raise FileExistsError("Choose a fresh shading output directory")
    logs = output.with_name(output.name + ".logs")
    logs.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.scratch) as tmp:
        work = Path(tmp).resolve()
        z, active = stage(args.elevation, args.mask, work)
        sources = compile_all(args.cc, args.program.resolve(), work, logs)
        sky = sky_view(work, z, args.jobs)
        sky.tofile(output / "SkyView.bin")
        with ThreadPoolExecutor(max_workers=min(args.jobs, 12)) as pool:
            months = list(pool.map(lambda i: month_file(work, output, logs, active, i), range(1, 13)))
        info = dict(shape=list(SHAPE), active_cells=int(active.sum()), cell_m=STEP_M,
                    lon_lat_meridian=SOLAR, year=2000, day=15, sky_directions=8,
                    sources=sources, inputs={"elev.f32": RAW_SHA, "mask.bin": MASK_SHA},
                    sky_test_sha256=digest(work / "stock.f32"),
                    sky_sha256=digest(output / "SkyView.bin"),
                    active_nonpositive=int((z[active] <= 0).sum()),
                    sky_active_mean=float(sky[active].mean(dtype=np.float64)), monthly=months)
    if args.compare:
        info["compiler_comparison"] = compare_existing(output, args.compare)
    (logs / "shading.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    print("Verified 12 months and sky view.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("elevation", type=Path)
    parser.add_argument("mask", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cc", default="cc")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--program", type=Path, default=HERE / "../../../DHSVM/program")
    parser.add_argument("--scratch", type=Path, help="temporary working directory parent")
    parser.add_argument("--compare", type=Path, help="original output directory for binary checks")
    build(parser.parse_args())

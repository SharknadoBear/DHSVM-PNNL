"""Build binary DHSVM sky view and monthly shading maps from the physical DEM."""

import argparse
import ctypes
import hashlib
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin

HERE = Path(__file__).resolve().parent
PROGRAM = HERE.parents[2] / "DHSVM" / "program"
STOCK = ("skyviewBin", "make_shade_maps_bin", "average_shadow_bin")
EXE = ".exe" if os.name == "nt" else ""
LIB = "sky_rows.dll" if os.name == "nt" else "sky_rows.so"
# monthly_shadow_bin.scr uses the 15th of each month of 2000 and hourly geometry.
YEAR, DAY = 2000, 15


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compile_tools(build, compiler):
    build.mkdir(parents=True, exist_ok=True)
    cc = [compiler]
    tcc = Path(compiler).stem == "tcc"
    options = [] if tcc else ["-std=c11", "-O3", "-ffp-contract=off"]
    libs = [] if tcc and os.name == "nt" else ["-lm"]
    if Path(compiler).stem == "zig":
        cc.append("cc")
    with (build / "compiler.log").open("w") as log:
        subprocess.run([*cc, "-v" if tcc else "--version"],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
        for name in (*STOCK, "sky_rows"):
            library = name == "sky_rows"
            source = (HERE if library else PROGRAM) / (name + ".c")
            if tcc and not library:
                # These stock mains fall off the end on success. TinyCC leaves
                # an uninitialized exit status there. Failures call exit(-1).
                wrapper = build / (name + "_main.c")
                wrapper.write_text(
                    f'#define main dhsvm_program\n#include "{source.as_posix()}"\n#undef main\n'
                    'int main(int argc, char **argv) { dhsvm_program(argc, argv); return 0; }\n',
                    encoding="utf-8")
                source = wrapper
            target = build / (LIB if library else name + EXE)
            flags = (["-shared"] if os.name == "nt" else ["-shared", "-fPIC"]) if library else []
            cmd = [*cc, *options, *flags, str(source), "-o", str(target), *libs]
            print("Compiling", source.name, flush=True)
            log.write(f"{cmd}\n")
            log.flush()
            subprocess.run(cmd, cwd=build, stdout=log, stderr=subprocess.STDOUT, check=True)


def load_grid(dem, mask, namelist):
    fields = {}
    for line in namelist.read_text(encoding="latin-1").splitlines():
        key, sep, value = line.partition("#")[0].partition("=")
        if sep:
            fields[" ".join(key.lower().split())] = value.strip()
    step = int(fields["time step"])
    if (fields["shading"] != "TRUE" or fields["shading data extension"] != "bin"
            or Path(fields["shading data path"]).name != "Shadow"
            or Path(fields["skyview data path"]).name != "SkyView.bin" or step != 3):
        raise ValueError("Expected eight three-hour binary shade fields and SkyView.bin")
    shape = int(fields["number of rows"]), int(fields["number of columns"])
    cell = int(fields["grid spacing"])
    transform = from_origin(float(fields["extreme west"]), float(fields["extreme north"]),
                            cell, cell)
    solar = tuple(float(fields[k]) for k in ("center longitude", "center latitude",
                                             "time zone meridian"))
    with rasterio.open(dem) as terrain, rasterio.open(mask) as basin:
        if (shape != (4681, 1931) or cell != 90 or solar != (-75.2476, 40.603, -75.0)
                or any(ds.shape != shape or not ds.transform.almost_equals(transform)
                       or ds.crs != "EPSG:26918" for ds in (terrain, basin))):
            raise ValueError("Check physical DEM, basin mask and Delaware namelist alignment")
        active = basin.read(1) != 0
        z = terrain.read(1, masked=True).astype("float32").filled(np.nan)
    missing = ~np.isfinite(z)
    if missing[active].any() or not active.any():
        raise ValueError("Missing active elevation or empty basin")
    z[missing] = 0  # Missing values only outside the basin. Preserve all other terrain.
    return np.ascontiguousarray(z), active, int(missing.sum()), cell, solar


def sky_view(build, z, cell, jobs):
    if z.dtype != np.float32 or not z.flags.c_contiguous or z.ndim != 2:
        raise ValueError("Expected a contiguous float32 elevation matrix")
    result = np.empty_like(z)
    library = ctypes.CDLL(str(build / LIB))
    sky = library.sky_rows
    grid = np.ctypeslib.ndpointer(dtype=np.float32, ndim=2, flags="C_CONTIGUOUS")
    sky.argtypes = [grid, grid, ctypes.c_int, ctypes.c_int, ctypes.c_float, ctypes.c_float,
                    ctypes.c_int, ctypes.c_int]
    sky.restype = None
    highest = float(z.max())
    rows, cols = z.shape

    def run(start):
        sky(z, result, rows, cols, cell, highest, start, min(rows, start + 16))

    try:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(run, range(0, rows, 16)))
    finally:
        # Release the DLL before a temporary build directory is cleaned up.
        if os.name == "nt":
            import _ctypes
            _ctypes.FreeLibrary(library._handle)
    return result


def stock(build, work, tool, *args, log):
    subprocess.run([str(build / (tool + EXE)), *map(str, args)], cwd=work, stdout=log,
                   stderr=subprocess.STDOUT, check=True)


def month_file(build, work, shape, cell, solar, month):
    # Keep file arguments relative since the stock programs use 255-byte arrays.
    name = f"Shadow.{month:02d}"
    hourly = work / (name + ".hourly.bin")
    out = work / (name + ".bin")
    with (build / f"{name}.log").open("w") as log:
        stock(build, work, "make_shade_maps_bin", "elev.f32", hourly.name, *shape,
              cell, *solar, YEAR, month, DAY, 1.0, log=log)
        if hourly.stat().st_size != 24 * shape[0] * shape[1]:
            raise ValueError(f"{hourly} has unexpected byte count")
        stock(build, work, "average_shadow_bin", hourly.name, out.name,
              24, 8, *shape, log=log)
    if out.stat().st_size != 8 * shape[0] * shape[1]:
        raise ValueError(f"{out} has unexpected byte count")
    hourly.unlink()
    return out


def verify_sky(build, sample, cell, jobs):
    import tempfile

    with tempfile.TemporaryDirectory(dir=build) as temp:
        root = Path(temp)
        sample = np.ascontiguousarray(sample, dtype=np.float32)
        sample.tofile(root / "check.f32")
        with (build / "check_sky.log").open("w") as log:
            stock(build, root, "skyviewBin", "check.f32", "stock.f32", 8,
                  *sample.shape, cell, log=log)
        expected = np.fromfile(root / "stock.f32", dtype=np.float32).reshape(sample.shape)
        tested = sky_view(build, sample, cell, jobs)
        np.testing.assert_array_equal(tested, expected)
        return digest(root / "stock.f32")


def generate(dem, mask, namelist, output, compiler, jobs):
    if sys.byteorder != "little":
        raise ValueError("Binary Delaware inputs require a little-endian host")
    output = output.resolve()
    build = output / "tools"
    build.mkdir(parents=True, exist_ok=True)
    z, active, missing, cell, solar = load_grid(dem, mask, namelist)
    if compiler:
        compile_tools(build, compiler)
    check = verify_sky(build, z[128:320, 960:1216], cell, jobs)
    print("Sky view passed stock comparison. Starting full grid.", flush=True)
    sky = sky_view(build, z, cell, jobs)
    if not (np.isfinite(sky).all() and sky.min() >= 0 and sky.max() <= 1
            and (sky[z <= 0] == 0).all() and (sky[z > 0] > 0).all()):
        raise ValueError("Invalid sky-view factors")
    sky.tofile(output / "SkyView.bin")
    print("Full sky view complete. Starting monthly shadow runs.", flush=True)
    z.tofile(output / "elev.f32")

    def monthly(month):
        path = month_file(build, output, z.shape, cell, solar, month)
        data = np.memmap(path, mode="r", dtype="uint8", shape=(8, *z.shape))
        averages = [float(a[active].mean()) for a in data]
        if averages[0] or averages[7] or not min(averages[3:5]) > 0:
            raise ValueError(f"Unexpected day/night signal at {path}")
        print(path.name, [round(x, 4) for x in averages], flush=True)
        return dict(file=path.name, sha256=digest(path), mean_active_by_step=averages)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        months = list(pool.map(monthly, range(1, 13)))
    stats = dict(shape=list(z.shape), cell_m=cell, active_cells=int(active.sum()),
                 active_nonpositive=int((z[active] <= 0).sum()), outside_nodata_to_zero=missing,
                 lon_lat_meridian=solar, year=YEAR, day=DAY, sky_directions=8,
                 shadow_dtype="uint8", sky_dtype="little-endian float32",
                 monthly=months, sky_active_mean=float(sky[active].mean(dtype=np.float64)),
                 sky_sha256=digest(output / "SkyView.bin"), sky_test_sha256=check,
                 inputs={path.name: digest(path) for path in (dem, mask, namelist)},
                 sources={p.name: digest(p) for p in [*(PROGRAM / (k + ".c") for k in STOCK),
                                                      HERE / "sky_rows.c"]})
    (output / "shading.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    print("Verified 12 months of eight fields each.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dem", type=Path)
    parser.add_argument("mask", type=Path)
    parser.add_argument("namelist", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cc", default="cc", help="C compiler or path to zig")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--reuse-tools", action="store_true", help="use existing compiled programs")
    args = parser.parse_args()
    generate(args.dem, args.mask, args.namelist, args.output,
             None if args.reuse_tools else args.cc, args.jobs)

# Delaware terrain shading

Use the unconditioned 3DEP terrain, the final basin mask, and the [archived Delaware configuration](https://zenodo.org/records/20452089). Run from this directory with Python 3.11 or newer, NumPy, Rasterio and a C compiler. The default compiler is `cc`. A path to a GCC-compatible compiler, Zig or TinyCC can be supplied via `--cc` and the `CC` environment variable for the tests.

```sh
python -m unittest -v test_shading
python build_shading.py /data/terrain/delaware_3dep_90m.tif /data/basin/final/mask.tif \
  /data/Delaware.INPUT.MP.2013 /data/shading --jobs 4
python bundle_shading.py /data/shading
```

The script checks the 4,681 by 1,931 NAD83 UTM zone 18N lattice, 90 m spacing, 40.603° N, 75.2476° W, standard meridian 75° W and three-hour timestep. Keep the output directory outside the source tree. Terrain across the whole rectangle can cast shadows. The mask determines which cells require complete data and which cells count toward diagnostics. Elevations missing outside the mask are set to zero. Retain all measured elevations, including those below sea level.

## Binary inputs

Place the following files in the case's `input/shadow` directory. All rasters have north-to-south rows and west-to-east columns without headers.

The optional bundle command packages these 13 files under `./input/shadow/` in `shadow01.tgz` with gzip level 2. It verifies the archived bytes against `shading.json` and writes `shadow01.sha256`. From the root of an extracted case run `sha256sum -c /data/shading/shadow01.sha256`.

* `SkyView.bin` has one little-endian float32 field (36,156,044 bytes). [skyviewBin.c](../../../DHSVM/program/skyviewBin.c) averages squared cosines of horizon angles along eight rays. It gives zero sky view at elevations at or below zero. This convention can suppress diffuse radiation on coastal cells. Report those counts when interpreting hydrology.
* `Shadow.01.bin` through `Shadow.12.bin` each contain eight consecutive uint8 fields (72,312,088 bytes per file), grouped from local standard midnight in three-hour intervals. Use the encoded bytes directly. [InitNewMonth.c](../../../DHSVM/sourcecode/InitNewMonth.c) reads one grid per model timestep.

## Reproduction and checks

The [stock monthly recipe](../../../DHSVM/program/monthly_shadow_bin.scr) selects the 15th of each month in 2000, including leap day in the solar calendar. [make_shade_maps_bin.c](../../../DHSVM/program/make_shade_maps_bin.c) computes hourly solar position, slope, aspect and terrain blocking. [average_shadow_bin.c](../../../DHSVM/program/average_shadow_bin.c) accumulates three hourly byte values in float32 and truncates to a byte. Both programs run directly from their source, preserving their numerical conventions. The unusual negative-aspect adjustment and tangent-based blocking distance remain as implemented. Any physical changes need an independent assessment. TinyCC builds wrap the original entry points to supply a defined success exit status.

The [accelerated sky-view loop](sky_rows.c) uses independent row ranges, each with the full DEM. It keeps the largest tangent before applying the monotone arctangent. It ends a ray when even the highest terrain cannot increase the current horizon. Every build verifies this against the stock utility on a 192 by 256 physical DEM sample. Tests also cover nonpositive terrain, worker-count consistency, flat winter and summer fields, byte ordering and truncation.

The run records file hashes, nonpositive elevation counts and active means for each step in `shading.json`. Compiler and monthly logs are in `tools/`. The intermediate `elev.f32` is the rectangular DEM for the utilities. The temporary hourly files are removed after aggregation. Use `--reuse-tools` only if compiler settings and source files are unchanged.

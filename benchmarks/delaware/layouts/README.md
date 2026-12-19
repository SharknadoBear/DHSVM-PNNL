# Delaware partition preflight

Run from the repository root with Python 3.10+, NumPy and a C99 compiler. Set `case` to the frozen static input directory and `out` to a scratch directory. The screen checks the SHA-256 of the model's byte mask (1,931 columns, 4,681 rows, 4,116,905 active cells). It verifies every C tile against the mask and checks for gaps and overlaps across the entire rectangle.

```sh
cc -std=c99 -O2 -IDHSVM/parallel/src DHSVM/parallel/src/tiles.c DHSVM/parallel/tests/layout.c -o "$out/layout"
"$out/layout" "$case/input/mask.bin" 1931 4681 > "$out/layouts.csv"
python -m unittest discover -s benchmarks/delaware/layouts -v
python benchmarks/delaware/layouts/screen.py "$case/input/mask.bin" "$out/layouts.csv" > "$out/preflight.csv"
python benchmarks/delaware/layouts/screen.py "$case/input/mask.bin" "$out/layouts.csv" --ranks 128 256 512 --enumerate
python benchmarks/delaware/layouts/plot_layouts.py "$case/input/mask.bin" "$out/decomposition" --layouts "$out/layouts.csv"
```

The final command requires Matplotlib. It draws the three 128-rank maps and reports workload statistics for 128 and 512 ranks in a PDF and PNG. Omit `--layouts` to use the checked-in splitter output.

For a direct check against the [Perlmutter transport test](../perlmutter/check-transport.sbatch.in), set `testdir` to its output directory containing `screen-128.log`, `screen-256.log` and `screen-512.log`.

```sh
python benchmarks/delaware/layouts/screen.py "$case/input/mask.bin" "$out/layouts.csv" \
  --ranks 128 256 512 --transport "$testdir"
```

The selected build matched all 1,792 rank records for STRIPED and MASKED, including the rank IDs, rectangle bounds, active counts and empty ranks. The test exercised the original decomposition routines without entering the terrain sort. All 16 synthetic exchange cases passed, covering four layouts at 1, 3, 4 and 8 ranks.

A positive `empty` count flags an unsafe layout for the pinned PNNL build. The CSV retains these rows for audit. A zero exit code means the screen ran successfully. Invalid cut sequences or a malformed C layout stop the screen.

| Ranks | MASKED grid X × Y | Empty MASKED ranks | STRIPED max / mean active | BALANCED max / mean active |
|---:|---:|---:|---:|---:|
| 128 | 8 × 16 | 10 | 1.036927 | 1.007856 |
| 256 | 8 × 32 | 28 | 1.083968 | 1.011152 |
| 512 | 8 × 64 | 70 | 1.158338 | 1.017805 |

MASKED also has one empty tile at 32 ranks and three at 64. [SlopeAspect.c](https://github.com/pnnl/DHSVM-PNNL/blob/29da29452ab516bb10eb72a5b7bc7a845c4bcd08/DHSVM/sourcecode/SlopeAspect.c#L378-L445) calls quicksort even for zero cells. A zero-length allocation can fail or the sort can read out of bounds. Exclude these configurations from reference timings. STRIPED and BALANCED have no empty tiles at the ten powers of two from 1 to 512.

These are workload estimates. For example, at 512 ranks the largest BALANCED rectangle contains 400,900 raster cells including inactive areas, versus 183,445 for STRIPED. Allocation, raster scans and communication still affect performance. BALANCED uses recursive splits, so its grid dimensions are blank.

## How the predictions were checked

[ownership.py](ownership.py) checks the startup records from actual runs. Use the frozen mask and the complete `run.log` for each run. Order the arguments as desired. The command checks every rank's cell count, extent, offset and origin, as well as the global count and load range. For BALANCED on multiple ranks it also checks the partitioner's rectangles. On one rank both methods cover the whole grid, so verify the launch metadata separately.

```bash
python ownership.py "$case/input/mask.bin" \
  --run STRIPED 128 "$reference/run.log" \
  --run BALANCED 128 "$balanced/run.log" \
  --run STRIPED 128 "$control/run.log"
```

[PNNL](https://github.com/pnnl/DHSVM-PNNL/blob/29da29452ab516bb10eb72a5b7bc7a845c4bcd08/DHSVM/sourcecode/ParallelDHSVM.c#L257-L463) takes the inclusive float32 cumulative count on each axis, multiplies by a float32 reciprocal, then takes the first index strictly above each fraction and subtracts one. A cut is the zero-based start of the next block. STRIPED splits only the longer axis. MASKED keeps the initial process grid chosen by [GA 5.9.2](https://github.com/GlobalArrays/ga/blob/be84c79b45ccc266bf2aa08b05bce701252fd42e/global/src/base.c#L2567-L2619). With `OLD_DISTRIBUTION=1`, unit chunks and powers of two, [ddb_h2](https://github.com/GlobalArrays/ga/blob/be84c79b45ccc266bf2aa08b05bce701252fd42e/global/src/decomp.c#L666-L698) doubles the axis with the smaller fractional remainder, alternating the tie preference from X. `--enumerate` shows other factor pairs as ALTERNATE for sensitivity analysis. These are hypothetical grids.

Append `--check-chiwawa path/to/Chiwawa/input/mask.bin path/to/STRIPED-4/run.log` to verify the split indices, rank offsets, extents and counts against a four-rank Chiwawa run. The smoke log gives row starts 0, 128, 230, 315 and counts 13,494, 13,800, 13,763, 13,989. The regular GA backing arrays in separate Chiwawa BALANCED startup logs have grids 4 × 1 at four ranks and 4 × 2 at eight. Verify actual startup logs again if the GA version or build options change.

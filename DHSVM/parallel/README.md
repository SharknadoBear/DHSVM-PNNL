# Parallel DHSVM modifications

This directory builds a distributed-memory hydrology solver from [PNNL’s parallel revision 29da294](https://github.com/pnnl/DHSVM-PNNL/tree/29da29452ab516bb10eb72a5b7bc7a845c4bcd08). The serial sources and their build remain separate. [prepare.py](prepare.py) checks the Git archive commit ID, normalizes text line endings and applies the selected patches to a new directory.

**Scope.** The target is the [reconstructed 90 m Delaware case](../../benchmarks/delaware/README.md) with D8 routing, topographic gradients, gridded meteorology, VARCRESS interpolation, streams and impervious drains. The [pilot results](../../benchmarks/delaware/pilots/README.md) cover short simulations. This work does not establish performance for other basins, stream temperature, dynamic water-table gradients, sediment or microplastic transport.

**Choosing a layout.** On Perlmutter, balanced MPI tiles reduced median study-year time by 84.4–90.6% relative to PNNL strips at 128–512 cores. Efficiency improved at all three counts. For this case, use the new MPI binary with `Decomposition = STRIPED` for the shortest measured times, or `Decomposition = BALANCED` for more even cell counts across ranks. The [annual comparison](../../benchmarks/delaware/annual/README.md) includes the one-core runtime correction, 69 numerical checks and the remaining biases against USGS observations.

## Before and after

PNNL already partitions the raster. STRIPED divides the longer axis at cumulative active-cell targets. MASKED also cuts the other axis using marginal counts. The intersections can be empty even when the one-dimensional totals look balanced. For each hydrology step, PNNL accumulates local flux patches into Global Arrays (GA), synchronizes and reads the updated data. Each rank also routes a replica of the entire channel network after collecting lateral inflows.

The new BALANCED layout recursively splits each rectangle along the longer occupied axis. Each cut targets the fraction of work assigned to the ranks on either side. The default uses one unit of work per active cell. A valid split must leave enough active cells for every descendant. A deterministic fallback handles sparse or narrow regions. The rectangles cover the entire grid, including inactive cells. The [partition tests](../../benchmarks/delaware/layouts/README.md) check exact coverage and count active cells again from the mask.

Each rank keeps the same rectangle throughout a run and computes its own vertical physics. Each transfer to another tile is a **water contribution**. Several upstream values may reach the same cell in one time step. Copying an edge row over a receiving row would lose those contributions.

1. Each rank accumulates its own and neighboring D8 destinations in a local patch with one ghost cell around exposed boundaries.
2. At terrain setup the [MPI transport](src/tile_mpi.c) maps ghost coordinates to owners. It first copies elevations from owners to ghost cells. It then reuses the same schedule in reverse for subsurface fluxes. The first surface exchange also maps impervious drainage destinations to owners. Distant drains can skip many tiles. The routing topology and drain ordering must be fixed.
3. Subsequent exchanges send only the scheduled float values. Receives are posted before sends. After completion the owner adds contributions in sender rank order. Corner cells and multiple inflows retain all additions.
4. The original subsurface → channel → surface sequence remains. Channel lateral inflows use a single-precision all-reduce. A cached routing schedule retains channel order and within-order file order. Network storage is still replicated. Global Arrays remains a build and runtime dependency.

Run the MPI executable with `Decomposition = STRIPED` for the geometry control. It uses the PNNL cuts with the same MPI implementation. Comparing that control with BALANCED isolates the geometry effect. Comparing it with PNNL includes changes in interpolation, routing and other kernels. A change in summation order can change the low bits of floating-point fluxes.

## Build and select a layout

From this repository's root, create a PNNL archive from a separate checkout containing the pinned commit. Use new paths for each tree. The Python preprocessing step requires Git. Building the generated trees requires CMake, MPI C/C++ wrappers and Global Arrays built with the same MPI stack.

```bash
git -C "$PNNL" archive --prefix=ref/ --format=tar.gz -o "$work/pnnl-29da294.tgz" 29da29452ab516bb10eb72a5b7bc7a845c4bcd08
python3 DHSVM/parallel/prepare.py "$work/pnnl-29da294.tgz" "$work/reference" \
  --variant reference --audit --profile
python3 DHSVM/parallel/prepare.py "$work/pnnl-29da294.tgz" "$work/mpi" \
  --variant mpi --indexed-startup --active-cells --scatter-maps --land-loop --stream-cells --fuse-output --audit --profile
```

Use the [Perlmutter build and launch instructions](../../benchmarks/delaware/perlmutter/README.md) for the complete GNU, Cray MPICH and GA configuration. For production use without Delaware diagnostics, omit `--audit --profile`. The ordinary reference without instrumentation is available by omitting these flags from the first command. Use identical clock settings on both sides of a timed comparison.

In the input deck, set the following key once.

```ini
[TERRAIN]
Decomposition = BALANCED
```

The upstream default is STRIPED. At one rank both decompositions use the full raster. Multi-rank POINT runs are rejected because the upstream point coordinates are global. A single POINT retains zero lateral subsurface directions. For BASIN the cached active columns must agree with the local cell count. Screen the layout before launching. The [MASKED exclusions](../../benchmarks/delaware/scaling/unsupported-masked.csv) apply to this specific Delaware mask and GA process grid.

## Implementation choices

| Feature | Change |
| --- | --- |
| [Terrain](patches/elevation.patch) | Gather preliminary mask rectangles with MPI_Gatherv and check bounds, overlap and coverage before partitioning. Initialize the one-cell border from adjacent elevations, including inactive cells. Keep the upstream slope and flow-direction calculations. |
| [Weather](patches/weather.patch) | Preserve the station catalog order, tie handling and byte weights. Store positive VARCRESS contributions in station order to skip zero weights. Other interpolation modes retain dense storage. |
| [Routing](patches/tiles.patch) | Use the edge, corner and drain schedules. Use stored terrain directions directly with a fixed topographic gradient. |
| [Channel](patches/channel.patch) | Cache the traversal order, reuse lateral-flow storage and replace the GA lateral accumulation with MPI reduction. |
| [Initialization bounds](patches/state.patch) | Drop two writes outside shorter canopy arrays. Reserve an explicit zero lower-layer capacity entry to preserve the reference's observed 64-bit initialization behavior. The reference source itself is unchanged. |
| `--indexed-startup` | Index segment IDs while reading the network. Distribute drainage records to owners in batches. |
| `--active-cells` | Cache active columns per row, retain raster order and skip empty work in the land and channel loops. |
| `--land-loop` | Requires `--active-cells`. Fuse per-cell resets into subsurface routing and count saturation only if requested. |
| `--stream-cells` | Requires `--active-cells`. Cache stream coordinates in local raster order for road-free hydrology. Retain the original pass for roads or stream temperature. Allocate GA channel fields only when stream temperature requires them. |
| `--fuse-output` | Requires `--active-cells`. Add evaporation, precipitation and snow to their basin totals as each cell finishes vertical physics. Reuse the original expressions and traversal order. Keep the initial full aggregation, post-routing soil totals, radiation and final reduction in place. |
| `--scatter-maps` | Distribute non-mirrored rasters with MPI_Scatterv when the rectangles cover the grid. Pack general rectangles in blocks of up to 16 MiB or a single wider row. Full-width strips can use the source buffer. Other cases fall back to GA. |
| `--cache-shadows` | Retain each calendar month's local shade bytes on first use. Reuse them in subsequent years. This assumes unchanged shade files, a fixed timestep, one model and fixed tiles for the process lifetime. |

The optional shade cache stores all points in the local rectangle, including inactive cells. With eight steps per day the maximum extra storage is 96 bytes per grid point across all twelve months. This adds about 828 MiB for one Delaware rank and at most 36.7 MiB per rank for the 512-tile balanced layout. Monthly vegetation updates still run at every month boundary. Leave the option off for time-varying shade inputs. The annual benchmark also leaves it off because [the trials](../../benchmarks/delaware/pilots/README.md#reusing-monthly-shade-maps) showed mixed results with 16 MiB packing.

An experimental byte raster can be supplied to BALANCED via `DHSVM_TILE_COST_FILE`. It must have exactly NX × NY bytes in global raster order, with zero on inactive cells and 1–255 on active cells. Unset the variable for equal active-cell weights. [Training](../../benchmarks/delaware/layouts/train.py) uses pilot vertical-computation times and vegetation classes. Freeze the cost file before any formal repeats. Record the checksum and screen all its partitions independently.

## Diagnostics and tests

* `--clock` reports initialization, spin-up and the slowest net rank time. `--profile` adds six phase summaries. Set `DHSVM_RANK_PROFILE=1` with profiling to write a new `RankTimings.csv` after the timed interval. Per-phase maxima can occur on different ranks and should not be added.
* `DHSVM_COMM_PROFILE=1` reports bytes, messages, local and remote drain counts and MPI wait seconds at shutdown. It includes spin-up and counts dry transfers. It measures the two routing exchanges only.
* `--audit` enables the [water and timing audit](diagnostics/budget.md), catalog fingerprints and optional [binary snapshots](../../benchmarks/delaware/fields/README.md). Snapshot dates use `DHSVM_SNAPSHOTS`. Use distinct per-rank working directories with matching input links to isolate replicated PNNL text writers.
* [Chiwawa and MPI transport tests](../../benchmarks/delaware/perlmutter/README.md) cover short model runs, uneven partitions, corners, repeated exchanges and distant drains. The [Delaware validation](../../benchmarks/delaware/validation/README.md) compares full-precision gauges, storage and terminal flows. It reports agreement with USGS separately from agreement with PNNL.

Run local unit tests from the repository root. Use Python 3.11 or newer, a C99 compiler, NumPy and the dependencies in the relevant benchmark guides. Set `DHSVM_REFERENCE` to the PNNL checkout. Use a dedicated environment for the weather workflow.

```bash
python -m unittest discover -s DHSVM/parallel/diagnostics -v
for suite in tests layouts perlmutter fields gauges scaling spinup validation; do
  python -m unittest discover -s "benchmarks/delaware/$suite" -v || exit 1
done
```

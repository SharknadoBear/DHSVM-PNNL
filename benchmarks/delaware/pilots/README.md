# Delaware development pilots

## Isolating the weather calculation

The [station trial](../perlmutter/station_trial.py) relinks the tested MPI object files once with a [test-only initializer](../perlmutter/station_trial.c). Both modes compute the same VARCRESS weights. Dense mode expands each station and byte pair into an array of 885 bytes per cell and clears the sparse arrays before the audit. This selects the existing dense traversal in the same executable. The conversion runs before the timed loop. The annual binaries and timing data remain unchanged.

With 4,116,905 active cells the dense traversal considers 3,643,460,925 station slots per pass. The sparse traversal visits 9,141,608 entries, about 2.22 per cell. Four runs used one node, 128 STRIPED ranks and the same April 1–4, 2012 cold-start window as the 32-step pilot. Each row shows the slowest rank’s net loop and the distribution of total vertical time across ranks.

| Order | Storage | Loop (s) | Vertical min (s) | Mean (s) | Max (s) | Launch (s) |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Sparse | 2.003264 | 0.758291 | 0.910719 | 1.286021 | 25.048 |
| 2 | Dense | 5.010483 | 3.292352 | 3.653277 | 4.212617 | 14.590 |
| 3 | Dense | 5.034177 | 3.285300 | 3.658355 | 4.267803 | 14.398 |
| 4 | Sparse | 2.016230 | 0.763559 | 0.908747 | 1.252980 | 11.276 |

Compared with dense storage, sparse storage reduced the mean loop time by 60.0% and the mean vertical stage by 75.1%. Both orderings favored sparse traversal in the timed loop. Launch times reversed order, with the first launch taking longest. This short trial measures the storage and traversal effect during integration. It cannot isolate the annual saving, station search at startup or file-cache effects.

Each run matched the frozen MPI strip pilot’s weights, input deck, budget, all outlets, streamflow and 128 rank snapshots. The common SHA-256 values were `040918f64f90844925b22aca70a07be8c32d217653f2f79367939b24d06e02ab` for `results.sha256` and `108c700d0f19567f978141e3d26417e4e3288b02d4283fe9c9e70ab87de2ec45` for `snapshots.sha256`. The trial executable digest was `b1c6d8401390018871a29a48990c3cb9528fb61b38796f5852938d644e2ef6ec`.

To reproduce it, retain the GNU build directory with CMake Unix Makefiles and the matching 128-rank [profile](../perlmutter/profile.sbatch.in) directory. From the submission directory supply relative names for the paired build, case, profile, tools and Cray MPICH version. The tools directory must contain `collate_snapshots.py`. Review the rendered job and submit it on a Perlmutter CPU node with the same account settings as the original profile.

```bash
python "$repo/benchmarks/delaware/perlmutter/station_trial.py" \
  "$build" "$case" "$profile" "$tools" 8.1.33 > stations.sbatch
```

## Earlier experiments

The [first full-year PNNL diagnostic](annual.md) includes the basin water balance and comparisons at nine USGS stations. The shorter experiments below evaluate implementation choices on pre-study dates.

## Initial implementation (MPI07)

**The striped MPI layout had the shortest integration time at all three rank counts.** Balanced tiles reduced the spread in active cells and the number of bytes sent. More messages and longer waits accompanied that reduction. At 512 ranks, the striped MPI loop took 0.799 s, balanced MPI took 3.876 s and the instrumented PNNL loop took 5.464 s.

These are single, fixed-order profiles of a **four-day cold start** on Perlmutter CPU nodes. The [reconstructed case](../README.md) used 4,116,905 active cells, 885 meteorological stations and 32 three-hour intervals from April 1, 2012 at 00 through April 4 at 21, fixed UTC−05:00. Each allocation ran balanced MPI first, striped MPI second, then striped PNNL. File caching, node conditions, synchronization and first-use costs can all influence the result. The experiment provides no uncertainty estimate, annual efficiency result or comparison with observed flows.

## Products and timing

* **PNNL** uses [upstream parallel commit 29da294](https://github.com/pnnl/DHSVM-PNNL/tree/29da29452ab516bb10eb72a5b7bc7a845c4bcd08) with audit and phase instrumentation.
* **Balanced** and **striped** use the same MPI07 binary with `--active-cells --indexed-startup --audit --profile`. Only `Decomposition` changes between those two runs. See the [preparation script](../../../DHSVM/parallel/prepare.py) and [profile launcher](../perlmutter/profile.sbatch.in). The profiles used Cray MPICH 8.1.33.
* [Product fingerprints](tables/products.csv) identify the executable, [input manifest](../README.md#5-assemble-and-verify-one-immutable-case), deck, budget, outlet, streamflow and field data for every run. MPI07 identifies the measured binary. Subsequent changes to the source can produce a different build.

| Ranks | Product | Active cells per rank | srun (s) | Init (s) | Loop (s) | PNNL loop / loop |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 128 | Balanced | 31,878–32,416 | 26.918 | 4.493 | 3.123 | 4.10 |
| 128 | Striped | 31,084–33,351 | 11.904 | 2.334 | 2.322 | 5.51 |
| 128 | PNNL | 31,084–33,351 | 49.232 | 29.110 | 12.800 | 1.00 |
| 256 | Balanced | 15,904–16,261 | 36.666 | 11.486 | 3.058 | 2.65 |
| 256 | Striped | 14,917–17,432 | 11.544 | 2.400 | 1.294 | 6.26 |
| 256 | PNNL | 14,917–17,432 | 36.245 | 20.072 | 8.104 | 1.00 |
| 512 | Balanced | 7,904–8,184 | 46.706 | 19.075 | 3.876 | 1.41 |
| 512 | Striped | 6,759–9,314 | 11.328 | 2.709 | 0.799 | 6.84 |
| 512 | PNNL | 6,759–9,314 | 30.299 | 16.478 | 5.464 | 1.00 |

[Timing data](tables/timing.csv) separate elapsed `srun` time, maximum rank initialization and [maximum net loop time](../../../DHSVM/parallel/diagnostics/wall.h). Each rank subtracts its own diagnostic intervals before the maximum reduction. The loop includes output flushing and waiting for other ranks before the diagnostic work. Launch includes the wrapper, initialization, diagnostics and shutdown. The loop ratios use the same-rank PNNL run. At 256 and 512 ranks, balanced MPI had a longer end-to-end launch than PNNL.

### Time by phase

Mean seconds per rank accumulated over 32 steps. [Phase records](tables/phases.csv) also contain rank minima and maxima. Phase means or independent maxima need not sum to the measured loop time.

| Ranks | Product | Step init | Vertical | Subsurface | Channel | Surface | Output |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | Balanced | 0.127 | 0.902 | 1.003 | 0.432 | 0.184 | 0.451 |
| 128 | Striped | 0.113 | 0.912 | 0.296 | 0.353 | 0.188 | 0.436 |
| 128 | PNNL | 0.113 | 4.410 | 1.048 | 1.692 | 4.876 | 0.562 |
| 256 | Balanced | 0.912 | 0.416 | 0.857 | 0.572 | 0.065 | 0.209 |
| 256 | Striped | 0.158 | 0.420 | 0.118 | 0.288 | 0.065 | 0.222 |
| 256 | PNNL | 0.156 | 2.322 | 0.589 | 1.538 | 3.108 | 0.306 |
| 512 | Balanced | 2.122 | 0.189 | 0.641 | 0.787 | 0.028 | 0.098 |
| 512 | Striped | 0.191 | 0.188 | 0.057 | 0.204 | 0.032 | 0.112 |
| 512 | PNNL | 0.196 | 1.241 | 0.339 | 1.483 | 2.014 | 0.152 |

### Routing exchanges

[Traffic counters](tables/traffic.csv) count each remote float32 payload once at its sender over all ranks and steps. MB means 10⁶ bytes. Only the [MPI surface and subsurface plans](../../../DHSVM/parallel/src/tile_mpi.c) expose these counters. They exclude setup, channel collectives, protocol overhead and self transfers. Waits are rank means of total seconds inside `MPI_Waitall`. This includes delays caused by peers arriving late. PNNL traffic was unmeasured.

| Ranks | Product | Messages | MB | Subsurface wait (s) | Surface wait (s) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 128 | Balanced | 45,248 | 37.69 | 0.2333 | 0.0132 |
| 128 | Striped | 16,896 | 146.25 | 0.0357 | 0.0084 |
| 256 | Balanced | 96,832 | 54.26 | 0.0742 | 0.0056 |
| 256 | Striped | 43,744 | 290.50 | 0.0241 | 0.0044 |
| 512 | Balanced | 205,984 | 78.11 | 0.2203 | 0.0023 |
| 512 | Striped | 125,920 | 563.34 | 0.0164 | 0.0031 |

At 512 ranks the largest mean phase difference between the MPI layouts was in step initialization, 2.122 s versus 0.191 s. Investigate read order and initialization separately from routing. Rotating launch order and repeating runs would help distinguish layout effects from first-use costs.

## Numerical checks

Each MPI run is paired with the PNNL run at **the same rank count** for the [water budget](tables/water.csv), [gauge volumes](tables/gauges.csv) and [terminal discharges](tables/outlets.csv). All nine runs had the same meteorological catalog and weight fingerprints. All 32 timestamps and [storage and flux identities](../validation/README.md) were checked per run.

* Combined signed residuals ranged from −185.139 to −185.054 m³, about −0.000078% of precipitation. The largest absolute change in signed residual from paired PNNL was 0.06421 m³.
* At every step the 378 terminal volumes summed to the budget outlet volume within floating-point tolerance. Across all six comparisons, the largest single-terminal synchronous difference was 7.234 × 10⁻⁷ m³/s. The maximum absolute difference in combined four-day outflow was 0.00000337% of paired PNNL volume.
* Gauge locations identify **simulated** nested reaches. For each site the table shows maxima over six comparisons. Volume error is the absolute total-volume difference divided by PNNL total volume. Flow error is the largest simultaneous three-hour flow difference divided by the four-day PNNL peak at that gauge. Each maximum can come from a different run.

| Site | River | Volume error (%) | Flow error (% of peak) | Max difference (m³/s) |
| --- | --- | ---: | ---: | ---: |
| 01463500 | Delaware | 1.54e−6 | 8.97e−6 | 1.81e−7 |
| 01474500 | Schuylkill | 4.74e−6 | 2.58e−5 | 2.71e−7 |
| 01465798 | Poquessing | 2.68e−6 | 1.87e−5 | 4.52e−8 |
| 01467048 | Pennypack | 7.93e−6 | 2.47e−5 | 9.04e−8 |
| 01467081 | South Branch Pennsauken | 1.04e−5 | 4.88e−5 | 7.91e−8 |
| 01467087 | Frankford | 2.80e−6 | 1.96e−5 | 1.36e−7 |
| 01467150 | Cooper | 9.32e−6 | 2.44e−5 | 2.83e−8 |
| 01477000 | Chester | 9.37e−6 | 2.32e−5 | 1.13e−8 |
| 01481500 | Brandywine | 1.02e−5 | 3.06e−5 | 5.65e−8 |

### Single field snapshot

The snapshot uses a **common PNNL-128 reference** for all configurations. The snapshot label is the interval beginning April 4 at 21. It records the state after that step. The [field comparator](../fields/README.md) used PNNL-256 and PNNL-512 to propose field-specific absolute and relative limits with spread multiplier 2 and precision multiplier 8. Those two profiles measure cross-rank variation. They do not establish same-layout repeatability or annual tolerances.

All 4,116,905 active cells were checked across ten fields in each MPI run. No sample exceeded the exploratory limits. The [field table](tables/fields.csv) includes maximum-error cell IDs, RMSE and limits. Blank failure counts indicate PNNL calibration inputs. The following values are maximum absolute differences from PNNL-128 across the indicated rank counts. Soil moisture is volumetric and the other fields are water depths in meters.

| Field | PNNL 256/512 | Balanced MPI | Striped MPI |
| --- | ---: | ---: | ---: |
| moist0 | 3.54e−3 | 1.73e−5 | 3.35e−6 |
| moist1 | 3.47e−4 | 3.19e−5 | 3.19e−5 |
| moist2 | 2.17e−4 | 6.38e−6 | 6.38e−6 |
| moist3 | 9.87e−5 | 1.42e−5 | 1.42e−5 |
| Snow water equivalent | 0 | 0 | 0 |
| Runoff | 9.09e−13 | 9.09e−13 | 9.09e−13 |
| Infiltration excess | 2.33e−10 | 1.46e−10 | 1.75e−10 |
| Saturated flow | 1.02e−8 | 1.40e−8 | 1.40e−8 |
| Detention | 0 | 0 | 0 |
| Canopy interception | 7.28e−12 | 7.28e−12 | 7.28e−12 |

## Recreate the public tables

Use Python 3.11+ from this directory with the original profile receipts stored outside Git. Name each directory freely and place its log adjacent to it, e.g. `r128/` and `r128.log`. Each directory must contain `mpi-BALANCED/`, `mpi-STRIPED/` and `reference-STRIPED/` with `manifest.txt`, `results.sha256`, `run.in` and the three recorded outputs under `output/`.

The field report directory must contain `pnnl/{limits.json,fields.csv}` and `mpi/{comparison.json,fields.csv}` from [fields.py](../fields/fields.py). Use repeat names `p256` and `p512` and candidate names `b128`, `s128`, `b256`, `s256`, `b512`, `s512`. The extractor verifies the field reports and their linked tolerance digest. Recomputing per-cell errors requires the original binary snapshots. The reference snapshot SHA-256 covers values in global active-cell order. Other snapshot hashes cover the corresponding rank-ordered binary streams.

```bash
R=/data/pilot-receipts
python extract.py tables --check --fields "$R/fields" \
  --profile 128 "$R/r128" --profile 256 "$R/r256" --profile 512 "$R/r512"
```

To write a fresh copy, replace `tables --check` with a new directory path. [extract.py](extract.py) verifies input and product hashes, checks completion markers, validates all budget and outlet rows and exports only the listed numerical records, public labels and SHA-256 digests. Raw logs, absolute paths and runtime identifiers stay outside the public tables.

## Raster distribution and land loops (MPI08)

The [two-pass experiment](tables/trials.csv) covered 120 steps on April 1–15, 2012 at 128 and 512 ranks. The [trial script](../perlmutter/trial.sbatch.in) runs the initial balanced implementation, map scattering alone, land-loop changes alone, both changes together and the combined implementation on PNNL strips. It then reverses the order. [trial_summary.py](../perlmutter/trial_summary.py) reads the job directories and adjacent logs.

At 512 ranks the combined balanced loop took 2.188 and 2.193 s, down from 5.145 and 4.094 s. At 128 ranks the difference was small, 8.025 and 8.069 s versus 8.175 and 8.144 s. The balanced runs at each rank count had byte-identical decks, budgets, outlets and streamflow files across the four builds. The striped control has a different deck and summation order. The inventory equality flag includes the deck. The striped control remained slightly faster in both orders.

Map scattering accounted for most of the observed improvement at 512 ranks. It also reduced initialization from 17–19 s to about 2 s. The trial measures the resulting program, including synchronization costs. It cannot isolate a hardware cause for the change in loop time.

## Work estimates and tile geometry (MPI10)

The [held-out comparison](tables/cost.csv) uses 512 ranks. [Training](../layouts/train.py) fit per-vegetation costs from April–June 2012 without accessing the study year. The [cost trial](../perlmutter/cost.sbatch.in) timed July–October 2012 (984 steps) after 728 training-period steps in each run. The communication counters span all 1,712 steps. The [extractor](../perlmutter/cost_summary.py) expects the job directory, its sibling log, and a copy of each run's TILE lines in `tiles.log`.

| Layout | First pass (s) | Reverse pass (s) | Slowest / mean vertical time |
| --- | ---: | ---: | ---: |
| Equal active cells | 15.611 | 15.023 | 1.249–1.258 |
| Cost-weighted | 15.047 | 15.082 | 1.229–1.233 |
| PNNL strips in MPI | 14.416 | 14.597 | 1.312–1.324 |

The weights reduced the spread in vertical computation in both passes. The overall time improved only in the first pass, so the equal-cell partition remains the default. Strips gave the shortest loop in both passes, despite greater disparity in vertical time. Across the nine gauges and these layouts the largest volume difference from the first equal-cell run was under 0.000004%, and the largest step difference was under 0.000055% of that station's peak. These comparisons apply to the pilot window.

The preceding MPI09 trial stopped in setup with an OFI transport error. MPI10 replaced the preliminary GA mask collection and elevation exchange, then passed all 16 transport fixtures and completed these six runs. The error's precise cause remains unresolved. Both the reference and MPI builds still use Global Arrays.

## Low-rank timing checks

The [short-run table](tables/short.csv) uses the four-day April 2012 case with shading and the MPI10 options. At eight ranks PNNL completed initialization in 320.64 s and the 32 steps in 108.03 s. The corresponding MPI times were 6.94 s and 22.28 s. The largest gauge differences were 0.0000042% of total volume and 0.000021% of peak flow. These are checks before a long allocation. They do not establish annual performance or efficiency.

The first one-rank PNNL test reached the 29-minute limit during startup. Its dense VARCRESS station sort alone uses 4,116,905 × 885² comparisons. The regular-queue rerun completed. One-rank PNNL initialization took 2,463.55 s, with 519.55 s of integration and 4.25 s of diagnostics. The corresponding MPI10 times were 26.93, 88.93 and 4.25 s. The PNNL launch projected to 27.24 hours over 5,840 steps. This projection extrapolates one short weather sample, so the annual reservation allowed extra time.

For each paired eight-rank or one-rank test, use the [profile launcher](../perlmutter/profile.sbatch.in) with the two configurations `reference-STRIPED` and `mpi-BALANCED`. Use the regular CPU queue for long tests. [short.py](short.py) takes the two build digests as `--pnnl` and `--mpi` and one `--profile` argument per run directory. It verifies inputs and product hashes, all recorded gauge and outlet values and phase clocks. Supply its CSV output to [forecast.py](../perlmutter/forecast.py) along with the high-rank profile rows to estimate resource needs.

## Stream cells and basin output

The [stream cache](tables/streams.csv), [output fusion](tables/fuse.csv) and [cache removal](tables/omit.csv) tests use equal-active-cell tiles. Each comparison follows the same order, control then test followed by test then control. The seconds below cover the 984 steps from July 1 through October 31, 2012. All configurations first advanced 728 steps from April 1. Positive savings mean a shorter loop. The percentages compare the two-run means within an allocation.

| Change | Ranks | Control (s) | Test (s) | Savings |
| --- | ---: | ---: | ---: | ---: |
| Cache local stream cells | 128 | 62.021, 61.390 | 62.223, 61.572 | −0.31% |
| Cache local stream cells | 512 | 14.980, 15.005 | 14.923, 14.863 | 0.67% |
| Fuse output with cache enabled | 128 | 62.375, 62.316 | 55.092, 55.590 | 11.23% |
| Fuse output with cache enabled | 512 | 14.859, 14.767 | 13.215, 13.329 | 10.41% |
| Remove cache with fusion enabled | 128 | 55.361, 55.397 | 55.653, 55.409 | −0.27% |
| Remove cache with fusion enabled | 512 | 13.339, 13.224 | 13.501, 13.453 | −1.47% |

Moving precipitation, evaporation and snow totals into the vertical loop reduced mean output time per rank from 14.01 to 7.37 s at 128 ranks and from 2.87 to 1.29 s at 512. It increased vertical time slightly. Both passes at both counts still finished sooner. The cache alone had mixed effects. Removing it after fusion increased elapsed time in all four pairs, although the smallest difference was only 0.012 s. The [selected build](../perlmutter/check-pair.sbatch.in) keeps both changes. Two passes provide limited evidence for the small cache effect.

Within each experiment at a given rank count, all four SHA-256 inventories agreed on the deck, budget, outlets and gauge text for the full 1,712 steps. Both experiments with fusion also checked `Aggregated.Values`, `Mass.Balance`, `Mass.Final.Balance` and `Stream.Flow`. The fusion test binary and the cache-removal control share digest `ddafa31315ed8bdccf034803eac91fa9b3c38db7f0afd978d5a0e31deb5b6546`. The [launch instructions](../perlmutter/README.md) explain the labels and timing reset. These data measure incremental changes to the MPI code on pre-study dates.

## Paired build before the shade trials

The earlier [MPI source](https://github.com/SharknadoBear/DHSVM-PNNL/tree/5e70684531a334faa5b0732b6973daaf259981b2/DHSVM/parallel) uses equal active-cell weights and an 8 MiB raster buffer. The [paired build at that revision](https://github.com/SharknadoBear/DHSVM-PNNL/blob/5e70684531a334faa5b0732b6973daaf259981b2/benchmarks/delaware/perlmutter/check-pair.sbatch.in) enables indexed startup, active columns, map distribution, a combined land loop, stream caching and output fusion. The test used GNU 14.3.0 with `-O3 -DNDEBUG`, CMake 3.28.3, Global Arrays 5.9.2 and Cray MPICH 8.1.33 on Perlmutter CPUs. SHA-256 fingerprints in the [Chiwawa table](tables/chiwawa.csv) identify the executables used in these checks. The PNNL binary matches the [eight-rank pilot](tables/short.csv).

The [Chiwawa fixture](../perlmutter/chiwawa.py) used 55,046 active cells, 13 stations and one terminal reach. The PNNL runs used one and four ranks. The MPI runs used one, four and eight balanced tiles and a four-strip control. All six runs had identical weather signatures and identical full-precision gauge volumes at each of the 56 steps, totaling 24,397,763.32 m³. Absolute combined residuals were below 0.000193% of precipitation. The input fixture sets the outlet marker to zero and uses VARCRESS interpolation.

### Delaware cold start

[Four-day profiles of the selected pair](tables/selected.csv) cover April 1–4, 2012 using the same launch order and diagnostics as MPI07. Each value is one measurement, in seconds. The launch column covers initialization, the loop, diagnostics and shutdown.

| Ranks | PNNL loop | MPI balanced loop | MPI striped loop | Launch, PNNL / balanced / striped |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 12.924 | 2.042 | 2.040 | 48.712 / 27.460 / 11.343 |
| 256 | 8.069 | 1.051 | 0.994 | 36.137 / 27.465 / 10.717 |
| 512 | 5.635 | 0.616 | 0.518 | 32.421 / 26.764 / 10.873 |

The balanced loop was 84–89% shorter than the PNNL loop. The striped MPI control also ran faster than PNNL at all three counts. At 512 ranks it took 0.098 s less than balanced MPI. The largest difference in phase means was step initialization, 0.126 s on balanced tiles versus 0.056 s on strips. Balanced always ran first here, which limits the interpretation of initialization and launch costs.

All nine short runs had absolute combined residuals below 0.000079% of precipitation. Against PNNL at matching rank counts, the largest gauge-volume difference across the six MPI runs was 0.0000106%, and the maximum synchronous flow difference was 0.0000488% of the corresponding four-day peak. To reproduce the table, run [short.py](short.py) with the executable hashes from the Chiwawa table and a `--profile` directory for each of the three counts. These four-day tests cannot establish annual speedup, efficiency or accuracy.

The earlier PNNL-only [April 4 limits](tables/selected-limits.json) remained fixed for an independent check of all nine runs, including the rebuilt PNNL runs. The [field report](tables/selected-fields.csv) and [comparison digests](tables/selected-comparison.json) show zero failures in 370,521,450 comparisons. The snapshot reference is the earlier 128-rank PNNL run. Labels `p`, `b` and `s` identify PNNL, balanced MPI and striped MPI. These exploratory limits apply to one pre-study date. The formal calibration requires the PNNL repeats for all four study-year dates.

### Reversed order at 512 ranks

The [longer geometry test](tables/geometry.csv) used the cached, fused pilot program with a July 1 clock reset. [Run strips first](../perlmutter/README.md), then tiles twice, then strips again. All four runs started April 1, 2012. [geometry_summary.py](../perlmutter/geometry_summary.py) checks the executable, inputs, active counts, outputs, clocks and communication counters.

| Layout and order | Loop (s) | Step initialization (s) | Vertical (s) | Subsurface (s) | Channel (s) | Launch (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Strips 1 | 13.251 | 0.869 | 5.694 | 1.146 | 3.343 | 56.859 |
| Tiles 1 | 13.283 | 1.126 | 5.716 | 1.278 | 2.918 | 39.858 |
| Tiles 2 | 13.271 | 1.126 | 5.732 | 1.295 | 2.872 | 39.863 |
| Strips 2 | 12.567 | 0.845 | 5.703 | 1.129 | 2.783 | 38.768 |

The slowest launch again occurred first, now on strips. The 984-step tile loop took 0.24% and 5.60% longer than the corresponding strips, or 2.85% longer comparing means. Mean step initialization on tiles remained about 0.27 s higher per rank over July–October. The short-profile 18.8% loop gap narrowed with warm-up. The difference in run order and duration prevents attribution to a single cause.

Across the 1,712 steps including warm-up, tiles reduced off-rank routing payload from 30.139 to 4.179 GB (86.1%) while increasing the message count from 6.737 million to 11.020 million. Average subsurface wait time per rank increased from about 0.79 s to 1.09 s. Against the first strip run, the largest July–October gauge-volume difference was 0.00000351% and the largest synchronous difference was 0.0000547% of peak. These results support retaining the strip control in the annual experiment.

### Raster packing

A single Delaware shade plane contains 9,039,011 bytes. The original 8 MiB packing limit required two collective calls per plane on general tiles. Raising it to 16 MiB permits a single call. Full-width strips already use the decoded input array directly.

In the [512-rank test](tables/block.csv), the 984-step loop went from 13.263 to 12.935 s and from 13.359 to 12.960 s, savings of 2.47% and 2.98%. Step initialization averaged 1.128 s per rank at 8 MiB and 0.845 s at 16 MiB. The deck and seven output hashes matched for all 1,712 steps. Both builds used stream caching and output fusion. The `base` rows use the earlier 8 MiB setting and `fused` rows use 16 MiB. This change followed the four-day profiles and the geometry test above.

### Reusing monthly shade maps

The [repeated-month trial](tables/shadows.csv) advanced the full basin from April 2010 through March 2012. A trial-specific clock reset on April 1, 2011 isolates the last 2,928 steps, including leap day. Each job ran the control, two cached trials and the control again on the same allocation. The 512-rank job used the 8 MiB raster buffer. The 256-rank job used 16 MiB. The cache reduced file reads from 25 to 12 in every pair. Within each job the input deck and seven output files had identical SHA-256 hashes across all four trials.

| Ranks | Control 1 (s) | Cached 1 (s) | Cached 2 (s) | Control 2 (s) | Change in mean loop time |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 86.488 | 85.009 | 85.825 | 85.465 | −0.65% |
| 512 | 43.527 | 42.515 | 42.649 | 43.908 | −2.60% |

At 512 ranks the loop improved by 2.32% and 2.87%. At 256 ranks the two orderings disagreed. The first loop improved by 1.71%, the second took 0.42% longer. Mean time in step initialization dropped by 35.4% at 512 and 10.4% at 256. Changes in other phases can exceed these small elapsed savings. These tests use the [lead-in weather](../spinup/README.md) and have no bearing on measured USGS skill.

The [second 512-rank trial](tables/shadows-block16.csv) used the selected 16 MiB buffer. The two control loops took 42.353 and 42.915 s. Caching took 42.884 and 42.826 s, a 1.25% slowdown and a 0.21% saving. Step initialization averaged 14.35% less time with the cache, while the total loop averaged 0.52% more. The same seven output checksums matched. With mixed loop results at both counts using 16 MiB, the annual build leaves `--cache-shadows` off. This also avoids an additional 828 MiB on the one-rank run.

## Build for the annual comparison

The [frozen solver source](https://github.com/SharknadoBear/DHSVM-PNNL/tree/d0ad1cebb50a0a1abae5fcbb796f4783b34c6d82/DHSVM/parallel) uses the [paired build options](../perlmutter/check-pair.sbatch.in), a 16 MiB raster buffer, equal active-cell weights and no shade cache. Benchmark scripts leave the April 2013 timing boundary in place. [Executable digests and Chiwawa results](tables/release-chiwawa.csv) cover all six 56-step fixtures. Their gauge volumes matched exactly, and the paired PNNL executable retained its previous SHA-256. All 16 transport checks passed.

| Physical cores | PNNL STRIPED loop (s) | MPI BALANCED loop (s) | MPI STRIPED loop (s) |
| ---: | ---: | ---: | ---: |
| 128 | 12.979 | 2.095 | 2.070 |
| 256 | 8.105 | 1.049 | 1.012 |
| 512 | 5.649 | 0.700 | 0.527 |

The [April 1–4, 2012 checks](tables/release.csv) verified all 2,688 pre-launch CPU assignments and [rank rectangles](../layouts/ownership.py) across the nine runs. The largest absolute combined water residual was 0.0000781% of precipitation. Relative to PNNL at the same rank count, maximum gauge-volume error was 0.0000106% and the largest synchronous deviation was 0.0000488% of peak.

Each loop time is a single cold-start measurement. Both MPI layouts ran much faster than PNNL. The MPI strip control was faster than balanced tiles at all three counts. Annual comparisons need the extended initialization, full study-year observations, three repeats and independent PNNL field calibration.

The [field checks](tables/release-fields.csv) passed all 370,521,450 cell comparisons against the original four-day PNNL reference with the [pilot limits](tables/selected-limits.json). The [snapshot hashes](tables/release-comparison.json) for each of the six MPI runs are identical to their [earlier counterparts](tables/selected-comparison.json) with the 8 MiB build. All three PNNL hashes changed between the two sets of runs with the same executable. This illustrates the value of measuring reference variability separately. The largest absolute shallow soil moisture difference from the original reference was 0.00354 m³/m³ in the 256-core PNNL run.

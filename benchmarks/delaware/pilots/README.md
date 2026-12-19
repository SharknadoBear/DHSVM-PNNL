# Delaware development pilots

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

The one-rank PNNL test reached the 29-minute limit during startup. Its dense VARCRESS station sort alone uses 4,116,905 × 885² comparisons. The timeout gives a lower bound on startup time and no measurement of the integration rate. Continuous spin-up plus evaluation requires 5,840 intervals. To fit 48 hours, mean integration and diagnostic time together must be less than (172,800 seconds minus fixed costs) / 5,840 per step.

For each paired eight-rank or one-rank test, use the [profile launcher](../perlmutter/profile.sbatch.in) with the two configurations `reference-STRIPED` and `mpi-BALANCED`. Use the regular CPU queue for long tests. [short.py](short.py) takes the two build digests as `--pnnl` and `--mpi` and one `--profile` argument per run directory. It verifies inputs and product hashes, all recorded gauge and outlet values and phase clocks. Supply its CSV output to [forecast.py](../perlmutter/forecast.py) along with the high-rank profile rows to estimate resource needs.

# Delaware annual benchmark on Perlmutter

**Balanced MPI met both goals at 128, 256 and 512 cores.** All three paired repeats at each target ran faster and had higher parallel efficiency. The three-hour weather and terrain inputs, model state and observation records were shared across the benchmark. The [reconstructed Delaware case](../README.md) covers 12 HUC8 watersheds. The study year is April 1, 2013 through March 31, 2014.

| Cores | PNNL strips (s) | MPI tiles (s) | Time saved | PNNL efficiency | MPI tile efficiency |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 1,160.44 | 181.19 | 84.4% | 31.9% | 40.1% |
| 256 | 705.10 | 88.35 | 87.5% | 26.3% | 41.1% |
| 512 | 474.10 | 44.55 | 90.6% | 19.5% | 40.8% |

The target required at least 20% lower median study-year time and higher efficiency at two of the three counts, with no consistent regression at the third. Even the slowest tile run beat the fastest eligible PNNL run at each target. Efficiency ranges also remained separate using the extremes of the one-core and multi-core timings. [All repeats and comparisons](scaling.json) include ranges and paired differences.

The fastest overall option here was MPI with the original strips. The [layout control](#why-the-code-ran-faster) separates the benefit of the new implementation from the effect of the 2D cuts. All 69 runs met the numerical and water-balance criteria. The uncalibrated model still overpredicted discharge at every [USGS station](#how-well-the-reconstruction-matches-usgs).

![Annual time, speedup, efficiency and median savings across the benchmark](annual-scaling.png)

## What was timed

One MPI rank ran per physical CPU core with one thread per rank and up to 128 ranks per Perlmutter node. All 8,826 task bindings across the 69 jobs were checked. The [frozen implementation](https://github.com/SharknadoBear/DHSVM-PNNL/tree/d0ad1cebb50a0a1abae5fcbb796f4783b34c6d82/DHSVM/parallel) and [PNNL parallel reference](https://github.com/pnnl/DHSVM-PNNL/tree/29da29452ab516bb10eb72a5b7bc7a845c4bcd08) used GNU 14.3.0, Cray MPICH 8.1.33 and Global Arrays 5.9.2 with MPI RMA. Both Release builds had the same audit and timing instrumentation. See [build and run instructions](../perlmutter/README.md) and [selected options](../pilots/README.md#build-for-the-annual-comparison).

Each run used 4,116,905 active 90 m cells, the same nominal state after a two-year lead-in, and the same [input manifest](../manifests/all.sha256). Each job advanced continuously from April 1, 2012 through March 31, 2014. Only the second year contributes to the formal time. Continuous runs avoid the documented [restart discontinuity](../spinup/README.md). The preceding two-year lead-in was prepared once and is outside all three clocks.

* **Study year** measures the slowest rank’s net loop for 2,920 three-hour steps, including normal output, MPI and waiting. It excludes initialization, the warm-up year and audit intervals.
* **Launch** is the elapsed model launch, including initialization, both simulation years, diagnostics and shutdown.
* **Job** uses Slurm elapsed time, including the launch, input preparation and verification, excluding queue time. These clocks overlap. Each entry is a separate median of three repeats.

| Cores | Launch, PNNL → tiles (s) | Launch saving | Job, PNNL → tiles (s) | Job saving |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 2,455.2 → 465.1 | 81.1% | 2,480 → 490 | 80.2% |
| 256 | 1,497.8 → 244.2 | 83.7% | 1,525 → 274 | 82.0% |
| 512 | 1,012.6 → 138.0 | 86.4% | 1,049 → 174 | 83.4% |

Across the nine target jobs per solver the summed job time fell from 4 h 12 min 54 s to 46 min 56 s. The sum measures occupied time across jobs, which could overlap in real time. [Step accounting](step_memory.csv) includes elapsed seconds, node-hours and the maximum sampled resident memory per task.

### Controls and exclusions

The matrix includes strips in PNNL and balanced MPI at every doubling from 1 through 512 cores. The same MPI binary also ran the original strips at 128, 256 and 512 cores. All 23 configurations ran three times. [MASKED preflight](../scaling/unsupported-masked.csv) identified 10, 28 and 70 ranks with no active cells at these counts. The PNNL terrain sort assumes a nonempty domain. We excluded these nine slots before timing. STRIPED was the only eligible PNNL layout at every target.

The original six PNNL jobs stopped after 2,709 complete budget steps at one rank and 3,480 at two ranks. The interrupted streamflow files retained 2,710 and 3,454 complete records respectively. The [GA group-lifetime correction](../perlmutter/group-lifetime.md) releases a temporary MPI group after translation at two verified call sites. The replacements used the same PNNL executable and inputs. All complete water, outlet and streamflow records from the interrupted jobs [matched the corresponding prefixes byte for byte](prefix-comparison.csv). The failures consumed 70.14 node-hours and contribute no timings. The correction applies only to the six low-rank PNNL measurements. All PNNL efficiency figures depend on this corrected one-core time. The high-core comparisons use the original runtime.

### Why the code ran faster

The one-core speedup was already 5.10×. Each solver’s parallel efficiency is `median(T₁) / (p × median(Tₚ))` for p cores. The one-core times were 47,441.05 s for PNNL and 9,300.77 s for MPI. The MPI strip control shares the MPI one-core anchor.

| Cores | MPI strips (s) | Tiles vs MPI strips, extra time | PNNL and MPI strips, active cells per rank | Tiles, active cells per rank |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 177.17 | 2.3% | 31,084–33,351 | 31,878–32,416 |
| 256 | 85.84 | 2.9% | 14,917–17,432 | 15,904–16,261 |
| 512 | 42.85 | 4.0% | 6,759–9,314 | 7,904–8,184 |

**For the fastest tested configuration on this basin, choose MPI with STRIPED.** Tiles balanced cell counts more evenly. MPI strips still finished sooner in every target repeat. In a separate [pilot at 512 ranks](../pilots/README.md#reversed-order-at-512-ranks), tiles cut routing payload by 86.1% while raising message count from 6.74 to 11.02 million. Message traffic was measured in that pilot only.

The large annual gains come from the implementation as a whole. The [modification guide](../../../DHSVM/parallel/README.md) explains interpolation over contributing stations, local land loops, scheduled exchanges and channel routing. In a separate [128-core traversal trial](../pilots/README.md#isolating-the-weather-calculation), skipping zero weights cut the four-day loop by 60.0% relative to scanning every station with the same MPI implementation. The annual measurements combine all changes.

For the median 512-core run, mean time across ranks for surface routing fell from 199.76 to 1.99 s, vertical work from 112.56 to 20.48 s and channel work from 109.81 to 10.83 s. The two largest remaining stages are vertical physics and the replicated channel network. These times include waits within each stage. Mean stage times need not sum to the slowest rank’s elapsed time. Startup, warm-up, diagnostics and verification also limit whole-job gains.

![Mean stage time and slowest rank loop for the median run](annual-stages.png)

## Water and discharge

Each run’s rank extents and active counts matched the [mask and independent partition checks](../layouts/README.md). Separately, all 16 [transport tests](../../../DHSVM/parallel/tests/transport.c) passed on 1, 3, 4 and 8 ranks. They compare exact integer-valued fluxes per cell against a whole-domain ledger and Global Arrays across repeated exchanges. Cases include corner neighbors, long-distance drains and multiple contributions to a destination.

The [annual water ledgers](validation/budgets.csv) summarize checks performed at every 3-hour interval. The signed residual equals the change in land and channel storage plus exports minus net input. Only water leaving the 378 terminal reaches counts as basin discharge. Transfers between land and channels cancel. The [ledger equations](../validation/README.md) include the surface and saturated-flow stores.

| Maximum absolute difference or residual across all 69 runs | Observed | Limit |
| --- | ---: | ---: |
| Annual volume at each gauge, % of its PNNL volume | 0.00001533% | 0.01% |
| Synchronous 3-hour flow, % of that gauge’s PNNL peak | 0.001181% | 0.1% |
| Combined annual balance, % of reference precipitation | 0.0001862% | 0.1% |
| Change in signed balance, % of reference precipitation | 0.000000781% | 0.01% |

All [621 gauge comparisons](validation/discharge.csv) passed and the first annual maximum occurred at the same three-hour step as in the one-core PNNL run at each gauge. The largest annual closure error was 0.002389 mm. The largest single-step error was 0.000003832 mm and the largest cumulative drift from April 1 was 0.002617 mm. Each maximum is bounded upward at the displayed precision. The absolute land, channel and lateral-transfer residuals stayed below 0.002474, 0.0000966 and 0.000000139 mm respectively. The maxima can occur on different runs.

## How well the reconstruction matches USGS

The nine stations are [candidate matches](../manifests/station_crosswalk.csv) for the rivers in the study. Trenton is inside the model domain. The Pennsauken gauge samples the South Branch. Cooper has the largest drainage area discrepancy at +6.63%. The reconstructed terrain, channel classes, weather timing and initial states introduce uncertainty. Reservoir operations, diversions, sewers and tidal backwater are outside this experiment.

We compared the same 365 Eastern civil days at every site. Time-weighting the overlaps of 3-hour intervals accounts for daylight saving time. The 3,285 site-days include 158 approved estimates. None coincided with the observed daily maximum at its site. The table uses the one-core PNNL reference. [Scores for every run](validation/usgs/scores.csv) cover 226,665 daily pairs, with KGE defined as in 2009. Positive bias means high simulated discharge.

| River or creek | USGS | Bias | RMSE (m³/s) | Pearson r | KGE |
| --- | --- | ---: | ---: | ---: | ---: |
| Delaware at Trenton | 01463500 | +27.08% | 345.62 | 0.562 | 0.006 |
| Schuylkill | 01474500 | +35.42% | 115.75 | 0.451 | 0.010 |
| Poquessing | 01465798 | +69.64% | 2.20 | 0.745 | 0.038 |
| Pennypack | 01467048 | +31.21% | 5.00 | 0.735 | 0.124 |
| South Branch Pennsauken | 01467081 | +8.56% | 0.73 | 0.785 | 0.653 |
| Frankford | 01467087 | +81.94% | 3.48 | 0.694 | −0.142 |
| Cooper | 01467150 | +39.06% | 1.12 | 0.781 | 0.535 |
| Chester | 01477000 | +23.72% | 5.87 | 0.704 | −0.043 |
| Brandywine | 01481500 | +39.30% | 33.84 | 0.627 | −0.779 |

The reconstruction overpredicted annual flow at every site. Across all layouts and repeats, KGE changed by less than 0.000000052 relative to the reference. The numerical agreement shows that the faster implementation preserves this case’s behavior. The observed biases remain a limitation for hydrologic applications.

![Observed discharge and two nearly overlapping simulations at nine USGS gauges](annual-hydrographs.png)

## Cell comparisons

We froze the [tolerances](calibration/limits.json) using the one-core PNNL reference and [29 other PNNL runs](calibration/fields.csv) before examining MPI fields. Each value had to satisfy `|candidate − reference| ≤ atol + rtol × |reference|`. The [calibration rule](../fields/README.md) uses twice the PNNL spread with an eight-spacing float32 floor. Excluding the other corrected low-rank runs left every limit unchanged. The frozen file’s SHA-256 is `4a082963a5cdb19bd482ca7c456aade83925349f23f5af9103d787293d17614e`.

All 4,116,905 active cells appeared exactly once in each snapshot. The dates at 21:00 fixed UTC−05 represent rain on June 7, 2013 (39.71 mm that day), drier conditions on October 6 (8.16 mm over ten days), snow on February 13, 2014 (97.51 mm mean snow water equivalent) and the final step on March 31. Values in parentheses are basin means from the reference.

**No violations in 11,197,981,600 comparisons.** Each of the 68 other runs was compared with the reference at four dates for ten quantities. The table reports the largest absolute difference observed in each group. The first four rows are volumetric moisture fractions. Water depths are in meters. Relative limits are fractions. The absolute limit alone is only the first term of the test.

| Field | PNNL strips | MPI tiles | MPI strips | Absolute limit | Relative limit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Moisture 0 | 0.003977 | 0.003132 | 0.003977 | 0.007953 | 0.003566 |
| Moisture 1 | 9.017e−5 | 6.664e−5 | 9.684e−5 | 1.803e−4 | 3.779e−5 |
| Moisture 2 | 2.429e−4 | 3.748e−5 | 7.334e−5 | 4.859e−4 | 5.856e−6 |
| Moisture 3 | 0.001102 | 1.088e−5 | 0.001102 | 0.002204 | 9.537e−7 |
| Snow water equivalent | 0 | 0 | 0 | 1.195e−7 | 9.537e−7 |
| Runoff | 0.002954 | 0.0001932 | 0.002954 | 0.001597 | 0.07026 |
| Surface excess | 0.002954 | 0.0001932 | 0.002954 | 0.001437 | 0.06717 |
| Saturated flow | 1.973e−4 | 2.535e−6 | 1.973e−4 | 2.403e−7 | 0.03014 |
| Detention | 0 | 0 | 0 | 1.121e−44 | 9.537e−7 |
| Canopy water | 2.561e−9 | 2.328e−10 | 2.561e−9 | 3.065e−9 | 1.815e−5 |

The largest PNNL runoff difference, 2.954 mm, occurred at cell 4,983,943 on March 31 in all three 512-core runs. The MPI tile maximum was 0.1932 mm. These limits reflect local variation within PNNL. The result establishes agreement at the selected snapshots, with separate three-hour checks for discharge and water balance. See [per-field errors and cell IDs](comparison/fields.csv) and [the comparison record](comparison/comparison.json).

## Compute use

The project used **335.013 CPU node-hours** on Perlmutter. This includes 246.155 for the 69 accepted annual runs, 70.141 for the six interrupted reference runs, 16.837 for 80 other completed jobs and 1.881 for eight other unsuccessful or cancelled jobs. Components are rounded individually. All 163 submissions have terminal accounting records. Remaining headroom under the 500 node-hour ceiling was 164.987 hours.

The lossless snapshot archive is 354,908,528 bytes with SHA-256 `6b2f0d559cb5fb75410d5f4320538b95322ae5798fd52f6324d521f0ca618477`. The 276 run and date combinations cover 35,304 rank files.

## Reproduce the analysis

Run the commands below from this directory in Bash with Python 3.11+, NumPy and Matplotlib. [Measurements](measured.csv) retain the input, executable, job script and output hashes, separate clocks, stage means and extrema. The [scaling input](runs.csv) contains the rows that passed the full checks. `reference` denotes PNNL at one rank, repeat 1. The other labels use `p` for PNNL strips, `b` for tiles or `s` for MPI strips, followed by the rank count and repeat, for example `b512r1`.

```bash
set -eu
out="$(mktemp -d)"
python ../scaling/scaling.py analyze runs.csv --unsupported ../scaling/unsupported-masked.csv > "$out/scaling.json"
python ../scaling/plot_scaling.py "$out/scaling.json" "$out/scaling.pdf"
python ../scaling/plot_stages.py measured.csv runs.csv "$out/stages.pdf"
python -c 'import sys, pathlib as p; sys.path.insert(0,"../scaling"); import verified as v; v.timings(p.Path("measured.csv")); v.snapshots(p.Path("calibration"),p.Path("comparison"))'
```

These commands replay the reported timings and field table checks. For a fresh scientific comparison, [rebuild the inputs](../README.md), [compile and run](../perlmutter/README.md) and preserve all rank and time series outputs. Follow the [validation procedure](../validation/README.md) with the common observations. Use the [field workflow](../fields/README.md) and [full verification](../scaling/verified.md) before deriving your own scaling input. The original time series, Slurm receipts and per-rank files are stored outside Git. [Snapshot manifest checksums](snapshots.csv) identify the original files for [archive recovery](../fields/archive.md). Use the resulting validation directory to redraw the USGS figure.

```bash
validation=/path/to/regenerated/validation  # must contain usgs/matched_daily.csv and usgs/scores.csv
python ../validation/hydrographs.py "$validation/usgs" "$out/hydrographs.pdf" \
  --run reference "PNNL, 1 core" --run b512r1 "MPI tiles, 512 cores"
```

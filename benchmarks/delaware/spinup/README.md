# Delaware wet-start sensitivity

Run with Python 3.11 or newer and NumPy. The base directory is the extracted, unchanged static package with `spinup.in`, `input/` and `state/`. No weather files or network access are required to generate states.

```sh
python -m unittest -v test_sensitivity
python sensitivity.py generate /case/static02 /case/sensitivity
python sensitivity.py compare /case/static02 /runs/ordinary/output /runs/wet/output \
  /reports/endpoints.json --initial /case/sensitivity/differences.json
```

Generation requires a new directory outside the base case. It copies all four initial files, verifies the base hashes and writes `state/` and `differences.json`. For the second model run, point the initial state directory to that new `state/`, use a separate output directory and keep the forcing, parameters, dates and rank layout identical. The comparison reads the saved states dated `04.01.2013.00.00.00` by default. Use `--stamp MM.DD.YYYY.HH.MM.SS` for another shared endpoint.

The wet state is a sensitivity scenario. Each of the four soil layers starts at field capacity plus 10% of the gap to porosity. Dry fresh snow with 20 mm water equivalent is added on non-water cells from 800 m upward where a synthetic 5 °C sea-level temperature and the deck's lapse rate imply freezing conditions. This is an assumed temperature profile. Snow surface temperature uses that profile, cold content uses the model's ice heat capacity, and the underlying soil surface is set to 0 °C. Channel storage is 5% of nominal rectangular bankfull volume by reach ID. Interception is unchanged.

The [state reader](../../../DHSVM/sourcecode/InitModelState.c) resets saturated flow and detention. The [state writer](../../../DHSVM/sourcecode/StoreModelState.c) saves soil water, surface excess, interception and snow water equivalent. [Channel storage](../../../DHSVM/sourcecode/ChannelState.c) is saved separately. The report compares these saved water stores, accounting for channel cuts and vegetation-specific root thicknesses. It excludes empty canopy layers and avoids counting liquid snow water twice. It cannot recover the unsaved terms or establish full water balance.

Positive differences mean more water in the wet run. `abs_delta_m3` sums absolute changes over cells, soil layers, canopy stores and reaches before cancellation. `fraction_of_initial_abs_delta` divides endpoint separation by the initial separation and is undefined for an initially identical component. Review both component and basin differences before judging whether the spin-up is long enough.

## Initial-state sensitivity

In the first uninterrupted PNNL sensitivity pair at 512 ranks, the wetter start still held 1.48684 mm more water on land and 0.01972 mm more in channels at the end of March 2013. Snow storage matched to the reported precision. The first study interval at Trenton was 106.0975 m³/s in the nominal run and 106.2603 m³/s in the wetter run. These differences reflect initialization. Both runs use the same executable and layout.

The [storage series](../pilots/tables/storage-sensitivity.csv) shows 0.878 mm extra water still present after the study year. Across all nine [annual discharge comparisons](../pilots/tables/start-sensitivity.csv), the wetter start increased volume by 0.0175% to 0.3600%. All nine exceeded the 0.01% threshold used here to screen for sensitivity. Seven also exceeded 0.1% of the nominal peak at one or more time steps. Both runs closed the annual water budget within 0.0002% of precipitation. The sensitivity test intentionally changes starting conditions. It does not assess implementation error.

Recheck these tables with [reproduce.py](reproduce.py) and draw the figure with [plot.py](plot.py). Both input directories must contain the complete two-year outputs.

```sh
python reproduce.py /data/ordinary/output /data/wet/output
python plot.py /data/figures/spin-up-sensitivity
```

## Longer initialization

Use [lead_in.py](../weather/lead_in.py) to build a separate two-year sequence on the original 885 stations. The first argument is a new cache outside Git, the second holds the frozen `static02.tgz` and `weather01.tgz`, and the third is a new working directory. Use the [pinned Python environment](../weather/requirements.txt). On Windows the first invocation can retrieve the NCEI files with `--fetch`. The verification pass reads them locally.

```sh
python ../weather/lead_in.py "$cache" "$packages" "$seed" --fetch
python ../weather/lead_in.py "$cache" "$packages" "$seed" --verify-only
```

The 29 NCEI months start in December 2009 to cover a one-day pad and 90 days of history. The generated sequence runs April 1, 2010 through March 31, 2012, with all eight intervals on February 29, 2012. It has 5,848 steps per station. The script checks the original station catalog, grid, elevations, dates, daily precipitation, wind and join to April 2012. The maximum daily precipitation reconstruction error was 0.0000074 mm. Verify the [separate inventory](../manifests/seed01.sha256) with SHA-256 `4428f68ed099aebe62bc7325840a27221f4126912eae946db2cfd933bb7c93b8`. Keep this package separate from the [frozen case](../manifests/all.sha256).

Extract `seed01.tgz` beside `seed01.sha256` on scratch. Verify the inventory and compare the traversal order of `seedmet` and the original `gridmet`. The [seed job](../perlmutter/seed.sbatch.in) uses the same PNNL binary and MPI stack as the reference. Supply the relative package directory as `@SEED@` and the digest of `seed01.sha256` as `@SEED_HASH@`. Use `@MODE@` to label the nominal and wet initializations. Give each one the corresponding `@STATE@` and `@STATE_HASH@`. The script creates date-specific local links for the assumed initial conditions. It leaves the source files intact.

The output states dated April 1, 2012 are possible starting conditions for the ordinary continuous experiment. They are initialized using an additional two years of weather. Reading this state starts a new simulation and resets fields absent from the state file. Keep an uninterrupted year between this initialization and the first benchmark interval. Check the sensitivity pair on the complete evaluation year before selecting a common starting state. Archive `states.sha256` from the selected run and pass it to `measure.py --seed-inventory` when auditing the formal receipts.

## Choice for the annual benchmark

Use the **nominal April 1, 2012 state** produced by 5,848 PNNL steps from April 2010 on 512 ranks. All layouts then advance 2,920 spin-up steps followed by 2,920 evaluation steps without interruption. The initial state is shared. The assigned rectangles and the order of floating-point additions can differ.

The [extended storage series](../pilots/tables/extended/storage-sensitivity.csv) shows that after three years of spin-up the wetter case retained 0.595 mm more water, including 0.00030 mm in the channels. The separation fell to 0.499 mm at the end of the study year. [Cell-level checks](../pilots/tables/extended/fields.csv) still found local differences. At the last step, the largest difference in top-layer moisture was 0.381 m³/m³ and the basin-wide RMSE was 0.00463 m³/m³. Snow water equivalent matched on that date. The discharge check establishes reduced sensitivity at the gauges. Both simulations retain sensitivity to initialization at some cells.

| Sensitivity of the study year to starting water | One year of spin-up | Three years of spin-up |
| --- | ---: | ---: |
| Maximum absolute difference in gauge volume | 0.3600% | 0.00401% |
| Gauges above 0.01% | 9 of 9 | 0 of 9 |
| Maximum three-hour difference as a fraction of annual peak | 2.2902% | 0.01771% |
| Gauges above 0.1% | 7 of 9 | 0 of 9 |

The [extended gauge comparison](../pilots/tables/extended/start-sensitivity.csv) and [budgets](../pilots/tables/extended/budgets.csv) pass the discharge and water screens. Both absolute combined residuals are below 0.000188% of precipitation. The [validation receipt](../pilots/tables/extended/validation.json) identifies the two PNNL outputs. The [USGS scores](../pilots/tables/extended/scores.csv) still show overprediction at all nine sites. For example, mean discharge at Trenton in the nominal case was 372.8 m³/s compared with 293.4 m³/s observed. These are initialization tests on the reconstructed case.

The archived [nominal](../pilots/tables/extended/nominal.sha256) and [wet](../pilots/tables/extended/wet.sha256) inventories have the original `output/` prefixes. For the nominal files, replacing that prefix with `state/` gives SHA-256 `e136ba9d21b852161a05720e2fda321c89a945ef857a34681c77c964f599f215` for the four-line LF inventory. Preserve those bytes to reproduce the exact input fingerprint. Fresh PNNL lead-in runs may differ in the last digits because distributed additions can occur in a different order. If regenerating states, verify the sensitivity pair, record new hashes and share the same regenerated files across all runs.

Recreate both tables with [reproduce.py](reproduce.py) and the figure with [plot_extension.py](plot_extension.py). The figure defaults to both published table directories.

```sh
python reproduce.py /data/extended/ordinary/output /data/extended/wet/output --output /data/extended/tables
python plot_extension.py /data/figures/spin-up-extension --extended /data/extended/tables
```

## Restart diagnostic

**Avoid an April 1 restart for the annual benchmark.** In the 512-core nominal PNNL test, the March 31 checkpoint and the last uninterrupted step differed by only 0.002 m³ of land storage. The [inferred land storage jump](../pilots/tables/restart-boundary.json) on reloading was +873,715.42 m³ (0.02620 mm). Resetting signed saturated flow and zero detention explains that jump to within 0.000001 m³. The channel store lost another 43.20 m³ on reading the state. Identical precipitation and higher annual outlet flow by 827,416 m³ are evident in the [term comparisons](../pilots/tables/restart-terms.csv).

Both runs closed the annual water budget within 0.0002% of precipitation. All nine [annual volume differences](../pilots/tables/restart-gauges.csv) were below 0.01%. Two three-hour flows exceeded 0.1% of the uninterrupted annual peak on April 1. South Branch Pennsauken reached 0.3314% at 12 and Cooper reached 0.1953% at 18, both in fixed UTC−05. These are differences between two PNNL runs. Preserve continuous integration across the study boundary for both implementations.

The [distributed field comparison](../pilots/tables/restart-fields.csv) found a maximum absolute difference in top-layer volumetric water content of 0.00000632 immediately before the restart and 0.381 after the first step. The first-step RMSE over 4,116,905 cells was 0.00241. The maximum occurred at active cell 6090033, a sand cell in woody wetlands on reach 4625. At all five dates after reloading, the largest top-layer discrepancies occurred at stream cells. Four were sand in woody or emergent wetlands. To check the locations, use zero-based `row, col = divmod(max_cell, 1931)` with `soilclass.bin`, `veg.bin` and the first two columns (col, row) of `stream.map.dat`. These extrema describe the restart test alone.

Advance PNNL twice from the same April 2012 state. Run through March 2014 without stopping in the first job. In the second, save a checkpoint after March 31, 2013 at 21 and reload it before the next interval. Retain the separate output directories below. Use the same processor count and station order. The diagnostic dates are March 31, 2013 at 21, April 1 at 00 and the four [formal snapshots](../perlmutter/README.md).

```bash
python continuity.py "$continuous/Budget.csv" "$restart/Budget.csv" "$reports/water" \
  --spinup "$spin/Budget.csv" --check-outputs
python restart_fields.py "$case/input/mask.bin" "$continuous" "$reports/fields.csv" \
  --spin "$spin" --restart "$restart" --wet "$wet"
```

[continuity.py](continuity.py) infers the storage immediately after reloading from the first end-of-step storage minus the reported change. It compares that inference with the checkpoint-producing run, so independent parallel summation differences before the restart are separated from the jump. [restart_fields.py](restart_fields.py) checks every active cell on each date. The optional wet run must be continuous. These tests measure sensitivity to initialization and never enter the numerical tolerance calibration.

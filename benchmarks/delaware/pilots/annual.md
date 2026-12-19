# Delaware 512-core PNNL diagnostic

**The reconstructed case closes its annual water balance and overpredicts discharge.** This uninterrupted run checks the configuration, numerical diagnostics and multi-node execution. It contributes zero repeats to the formal timing matrix. The reference for comparisons between implementations must still come from the validated one-core run.

## Scope

* [PNNL parallel 29da294](https://github.com/pnnl/DHSVM-PNNL/tree/29da29452ab516bb10eb72a5b7bc7a845c4bcd08) with `--variant reference --audit --profile` and the STRIPED layout on four Perlmutter CPU nodes. One MPI rank per core. The executable SHA-256 was `6bf857bb65b501b786d010cf5e1a41e65409e152792750c68804406b1fab953a`.
* [Reconstructed inputs](../manifests/all.sha256) and nominal initial state from April 1, 2012. The simulation continued across the study boundary without a restart. The last 2,920 three-hour steps cover April 1, 2013 through March 31, 2014. Times in the deck use fixed UTC−05.
* All 4,116,905 active cells used the same ordered catalog of 885 stations. The run had 9,141,608 nonzero interpolation weights and zero cells with missing or out-of-tolerance weights. Six distributed snapshots each covered the entire active domain. See [field ranges and digests](tables/pnnl512-ranges.csv).

## Water balance

The [validation report](tables/pnnl512-validation.json) checks all 378 terminal reaches each step. The [annual totals](tables/pnnl512-budgets.csv) use double precision for diagnostics. Over 33,346.9305 km², the model received 1,283.36 mm precipitation. Evapotranspiration and combined snow and canopy vapor losses were 392.99 and 31.74 mm. Land storage increased 80.91 mm and channel storage increased 24.86 mm. Terminal discharge was 752.87 mm.

The residual (change in storage plus outputs less inputs) was **+0.00233 mm**, or **+0.000181%** of precipitation. This meets the 0.1% absolute balance criterion. The largest absolute step error was 124.85 m³ (0.00000374 mm) and absolute cumulative drift peaked at 0.00256 mm. The difference between land-to-channel and channel inflow totals had magnitude 2.67 m³. The signed change from the one-core reference remains to be tested.

## Daily flows

Each [station](../manifests/station_crosswalk.csv) had 365 aligned daily means. All 52,560 original three-hour gauge values including spin-up matched the unrounded diagnostics after rounding to five significant digits. Volumes were integrated to Eastern civil midnights, retaining USGS estimates. [Comparison metadata](tables/pnnl512-comparison.json) identifies the observation and simulation inputs. Bias below is relative to observed mean discharge. Scores use unshifted dates.

| USGS | River | Bias (%) | RMSE (m³/s) | Pearson r | KGE (2009) |
| --- | --- | ---: | ---: | ---: | ---: |
| 01463500 | Delaware | +27.0 | 345.45 | 0.562 | 0.007 |
| 01474500 | Schuylkill | +35.2 | 115.55 | 0.450 | 0.014 |
| 01465798 | Poquessing | +67.7 | 2.16 | 0.744 | 0.068 |
| 01467048 | Pennypack | +29.9 | 4.91 | 0.735 | 0.153 |
| 01467081 | S. Branch Pennsauken | +8.4 | 0.73 | 0.785 | 0.653 |
| 01467087 | Frankford | +78.8 | 3.36 | 0.696 | −0.090 |
| 01467150 | Cooper | +39.0 | 1.12 | 0.781 | 0.536 |
| 01477000 | Chester | +23.0 | 5.81 | 0.703 | −0.025 |
| 01481500 | Brandywine | +39.0 | 33.70 | 0.627 | −0.770 |

The [full scores](tables/pnnl512-scores.csv) include means and Nash–Sutcliffe efficiency. The [routing analysis](routing.md) explores why peak timing differs more on the larger rivers. Differences from observations already occur in the upstream hydrology. This is an uncalibrated reconstruction. Preserve the parameter set when comparing parallel implementations.

## Timing and reproducibility

Launch through exit took 1,003.750 s. Initialization took 16.721 s, spin-up 470.456 s and the study loop **470.366 s**. The study clock excluded 12.718 s of instrumentation on the rank with the largest diagnostic cost. The launcher also includes process startup, output, spin-up diagnostics and teardown. The slowest rank within each stage took 5.515 s in step initialization, 113.416 s in vertical physics, 40.166 s in subsurface routing, 110.505 s in channel routing, 200.889 s in surface routing and 13.473 s in output. The slowest rank may differ by stage.

Use the [run guide](../perlmutter/README.md) with `continuous`, repeat 0 and snapshot dates `2013033121,2013040100,2013060721,2013100621,2014021321,2014033121`. Run the [validation script](../validation/validate.py) with `--baseline-only --require-outlets --observations` followed by the gauge directory. Pass the resulting `report/usgs` directory to [hydrographs.py](../validation/hydrographs.py) with `--run reference "PNNL, 512 cores"`.

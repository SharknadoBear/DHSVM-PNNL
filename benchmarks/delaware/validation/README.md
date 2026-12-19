# Delaware numerical and water-balance validation

Use matched diagnostic runs of the PNNL reference and every candidate layout. Supply each run's [Budget.csv diagnostic](../../../DHSVM/parallel/diagnostics/budget.h) and place its `Outlets.csv` and `Streamflow.Only` beside it. The annual outputs should all start from the same spin-up state and use the identical mask, forcings, parameters and reach network. These checks use the diagnostic volumes printed at 17 significant digits. When present, the stock `Streamflow.Only` file is independently checked for complete time alignment and equality at its five significant digits, including the first interval. The annual balance uses individual terminal reaches to avoid the duplicated first-step totals in the stock channel writer.

Run from this directory using Python 3.11 or newer. Keep outputs outside the repository. For USGS scoring, install the Python package `tzdata` if the system lacks IANA time zone data.

```sh
python -m unittest -v test_validate
python validate.py /data/pnnl/Budget.csv /data/checks \
  --run tile16 /data/tile16/Budget.csv \
  --run tile32 /data/tile32/Budget.csv \
  --require-outlets \
  --observations /data/gauges --spinup /data/spinup/Budget.csv
```

Omit both `--observations` and `--spinup` for a numerical comparison alone. Every `--run` names one distinct layout. Choose a new report directory. A missing or malformed input stops validation. A complete numerical pass returns exit status 0. A failed threshold returns 1 and records the failing cases and gauges in `validation.json`. The JSON also contains SHA-256 input hashes. `budgets.csv` and `discharge.csv` contain the underlying comparisons. USGS skill scores remain separate from the numerical acceptance decision.

## Input and time conventions

The validator accepts either a 2,920-step evaluation run or a continuous 5,840-step run beginning 2012-04-01T00:00:00. Steps are consecutive from 1 in the file with no initial-state or extra end row. The comparison always uses 2,920 interval starts in fixed UTC−05, from 2013-04-01T00:00:00 through 2014-03-31T21:00:00. This corresponds to steps 2,921 through 5,840 in continuous files. Every interval lasts 10,800 s. The 4,116,905 active 90 m cells occupy 33,346,930,500 m². Budget fluxes and saved reach flows are volumes in m³ per interval. Storage is the end-of-step volume in m³. The first storage change is supplied by the model from its initial state. Subsequent changes are cross-checked against consecutive storage records.

All nine columns named `USGS_<site_no>` must be present. Use `--mapping reach_map.csv` with columns `site_no,record_name` if labels differ. Column order can differ across runs. The station list comes from [the gauge request](../gauges/request.json). When `Outlets.csv` is present, the validator checks every timestamp and step, verifies the set of 378 terminal reach IDs across files and checks that their volumes sum to `outlet_m3`. The option `--require-outlets` makes this file mandatory in every evaluated run.

## Discharge agreement

Let `v_t` and `r_t` be the candidate and reference interval volumes at one gauge. Both checks must pass for every gauge and layout.

* Absolute annual volume difference must satisfy `abs(sum(v) - sum(r)) <= 0.0001 * sum(r)` (0.01%).
* The maximum error over all simultaneous steps must satisfy `max(abs(v_t - r_t)) <= 0.001 * max(r)` (0.1% of the full-year reference peak).

A zero reference volume requires an exact match. The common interval length cancels in the ratios. The report divides volumes by 10,800 s for discharge in m³/s and includes the largest synchronous error time, peak magnitude difference and first-peak time shift. Equal peak magnitudes alone cannot hide a shifted hydrograph.

## Conservation

Precipitation `P` and the signed snow and canopy vapor terms `Vs` and `Vc` enter the land balance. Evapotranspiration `ET` leaves it. `T` is land transfer to channels, `L` is lateral input to the replicated network counted once, and `O` is total flow at terminal outlets. Interior gauge flows do not add basin losses. Land storage includes soil water, the signed saturated-flow carryover, surface excess, detention, interception and snow water equivalent. Storage changes use end minus start.

```text
R_land     = ΔS_land + ET + T − P − Vs − Vc
R_channel  = ΔS_channel + O − L
R_transfer = L − T
R_combined = ΔS_land + ΔS_channel + ET + O − P − Vs − Vc
```

The validator recomputes these identities at every interval, allowing 10⁻⁷ m³ plus 10⁻¹² times the largest contributing magnitude for floating-point cancellation. The three component residuals are diagnostic. Only the combined annual residual determines the water-balance outcome. Define `R = sum(R_combined)` and `P_year = sum(P)`. Precipitation must be positive over the year.

* Each run, including the reference, must satisfy `abs(R) <= 0.001 * P_year_reference` (0.1%). All reported balance percentages use that same reference precipitation. The report includes the largest absolute step residual and the greatest absolute running sum since the start of the study year in m³ and mm.
* Every candidate must satisfy `abs(R - R_reference) <= 0.0001 * P_year_reference` (0.01%). Subtract the signed residuals before taking the absolute value.

## USGS comparison

The optional observation step uses the [daily gauge workflow](../gauges/README.md). For a restart, supply `--spinup` with a common spin-up file whose last interval starts at 2013-03-31T21:00:00 EST. Continuous files use their own final spin-up interval, so omit `--spinup` if all inputs are continuous. That interval supplies the first hour of April 1 in Eastern daylight time. The script converts high-precision gauge volumes into `<run>.Streamflow.Only` files retained in the report, then apportions overlapping steps to actual 23-, 24- or 25-hour civil days. These dates are distinct from the fixed-clock annual budget window. All layouts share the same eligible observed days at each site. Find scores and pairs under `usgs/`. Verify reach locations and contributing areas before interpreting those scores.

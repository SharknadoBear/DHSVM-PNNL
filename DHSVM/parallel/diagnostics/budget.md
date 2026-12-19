# Delaware water budget audit

Use the same `--audit` option of `DHSVM/parallel/prepare.py` for the pinned PNNL and tiled builds. A separate pass over owned active cells reads ChannelInt before Aggregate clears that field. The initial pass establishes storage before the first Aggregate. Each timestep records the post-routing state and any requested snapshots before the model's output phase. The extra final ExecDump generates no audit row.

## Timing

`--clock`, `--profile` and `--audit` all enable the same wall clock. Each rank flushes pending output and synchronizes before the first step and again when a continuous spin-up reaches 2013-04-01 00:00. The second start resets the step count, excluded duration and optional phase totals while preserving hydrological state.

With `--audit`, the weight check and initial budget occur during startup. Each timestep synchronizes after routing so time waiting for the last model rank remains counted. The clock then excludes the budget scan, reduction, stream accounting, diagnostic I/O and snapshots through a closing barrier. The six `--profile` phases also exclude these calculations. Auditing can still perturb cache behavior and synchronization. Compare matched clock-only pilots to quantify that effect.

The measurement includes ordinary in-loop model output and a final `fflush(NULL)` on each rank. It ends before the extra ExecDump, FinalMassBalance and teardown. The root's `DHSVM_WALL` line reports `steps`, `spin`, `seconds` and `excluded`. Use `seconds` directly. It is the maximum of each rank's elapsed time minus that rank's excluded time. The other durations are independent maxima for net spin-up and excluded audit time in the measured window. They can come from different ranks.

## Files and units

Only the root process writes the two CSV files in the model output directory. Both use the model's fixed local standard time at the start of the interval and a one-based step counter starting with the first modeled interval. A continuous two-year run includes the spinup rows. Select the comparison year by timestamp, preserving the first comparison step's storage changes.

* **Budget.csv** contains basin area in square metres, timestep length in seconds, water fluxes as volumes in cubic metres per interval, and storages as cubic metres at the end of each interval. Columns following combined_residual_m3 are the recorded reach names from the network, in network order. The Delaware case has nine USGS records. Divide each recorded volume by dt_s to obtain discharge in m³/s.
* **Outlets.csv** contains timestamp, step and the volume from every terminal segment. Each reach column is named `reach_<segment_id>`. Sum these columns to check outlet_m3. A terminal reach can also be a gauge. The nine gauge series must never be added to this sum.

The cell terms use double-precision products and sums and a single GA_Dgop reduction. The source fields retain the model's native float precision. The audit prints 17 significant digits so its double values can be recovered. The stream network is replicated, so only the root's copy contributes. Reading the actual segments avoids the upstream first-step duplication in the Stream.Flow Totals row.

## Conservation equations

All signs follow storage gain plus losses minus inputs. Vapor mass flux is signed positive into the snow or canopy.

* Land storage combines soil water, signed saturated flow carried to the next step, surface excess, detention, intercepted liquid and snow, and snow water equivalent. Soil storage includes every root layer and the deeper soil layer with the channel-cut adjustment. Melt, runoff, canopy drip and pack liquid are already represented and must not be added again.
* Land residual equals change in land storage plus land-to-channel volume and ET, less precipitation and both vapor terms.
* Channel residual equals change in network storage plus all terminal outflow, less lateral inflow. It excludes all internal routed transfers.
* Transfer residual equals lateral inflow less the independently accumulated land-to-channel volume. This term detects differences during distribution to reaches and reduction across ranks.
* Combined residual equals the change in land and channel storage plus ET and terminal outflow, less precipitation and both vapor terms. It should equal the sum of the three signed residuals within floating-point roundoff.

Divide a volume by area_m2 and multiply by 1,000 for equivalent millimetres. For the annual closure fraction, sum signed combined residuals over the comparison year and divide the absolute value by total precipitation volume. Retain the per-step errors to identify cancellation and drift.

This diagnostic is scoped to a stream network without a road network, glacier mass additions, coupled external water inputs or withdrawals. It rejects missing streams and configured roads. It assumes stable network order and a single simulation per process. Use the station and outlet crosswalks to check the expected columns. The diagnostic preserves the model state and cannot recover precision lost in a float update, correct an incomplete restart or resolve physical model errors.

## Regression check

Set `DHSVM_REFERENCE` to the pinned PNNL parallel git checkout and `CC` to a C compiler. Run `python -m unittest -v test_budget test_wall` in this directory. Optionally set `DHSVM_ARCHIVE` to the same pinned git archive used by prepare.py.

The budget test compiles unmodified upstream Aggregate.c with a simulated two-rank sum. It checks masking, deep soil, signed flow, canopy and detention, initial channel storage, multiple outlets, an internal gauge, resets and an unmatched transfer. The timing tests exercise spin-up, exclusion, flushing and a slower non-root rank using a simulated MPI clock. They also prepare and compile the main and aggregation units for both variants with clock-only and audited profile options. These checks use MPI and GA stubs. Distributed execution requires a separate cluster test.

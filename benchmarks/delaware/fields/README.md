# Cell-by-cell DHSVM snapshot comparison

The [snapshot archive guide](archive.md) describes how to preserve the original rank files and verify their SHA-256 hashes after reconstruction.

Use Python 3.11 or newer with NumPy. Run the commands from this directory. Write results outside the repository. Use the same initial state, mask, forcing, timestep and diagnostic dates in the reference, PNNL repeats and each candidate.

## 1. Estimate tolerances before evaluating candidates

Select diagnostic dates, including times with snow, rainfall and subsequent drainage. Give every diagnostic run the same comma-separated `DHSVM_SNAPSHOTS` environment value. The following dates illustrate the command syntax.

```sh
export DHSVM_SNAPSHOTS=2013040100,2013071512,2014021500
python -m unittest -v test_fields
python fields.py calibrate /case/input/mask.bin /runs/pnnl1/output /reports/calibration \
  --repeat pnnl2 /runs/pnnl2/output --repeat pnnl3 /runs/pnnl3/output \
  --expect "$DHSVM_SNAPSHOTS"
```

Use repeat runs of the original PNNL executable. Include the PNNL rank layouts whose precision spread should inform the limits. The baseline and repeat directories must be distinct. Candidate outputs play no role in this step. Inspect the proposed `limits.json` and per-repeat `fields.csv`, especially fields with a large spread. Investigate unexpected differences. Freeze the reviewed JSON before comparing candidates. A calibration run supplies a proposal, never a candidate pass.

For each field and snapshot define `S = sqrt(mean(reference²))` across every active cell. Compute the following maxima over the indicated cells, dates and PNNL repeats. Empty groups have zero spread.

* `A` is the largest absolute difference where `abs(reference) <= S`. This includes zero-valued cells.
* `R` is the largest absolute difference divided by `abs(reference)` where `abs(reference) > S`.
* `Smax` is the largest snapshot RMS for this field.

The proposed limits use the following explicit engineering choices. The default spread multiplier `k` is 2 and the precision multiplier `m` is 8. Both can be changed in calibration with `--safety` and `--precision-multiplier`. Here `eps` is float32 spacing at 1 and `tiny` is the smallest positive float32 subnormal.

```text
atol = max(k × A, m × max(tiny, eps × Smax))
rtol = max(k × R, m × eps)
```

The split limits the influence of tiny denominators on relative tolerance. An always-zero field with identical repeats has only a subnormal absolute floor. Review that choice before freezing the file. These limits describe numerical repeatability and do not establish physical accuracy.

## 2. Compare the candidate layouts

```sh
python fields.py compare /case/input/mask.bin /runs/pnnl1/output /reports/candidates \
  --limits /reports/calibration/limits.json --expect "$DHSVM_SNAPSHOTS" \
  --run tile16 /runs/tile16/output --run tile32 /runs/tile32/output
```

For every active cell, timestamp and field the inclusive test is

```text
abs(candidate − reference) <= atol + rtol × abs(reference)
```

Each absolute tolerance uses that field's native units. Relative tolerances are fractions. A manual JSON file may specify a `limits` object keyed by all ten field names with nonnegative finite `atol` and `rtol` entries. Generated JSON also pins the mask hash, shape, dates and hashes of canonical reference values. Preserve this metadata when reviewing limits. The report records the supplied JSON's SHA-256 hash.

A valid comparison exits with status 0 if every value passes and 1 for any violation. Inspect `comparison.json` for total failed field samples. `fields.csv` reports counts, RMSE, maximum absolute errors and affected cell IDs, plus a first violation and its local threshold for any failing field. Structural input failures stop validation without issuing a pass.

## Binary conventions and coverage

The [diagnostic writer](../../../DHSVM/parallel/diagnostics/fields.h) creates one `fields-YYYYMMDDHH-r000000.bin` file per rank per date. Ranks are zero-based and six digits wide. Each headerless little-endian record has exactly 44 bytes. A uint32 global cell ID precedes ten float32 values in the order below.

```text
moist0 moist1 moist2 moist3 swe runoff iexcess satflow detention canopy
```

The four moisture entries cover three root layers and the lower soil layer. Canopy water is intercepted rain plus snow over all vegetation layers. Global ID is `y * NX + x`, with zero-based rows from north to south and columns from west to east. Use the final rectangular uint8 `mask.bin` with 0 for inactive and 1 for active. The default 4,681 by 1,931 shape can be overridden with `--shape ROWS COLS` for fixtures.

The program requires all active IDs exactly once per timestamp, regardless of rank count or record order. It rejects missing, duplicate, inactive or out-of-range cells, nonfinite fields, partial records, gaps in rank numbering and differing date sets. Pass `--expect` to catch a date omitted from every run. Without it the reference defines the dates. Candidate records stream in chunks against one reference snapshot, so memory usage does not grow with the number of layouts.

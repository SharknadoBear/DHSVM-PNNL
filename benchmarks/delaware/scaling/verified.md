# From annual measurements to scaling

Use Python 3.11+ with NumPy. Run these commands in `benchmarks/delaware/scaling`. Keep the original evidence outside the repository.

1. Combine all 69 formal [measure.py](../perlmutter/measure.py) rows into `measured.csv` with a single header. Use `--script` and `--require-outputs` for each run. The three PNNL MASKED configurations are excluded by [the published inventory](unsupported-masked.csv).
2. Use PNNL STRIPED at one rank, repeat 1 as `reference`. Label the remaining runs `p{ranks}r{repeat}` for PNNL STRIPED, `b{ranks}r{repeat}` for MPI BALANCED and `s{ranks}r{repeat}` for MPI STRIPED. For example, `b256r2` is the second balanced 256-rank run.
3. Keep the entire [validation directory](../validation/README.md) from one comparison with observations, including the 69 generated high-precision streams and USGS scores. [Calibrate](../fields/README.md) against all 29 other PNNL runs. Freeze that directory before comparing all 68 nonreference runs together. Both field reports must cover the four dates from [render.py](../perlmutter/render.py).

```sh
python verified.py measured.csv validation calibration comparison > runs.csv &&
python scaling.py analyze runs.csv --unsupported unsupported-masked.csv > scaling.json
```

The first command verifies the reports before emitting any row. It uses each executable SHA-256 as the revision. Field checks cover ten quantities on four dates per comparison run. The reference is identified by its four canonical field hashes. The USGS check requires 365 paired days and finite scores at all nine sites. It imposes no model-skill threshold. Keep the original observation manifest and rank snapshots for independent review.

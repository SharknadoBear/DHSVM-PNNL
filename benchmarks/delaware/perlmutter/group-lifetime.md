# MPI group lifetime in the PNNL reference

The [pinned Global Arrays MPI-3 RMA backend](https://github.com/GlobalArrays/ga/blob/be84c79b45ccc266bf2aa08b05bce701252fd42e/comex/src-mpi3/comex.c#L160-L176) obtains a window group in `get_local_rank_from_win`, uses it to translate one rank and returns without releasing it. The [MPICH interface](https://www.mpich.org/static/docs/v3.3/www3/MPI_Win_get_group.html) requires the caller to release that group with `MPI_Group_free`. An equal handle value from a previous call can represent a separate reference.

[PNNL surface routing](https://github.com/pnnl/DHSVM-PNNL/blob/29da29452ab516bb10eb72a5b7bc7a845c4bcd08/DHSVM/sourcecode/RouteSurface.c#L92-L132) accumulates one value for every non-stream cell with an impervious fraction, even when that transfer is zero. The call path includes `GA_Acc_one_global`, `NGA_Acc`, `comex_acc`, `get_local_rank_from_win` and `PMPI_Win_get_group`. All three two-rank runs stopped on rank 1 in this path. The last complete budget record in each was step 3,480. Cray MPICH 8.1.33 reported a negative group reference count in `comm_group.c`.

## Check exposure before launching

From this directory, run `python ../layouts/group_pressure.py /case/input` or supply the static input archive. The [counter](../layouts/group_pressure.py) verifies three files from the frozen inventory and reproduces the PNNL strips. Vegetation classes 2–5 have positive impervious fractions in this deck. Channel cells are excluded. Estimated steps divide 2³¹ by the maximum drain count per rank. Other MPI activity can shift the failure point.

| Ranks | Busiest rank | Drains per step there | Calls over 5,840 steps there | Estimated steps to 2³¹ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 792,702 | 4,629,379,680 | 2,709.1 |
| 2 | 1 | 617,034 | 3,603,478,560 | 3,480.3 |
| 4 | 2 | 336,011 | 1,962,304,240 | 6,391.1 |

All three one-rank jobs stopped after step 2,709 with the same stack and assertion. The six interrupted jobs consumed 70.14 CPU node-hours in total. Their partial timings are excluded. All 24 reference jobs at four or more ranks completed with the original runtime.

The MPI implementation sends drain contributions to the receiving ranks using a reusable schedule. It avoids this per-cell GA operation. Both builds still use GA for other work.

## Reproduce the runtime correction

We retained the original PNNL executable and isolated the group release with the MPI profiling interface. [group_lifetime.c](group_lifetime.c) calls the original group lookup and rank translation, then releases the acquired reference exactly once. It counts acquisitions and releases separately in each process. It leaves the source group and unrelated translations alone. No water value, routing order, date or model input changes. The extra call and accounting occur inside model time.

1. Use only the single-threaded, fixed-address executable identified by the [check job](group-check.sbatch.in). The two call sites belong to the pinned COMEX routine. The job checks the executable and source hashes, verifies its call sites with GNU binutils and builds with GCC 14.3.0 and the same MPICH headers. A different executable requires a fresh review. For a new GA build, the direct source correction is to release the temporary group after translation in COMEX. Applying both corrections would release it twice.
2. Put the C file and the [Chiwawa archive](README.md#build-both-executables) in the submission directory. Replace `@BUILD@` with the paired build directory. Run the check on a CPU compute node. On one and two ranks, the 56-step runs with and without the correction gave **identical SHA-256 values** for the budget, outlet series, streamflow and every field file on both snapshot dates at each rank count. The corrected run acquired and released 429 groups on one rank. The two ranks reported 1,130 and 1,038 respectively.
3. For the affected PNNL continuous jobs only, copy the frozen launcher JSON and add `group_shim_path` (relative path to the checked shared object) and `group_shim_sha256` (its SHA-256). Render all three repeats at each affected rank count. The [renderer](render.py) limits the preload to the model processes. Each script checks the adapter digest. The measured adapter SHA-256 was `7c174f9d103ca9eca20b928449326b9a902a3bf5bee2e3b2ee8ff0430005b621`.
4. Retain the failed attempts and their resource costs. Keep the new script, JSON, original Slurm log and complete `run.log`. The [reader](measure.py) checks a positive, matched pair of counts for every rank. The [validation join](../scaling/verified.py) rejects an inconsistent correction within a triplet. All ordinary rows have an empty `group_shim_sha256`.

**Interpretation.** Only the one- and two-rank reference repeats use this correction. The high-core comparisons retain their original libraries and binaries. Efficiency comparisons depend on the corrected one-rank reference. Any additional cost there raises calculated PNNL efficiency and makes the improvement criterion harder to meet. An uncorrected one-core annual timing is unavailable.

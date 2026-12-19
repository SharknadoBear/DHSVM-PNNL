# Running Delaware on Perlmutter CPUs

Run the model and compilers on compute nodes. Put source archives, the [verified case](../README.md), scripts and outputs on scratch, with a durable copy of inputs, records and results elsewhere. Set the account at submission time. None of the preparation or analysis commands below submit jobs.

## Build both executables

Create these source packages using separate unmodified checkouts of [PNNL parallel](https://github.com/pnnl/DHSVM-PNNL/tree/29da29452ab516bb10eb72a5b7bc7a845c4bcd08), [Global Arrays](https://github.com/GlobalArrays/ga/tree/be84c79b45ccc266bf2aa08b05bce701252fd42e) and this repository. Preserve the Git archive's PAX commit header. Run from this repository's top level. The PNNL and GA archives require their own tree prefixes.

```bash
dest=/path/to/new/staging
mkdir -p "$dest"
git -C "$PNNL" archive --format=tar.gz --prefix=ref/ -o "$dest/pnnl-29da294.tgz" 29da29452ab516bb10eb72a5b7bc7a845c4bcd08
git -C "$GA" archive --format=tar.gz --prefix=ga/ -o "$dest/ga-be84c79.tgz" be84c79b45ccc266bf2aa08b05bce701252fd42e
tar -czf "$dest/overlay.tgz" -C DHSVM parallel/prepare.py parallel/src parallel/patches parallel/diagnostics parallel/tests
python benchmarks/delaware/perlmutter/chiwawa.py . "$dest/chiwawa-fixed.tgz"
sha256sum "$dest"/*.tgz
```

Run [build-reference.sbatch](build-reference.sbatch) from the directory holding the archives. It builds unmodified PNNL and GA 5.9.2 with MPI RMA under `build-<job>`. The [smoke test](smoke-reference.sbatch) accepts the reference executable path as argument 1. The Chiwawa fixture replaces the negative terminal marker with 0 because the upstream lexer accepts unsigned IDs. This correction applies only to the extracted fixture.

The [paired build](check-pair.sbatch.in) needs substitutions for `@VERSION@` (8.1.33), `@LIBRARY@` (the directory containing `ga-install`) and `@MPI@` (overlay archive basename without `.tgz`). It produces two independent trees in `tiles-<job>/{reference,mpi}`. The selected MPI build enables `--indexed-startup --active-cells --scatter-maps --land-loop --stream-cells --fuse-output`. Use only the first two switches for the initial pilot options. [trial.sbatch.in](trial.sbatch.in) tests the additional scatter and loop options individually and together. Preserve the module list, compiler flags, link command and digests in the build log. Use identical instrumentation with both codes.

**MPI compatibility.** On the tested GNU 14 CPU stack, Cray MPICH 9.1.0 and 9.0.1 failed in `MPI_Rput` in the first strided mask transfer on two nodes. The reference and tiled builds shared the failure. The selected environment uses Cray MPICH 8.1.33, disables optimized CXI memory regions and provider key caching, and enables MR match events. Without these settings, the 8.1.33 test reported an OFI registration conflict. The scripts unload Darshan at build and run time to avoid multiple MPI libraries. They pin the active MPI library directory and check dynamic linkage. Use the same environment for the reference, candidate and controls. Recheck these settings on other systems.

**Long runs with few ranks.** See [the Global Arrays group lifetime check](group-lifetime.md) before a continuous PNNL run at one or two ranks. The short pilots did not reach the MPI group reference limit. The high-core measurements use the original runtime.

## Screen and test

1. Run [check-transport.sbatch.in](check-transport.sbatch.in) with the paired build directory, case root, MPI version and extracted `parallel/tests/transport.c` path in `@BUILD@`, `@CASE@`, `@VERSION@` and `@DRIVER@`. This substitutes a test driver for the model's main program. Check all 16 transfer cases and the actual GA process grids on one, two and four nodes.
2. Run [profile.sbatch.in](profile.sbatch.in) at 128, 256 and 512 ranks with 1, 2 and 4 nodes respectively. Supply `@BUILD@`, `@RANKS@`, `@NODES@`, `@CASE@`, `@VERSION@`, `@TOOLS@` (directory with `collate_snapshots.py`) and `@SHA@` (SHA-256 of `all.sha256`). Each path is relative to the submission directory. The full case is read-only. These short tests cover 1–4 April 2012. The script times both MPI layouts and PNNL STRIPED. [Layout preflight](../layouts/README.md) explains the separate MASKED exclusions.
3. For a trial, pass the GA library folder and overlay archive basename in addition to the profile settings. Use standalone builds to distinguish raster scattering from the subsurface loop changes. Preserve both run orders. All tuning dates precede the study year.
4. [train.sbatch.in](train.sbatch.in) measures the vertical physics work on ordinary BALANCED partitions for April through June 2012. [cost.sbatch.in](cost.sbatch.in) uses `@TRAINER@` for [train.py](../layouts/train.py) and `@TRAINING@` for that training directory. It uses a separate pilot build with the clock reset on July 1, 2012 for a held-out comparison through October. It never changes the annual benchmark clock. Compare both orders of equal-cell tiles, cost-weighted tiles and strips.
5. [streams.sbatch.in](streams.sbatch.in) with `@TEST@=streams` tests cached stream cells against the unweighted binary from the cost trial. Set `@CONTROL@` to that trial's working directory, `@CONTROL_HASH@` to its executable digest, and `@LIMIT@` to a wall limit for the four pilot runs. Both binaries must have the same July clock reset. The final check requires byte-identical decks and three output files.
6. With `@TEST@=fuse`, use the previous cached binary as the control. This isolates moving evaporation, precipitation and snow sums into the vertical loop. The test also checks `Aggregated.Values`, `Mass.Balance`, `Mass.Final.Balance` and `Stream.Flow`. Use [stream_summary.py](stream_summary.py) separately for each experiment. Supply the pilot directories with their sibling logs and retain each run's manifest, deck, rank timings, checksums and the first control's budget.
7. To recheck the stream cache after fusion, keep `@TEST@=fuse`, remove only `--stream-cells` from the preparation command and use the fused, cached binary from step 6 as the control. The labels in [omit.csv](../pilots/tables/omit.csv) retain the launcher's names. Here `base` includes both options and `fused` includes only output fusion. The July clock reset in these build scripts applies exclusively to the development trials. Always rebuild the selected pair using [check-pair.sbatch.in](check-pair.sbatch.in) before annual timing.
8. With `@TEST@=geometry`, set `@CONTROL@` and `@CONTROL_HASH@` to the fused and cached July-clock build as in step 7. The launcher skips compilation and runs that binary at 512 ranks on strips, balanced tiles, balanced tiles and strips. Use [geometry_summary.py](geometry_summary.py) on the job directory with its sibling log. Retain the manifest, deck, results inventory, rank timings and budget from **every** run. The script compares the July–October gauges with the first strip run and verifies that the deck differs only in decomposition.

Steps 3–8 originally used the 8 MiB raster buffer from commit `021eca4`. For the [buffer comparison](../pilots/tables/block.csv), repeat step 6 using the cached, fused 8 MiB executable as control and 16 MiB packing in the test. The implementation now packs up to 16 MiB. The control must also use fusion.

Use [shadows.sbatch.in](shadows.sbatch.in) for the separate repeated-month experiment. Supply `@SEED@` as the directory holding `seedmet/` and `seed01.sha256` from the [weather lead-in](../weather/README.md), and `@SOURCE_HASH@` as the digest of the `@MPI@.tgz` overlay. Supply the rank count, node count, case directory, MPI version, GA library directory, tools directory and wall limit as for the other tests. The two builds differ only in `--cache-shadows`. The first 512-rank trial used the 8 MiB limit for both builds. The 256-rank trial and second 512-rank trial used 16 MiB. Compare each cached run to its control at the same count and packing limit.

The launcher repeats April 2010 through March 2012 four times. Both clocks start a fresh interval on April 1, 2011. The second year contains a leap day and 2,928 steps. Run [shadows_summary.py](shadows_summary.py) with the resulting job directories as arguments. Retain each sibling log, manifests, hash files, rank timings, decks and the first control budget. Keep these binaries separate from the study-year executables.

## Case identity and timings

Use the same physical `gridmet` directory for every run. Its directory iteration order influences interpolation ties. Preserve the ordered catalog and cell-weight signatures from the pilot. A copied directory may have another ordering even if all SHA-256 digests match. Reject a layout if the catalog, weights, active-cell count or observation periods differ. Verify that all 885 files can be opened on every rank.

[render.py](render.py) fills [annual.sbatch.in](annual.sbatch.in) and returns a JSON receipt with the requested node-seconds, input identity, executable digest and script digest. Create a private JSON file with these keys.

| Key | Contents |
|---|---|
| `case`, `state`, `tools` | Relative paths to the case, selected initial state and directory holding `collate_snapshots.py` |
| `sha` | SHA-256 of the [912-file inventory](../manifests/all.sha256) |
| `state_hash` | SHA-256 of the LF-terminated `sha256sum state/*State.*` output from a directory with the selected state linked as `state`, using `LC_ALL=C` |
| `reference` and `mpi` | Each holds `path`, the build directory containing `model/`, and `hash`, the SHA-256 of `model/DHSVM/sourcecode/DHSVM` |
| `catalog`, `wxor`, `wsum` | The 16-hex-digit values of `catalog`, `weights_xor` and `weights_sum` from the verified reference output |
| `mode` | `spin`, `wet`, `restart`, `continuous` or `year` |
| `version` | `8.1.33` for the tested matched pair |
| `snapshots` | Comma-separated timestamps in YYYYMMDDHH format |

Use repeat 0 for the reference diagnostics. The `spin` and `wet` cases write states for April 1, 2013. Compare the [saved stores](../spinup/README.md). Test the `restart` case from that nominal spin-up output against the uninterrupted `continuous` run. Diagnostic snapshots can include the study boundary. Only use `year` if restart continuity passes. Otherwise keep `continuous` including its earlier, identical start. For formal repeats use `2013060721,2013100621,2014021321,2014033121` from the [forcing-based selection](../fields/select_dates.py). These cover a wet spell, a dry spell, cold weather and the last step.

```bash
python render.py delaware.json reference STRIPED 128 1 01:05:00 run.sbatch > run.json
```

After the run completes, use the original render report, submitted script and output directory to verify the evidence. Keep the sibling Slurm log, for example `annual-123.log` for `annual-123/`.

```bash
python measure.py annual-123 run.json --script run.sbatch --require-outputs \
  --seed-inventory ../pilots/tables/extended/nominal.sha256 > timing.csv
```

[measure.py](measure.py) verifies executable, deck, state and meteorological signatures and checks the timing records. A timing row still needs numerical, conservation and field results before the matching scaling entry can be marked valid.

Retain `run.log` with the per-rank `DHSVM_BIND` records. They give the host, CPU affinity, hardware siblings of the first CPU and Slurm node and local indices. Verify that ranks on a node use distinct physical cores. Save `sacct` records with start and end times and node lists privately. After launch the job hashes each snapshot and records the digest of `snapshots.sha256` in the Slurm log. Keep this inventory with `results.sha256`. Run `sha256sum --check snapshots.sha256` inside each annual directory before calibration, comparison and archiving.

[delaware.json](delaware.json) records the selected hashes and example paths relative to a submission directory. Set the paths to your staging locations. With these binaries and the [selected state](../spinup/README.md#choice-for-the-annual-benchmark), all layouts share input hash `5997946a3ae614fe101e3194f5d9cd09c80c42c839b3205337f3afc68e4239d5`. If a local rebuild changes the executable hashes, verify the builds and update both the configuration and the evidence. Preserve the original [PNNL revision and solver settings](../../../DHSVM/parallel/README.md).

### Time limits

The [one- and eight-core pilots](../pilots/tables/short.csv) used the matching PNNL executable and an earlier MPI build. The [high-count pilots](../pilots/tables/release.csv) used the selected pair. Their 32-step clocks projected 221.51 CPU node-hours for the 69 jobs before contingency. The table gives the actual time limits in minutes **per repeat** for the planned allocations. It allows for less than ideal scaling, startup, output and variation between runs. A full charge at the limits would total 400.35 CPU node-hours, including three repetitions and the number of nodes used at each count. Separate builds and diagnostics are additional.

| Physical cores | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 | 256 | 512 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PNNL STRIPED | 2520 | 1680 | 900 | 480 | 270 | 150 | 90 | 65 | 45 | 35 |
| MPI BALANCED | 540 | 390 | 240 | 130 | 75 | 45 | 28 | 17 | 13 | 11 |
| MPI STRIPED | — | — | — | — | — | — | — | 17 | 13 | 11 |

For a new allocation, use [forecast.py](forecast.py) with a table of short runs under the same build and allocation conditions. Each column name is listed in the module header. Provide the measured excluded seconds so launcher and teardown costs are charged only once. To reproduce this estimate, combine the two pilot tables with a single header.

```bash
{ cat ../pilots/tables/short.csv; tail -n +2 ../pilots/tables/release.csv; } > pilots.csv
python forecast.py pilots.csv --steps 5840 --reserve-factor 1.25 > estimate.json
```

The estimate covers the 69 supported jobs. The reservation multiplier is a planning choice. Missing counts use ideal inverse scaling of step costs from the nearest lower count when available, holding startup constant. When only a higher count is available, initialization also scales with local work to account for the dense station sort. Launcher overhead is held fixed. Such projections remain provisional. Inspect all wall limits and add separate headroom for staging, rechecks and validation. Update the forecast after measuring the one-core reference. Maintain a separate list of every Slurm ID, including failed runs, builds and diagnostics. Check the cumulative allocation before submitting. This example reserves an additional 5,400 node-seconds.

```bash
sacct -X -P -j "$ids" -o JobID,State,Account,ElapsedRaw,AllocNodes,ReqNodes,TimelimitRaw,JobName,ExitCode > ledger.psv
python budget.py ledger.psv --jobs "$ids" --account "$account" --cap 500 --request 5400
```

[budget.py](budget.py) includes the entire requested limit for every open job and rejects missing, duplicate or foreign records. Also retain per-step `sacct` records including MaxRSS. An unsampled short step can have a zero memory measurement. Treat that as missing.

The [clock](../../../DHSVM/parallel/diagnostics/budget.md) measures the maximum net rank duration for the 2,920 three-hour steps after spin-up. `DHSVM_INIT` measures the slowest rank from just after MPI and GA setup to model readiness. `DHSVM_LAUNCH` measures the whole `srun` including the rank wrappers, setup, model, diagnostic overhead and teardown. Queue time is excluded. A private output directory per rank isolates upstream file writers. The [collator](collate_snapshots.py) hardlinks the rank files into the root output directory after launch and verifies counts. Retain the replicas until verification is complete.

Use [validate.py](../validation/README.md) to score completed reference runs against the nine gauges and check every repeat against the fixed reference. Use `--baseline-only` in place of `--run` to check the first PNNL case on its own. Calibrate and freeze [field limits](../fields/README.md) from PNNL before evaluating candidates. Interpret [scaling](../scaling/README.md) only after recording the numerical and conservation outcomes. Keep the timing, accuracy and observed-discharge conclusions separate.

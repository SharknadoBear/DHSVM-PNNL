# Delaware strong-scaling experiment

From this directory, use Python 3.10+ with the standard library. These commands create a run inventory and analyze completed evidence. They do not launch jobs.

```sh
python -m unittest -v test_scaling
python scaling.py matrix > "$out/runs.csv"
python scaling.py analyze "$out/runs.csv" > "$out/scaling.json"
```

Fill the CSV between the last two commands. At 1, 2, 4, …, 512 CPU ranks the matrix pairs reference STRIPED with MPI BALANCED. At 128, 256 and 512 it also includes reference MASKED and MPI STRIPED. Three matched repeats give 78 annual runs. Use one MPI rank per physical core, consistent CPU placement, identical inputs and equivalent clock settings. Pair the same repeat number across codes, layouts, rank counts and one-core anchors. Preserve those labels independently of timing order.

The optional [UNSUPPORTED metadata](unsupported-masked.csv) documents the [empty-rank startup risk](../layouts/README.md) for the frozen mask and pinned GA build. To predeclare these omissions, append `--unsupported unsupported-masked.csv` to **both** commands before redirection. That leaves 69 required rows. Only reference MASKED at a target count may be excluded, with an explicit reason. Recheck the preflight after changing the mask or GA. Never use this file to discard unfavorable timings or failed runs after the fact.

## Evidence

For the 69 supported Delaware runs, use [verified.py](verified.md) to join the timing receipts with the annual water, discharge, USGS and cell-by-cell reports. The script checks the run identities and hashes and refuses to issue a valid scaling table if any required comparison is missing or fails.

Each row supplies `variant,layout,ranks,repeat,steps,seconds,valid,revision,input_hash`. Copy `steps=2920` and positive finite `seconds` from the annual [DHSVM_WALL clock](../../../DHSVM/parallel/prepare.py) for 2013-04-01 through 2014-03-31. Exclude spin-up. Set `valid` to `true` or `1` only after confirming the run and [numerical validation](../validation/README.md). Supply a consistent build revision per variant and one shared input manifest digest. The tool checks labels for consistency. Retain the source logs, manifest, placement and validation reports separately.

## Decision

Group summaries report the three times, median, median absolute deviation, relative range (max minus min divided by median), speedup and efficiency. Speedup is median T₁ divided by median Tₚ. Efficiency divides speedup by p. Each code uses its own one-rank anchor. At each target compare MPI BALANCED with the reference layout having the fastest median, selecting STRIPED on a tie. Keep that layout for all three pairs. MPI STRIPED is a control.

A win requires **at least 20% lower median time and higher efficiency**, with strictly lower time and higher efficiency in all three matched pairs. Each pair uses its own T₁ and Tₚ. Three strictly worse pairs on either metric veto the experiment. Mixed directions are inconclusive and earn no win. PASS requires wins at two or more of the three targets and no veto. Observed time ranges and conservative efficiency bounds from min(T₁)/(p max(Tₚ)) to max(T₁)/(p min(Tₚ)) are separate diagnostics. One-core efficiency is exactly one.

Exit codes are 0 for a passing analysis or a generated matrix, 1 for a complete analysis below target and 2 for malformed, missing, invalid, duplicate, excluded or inconsistent evidence. JSON ratios are fractions. The tests use synthetic data only.

## Plot a complete experiment

With Matplotlib installed, run the following from this directory.

```sh
python -m unittest -v test_plot_scaling
python plot_scaling.py "$out/scaling.json" "$out/scaling.png"
```

The plot accepts complete PASS and FAIL reports from `scaling.py analyze`. It checks the expected groups, repeats, summary metrics and decisions before writing PNG, PDF or SVG. Retain the original CSV and logs for validation. The figure shows annual wall time, speedup, parallel efficiency and the time reduction for MPI BALANCED against the fastest eligible reference at each target. Positive reductions indicate faster runs. The dashed line marks 20%. The verdicts also account for efficiency and the three matched pairs.

### Time by model stage

Use Python 3.11+, NumPy and Matplotlib with the [69 measurements and corresponding verified timing rows](verified.md).

```sh
python -m unittest -v test_plot_stages
python plot_stages.py "$out/measured.csv" "$out/runs.csv" "$out/stages.pdf"
```

[plot_stages.py](plot_stages.py) checks the identity, timing and stage statistics for all 69 rows. At 128, 256 and 512 cores it selects the repetition with the median net loop time for each configuration, using the lowest repeat number in a tie. The six colored segments show that repetition’s mean duration across ranks for each stage. The tick marks the slowest rank’s net loop. A gap can reflect load imbalance and time spent outside the stage timers. Communication and synchronization can occur within the stages.

Compare MPI tiles with MPI strips to assess the layout. Compare MPI strips with PNNL strips to measure the combined effect of the implementation changes on the same rectangles. The annual runs disable detailed message counters. The [pilot data](../pilots/README.md#reversed-order-at-512-ranks) give message counts and routing payloads for a separate period.

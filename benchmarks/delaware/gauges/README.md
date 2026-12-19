# Delaware daily discharge

Use Python 3.11 or newer. Install the Python package `tzdata` if the OS lacks IANA time zones. Run from this directory and keep all results outside the source tree.

```sh
python -m unittest -v test_gauges
python fetch.py /data/gauges
python fetch.py /data/gauges --offline
```

The first fetch downloads [USGS daily means](https://waterservices.usgs.gov/docs/dv-service/) and expanded [station metadata](https://waterservices.usgs.gov/docs/site-service/) for the dates and nine candidate sites in [request.json](request.json). The offline command verifies raw response hashes and rebuilds the tables. Keep the original manifest and raw directory together. Refresh observations in a new directory.

* `sites.csv` gives names, native decimal coordinate datum, drainage areas and hydrologic unit codes.
* `daily/<site_no>.csv` contains one row per local date from 2013-04-01 through 2014-03-31. The USGS parameter is 00060 and statistic is 00003. Multiply ft³/s by 0.028316846592 for m³/s. Missing dates and invalid flows remain blank. The use flag requires finite nonnegative approved flow (A) and allows the estimate qualifier (e). Unexpected flags are excluded. Less than 95% accepted coverage triggers a review.
* `source_manifest.json` records the request, source URLs, UTC retrieval times, SHA-256 hashes, counts of qualifiers and excluded dates at each site.

The [published study and supplement](https://www.nature.com/articles/s41598-026-57910-7) identify rivers. The nine site IDs are candidate matches informed by [Philadelphia Water's model report, table 2-2](https://water.phila.gov/wp-content/uploads/WQ_Model_Complete_Report_FinalDigital_WITHAPPENDICES_WithAddendumpage_2016_09_19.pdf#page=44). Verify each mapped reach and drainage area before scoring. In particular, 01467081 measures **South Branch** Pennsauken Creek. Reservoir operations, diversions and gauge location can affect observed flows independently of parallel reproducibility.

## Compare the same days across layouts

Prepare a CSV with columns `site_no,record_name` and one row per site. Preserve leading zeros. Record names must match unique whitespace-delimited labels in the DHSVM `Streamflow.Only` header. Keep the mapping fixed for all layouts. Additional columns such as segment ID and drainage area are allowed.

```sh
python compare.py /data/gauges /data/reach_map.csv /data/scores \
  --utc-offset-hours -5 --step-hours 3 --label start \
  --run reference /data/reference/Streamflow.Only \
  --run tile16 /data/tile16/Streamflow.Only
```

This example assumes a fixed EST model clock. Check the forcing clock and timestamp convention. DHSVM [channel.h](../../../DHSVM/sourcecode/channel.h) defines outflow in m³ per step. The [writer](../../../DHSVM/sourcecode/channel.c) records volumes with five significant digits and can omit values from the first timestamp. Include warm-up and enough padding to cover the observation period. A blank first step is only acceptable outside the evaluation window. Run higher precision numerical regression and mass-balance checks separately.

USGS daily means use [local midnight to midnight](https://pubs.usgs.gov/of/2003/ofr03123/3.overview.pdf#page=26). All nine sites have EST and [daylight saving enabled](https://water.code-pages.usgs.gov/dataRetrieval/reference/readNWISsite.html). The script converts Eastern civil midnights to UTC, allocates each step's volume in proportion to its overlap with each day, and divides by actual day length. This assumes a uniform rate within a step. November 3, 2013 lasts 25 hours and March 9, 2014 lasts 23 hours.

The script rejects gaps, duplicate timestamps, incomplete model days, negative or nonfinite model flows and ambiguous mappings. Every layout uses the same approved dates per site. Repeat with `--exclude-estimated` in a new directory to check sensitivity. Results include paired values in `matched_daily.csv`, provenance in `comparison.json`, and unweighted daily metrics in `scores.csv`. Positive bias and percent bias indicate excess simulated flow. NSE and KGE (2009) use observations as reference. KGE uses Pearson correlation, standard deviation ratio and mean ratio. Undefined scores are blank.

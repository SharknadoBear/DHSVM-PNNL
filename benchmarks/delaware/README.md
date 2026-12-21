# Rebuild the Delaware hydrology benchmark

The [annual results](annual/README.md) cover 69 verified runs, all nine USGS sites, field tolerances and performance from 1 to 512 cores. At 512 cores the median study-year time fell from 474.10 s with PNNL strips to 44.55 s with balanced MPI tiles. The new solver on strips reached 42.85 s.

See the [MPI design](../../DHSVM/parallel/README.md), [Perlmutter run guide](perlmutter/README.md), [development pilots](pilots/README.md), [model input checksums](manifests/all.sha256), [gauge crosswalk](manifests/station_crosswalk.csv) and [unweighted tile bounds](manifests/layouts.csv).

This case compares the [PNNL parallel DHSVM reference](https://github.com/pnnl/DHSVM-PNNL/tree/29da29452ab516bb10eb72a5b7bc7a845c4bcd08) and alternative decompositions on identical inputs. It covers the Delaware watershed down to the estuary. Trenton is one interior observation point.

**This is an uncalibrated reconstruction.** The [Duan and Huang study](https://www.nature.com/articles/s41598-026-57910-7) and [Zenodo archive](https://zenodo.org/records/20452089) supply the grid and parameter decks. The archive lacks the original distributed DHSVM inputs, channel network, three-hour weather and initial states. The procedure below rebuilds them from public data. It omits plastic transport, point sources and coupling to FVCOM. Differences from observed flows include uncertainty in the reconstruction.

| Property | Benchmark definition |
| --- | --- |
| Grid | 4,681 rows × 1,931 columns, 90 m squares, 9,039,011 cells |
| Origin | Northwest outer corner at easting 380574.07495199 m, northing 4702136.29886 m. First center 45 m east and south |
| Projection | UTM 18N. NAD83 (EPSG:26918) assumed because the archived grid omits the datum. Heights in m NAVD88 |
| Active domain | 4,116,905 cells, 33,346.9305 km², 378 coastal outlets |
| Time | Three-hour intervals labeled by start in fixed UTC−05:00 |
| PNNL lead-in | 2010-04-01 00 through 2012-03-31 21, 5,848 steps including leap day |
| Common spin-up | From the nominal April 2012 state through 2013-03-31 21, 2,920 steps. Continue into evaluation without reloading |
| Evaluation | 2013-04-01 00 through 2014-03-31 21, 2,920 steps |

## 1. Prepare an external workspace

Start in `benchmarks/delaware` in a full checkout. The commands use Bash, Python 3.13, a little-endian host, GCC, GNU coreutils, tar and curl with HTTPS and FTP. Use a network-enabled preparation host. Allow about 30 GB of working space before model outputs. The three extracted packages occupy 2.31 GB. Keep raw files, derived inputs, environments and results outside Git.

Use separate Python environments for GIS and MetSim because the latter requires older NumPy and pandas versions. The following versions match the reconstruction. The original GIS build used Rasterio with GDAL 3.12.4.

```bash
set -euo pipefail
ROOT="$HOME/delaware-rebuild"     # choose a fresh absolute path
mkdir "$ROOT"
python3.13 -m venv "$ROOT/gis"
python3.13 -m venv "$ROOT/met"
P="$ROOT/gis/bin/python"
W="$ROOT/met/bin/python"
"$P" -m pip install numpy==2.5.1 scipy==1.18.0 rasterio==1.5.1 \
  shapely==2.1.2 geopandas==1.1.4 pyogrio==0.13.0 pyproj==3.7.2 \
  requests==2.34.2 tzdata==2026.3
"$W" -m pip install -r weather/requirements.txt
"$P" -m pip freeze > "$ROOT/gis.txt"
"$W" -m pip freeze > "$ROOT/met.txt"
git rev-parse HEAD > "$ROOT/source-commit.txt"
"$P" -m unittest discover -v -s tests -p test_assemble.py
"$P" assemble.py "$ROOT" --archive-only
A="$ROOT/archive/DHSVM_FVCOM_coupling_set_up/DHSVM_input_namelist"
DECK="$A/Delaware.INPUT.MP.2013"
```

[assemble.py](assemble.py) verifies `DHSVM_FVCOM_coupling_set_up.zip` against the Zenodo MD5 `da819845f649645a028ab970b11fb9b6` and extracts the 2012 and 2013 MP decks. The 2013 deck supplies the 38 soil and 15 vegetation classes. The 2012 deck provides an independent geometry check.

## 2. Build the mask, terrain, vegetation and soils

Build the initial watershed first. The coastal refinement needs the **unfilled** soil key raster, the land cover and physical terrain. Use the refined mask for all subsequent work.

```bash
T="$ROOT/terrain"
B="$ROOT/basin"
S="$ROOT/soils"
"$P" basin/build_mask.py "$B"
"$P" terrain/fetch_3dep.py "$T" --workers 4
"$P" terrain/build_dem.py "$T" --mask "$B/mask.tif" \
  --namelist "$A/Delaware.INPUT.MP.2012" --namelist "$DECK"
"$P" land/build_veg.py "$B/mask.tif" "$DECK" "$ROOT/land"
"$P" soils/fetch_statsgo.py "$S"
"$P" soils/build_soils.py "$S" "$B/mask.tif"
"$P" basin/coastal_mask.py "$ROOT"
M="$B/final/mask.tif"
```

* [USGS Watershed Boundary Dataset](https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer/4) supplies HUC8 units 02040101–02040106, 02040201–02040203 and 02040205–02040207. Open Delaware Bay (02040204) is excluded. Rasterization uses pixel centers.
* [USGS 3DEP](https://data.usgs.gov/datacatalog/data/USGS%3A3a81321b-c153-416f-98b7-cc8e5f0e17c3) supplies 15 one-third arc-second tiles. The [terrain guide](terrain/README.md) lists tile vintages and explains area averaging and coverage checks. The modern DEM postdates the simulation.
* [MRLC NLCD 2013](https://www.mrlc.gov/geoserver/mrlc_download/wcs?service=WCS&version=1.0.0&request=DescribeCoverage&coverage=mrlc_download%3ANLCD_2013_Land_Cover_L48) supplies 30 m categorical land cover. GDAL mode resampling and the [vegetation crosswalk](land/README.md) produce `land/veg.bin`.
* [USDA STATSGO2](https://websoilsurvey.nrcs.usda.gov/DSD/Download/Cache/STATSGO2/) supplies the 2016-10-13 state archives for DE, MD, NJ, NY and PA. [build_soils.py](soils/build_soils.py) chooses dominant surface texture by component percentage and averages profile depths by component weight, accounting for restrictive layers. The depth floor is 0.85 m. Missing profiles use 1.50 m. Inspect `soils/crosswalk.csv` and `qa.json`. The preliminary mask required 684 nearest-unit fills, at most 403 m away.
* [coastal_mask.py](basin/coastal_mask.py) identifies marine cells as open water lacking a soil key and connected to the southeast corner through nonpositive terrain. It retains the largest eight-connected component. The initial 4,216,164 cells lost 99,065 marine cells and 194 cells in other components. Check `basin/final/mask.json` and the SHA-256 of `mask.bin`, `4819050d45521e32e8ca303624394ad4b8722c8a2975c3269030ce90a472a00e`.

## 3. Locate the gauges and derive the stream network

```bash
G="$ROOT/gauges"
"$P" gauges/fetch.py "$G"
"$P" gauges/fetch.py "$G" --offline
"$P" terrain/condition.py "$T" --mask "$M"
"$P" terrain/network.py "$T" --mask "$M" --soil-depth "$S/soildepth.bin" \
  --sites "$G/sites.csv"
"$P" terrain/check_network.py "$T" --mask "$M" --soil-depth "$S/soildepth.bin"
D="$T/network/dem_filled002.bin"
```

The [gauge workflow](gauges/README.md) retrieves [USGS daily mean discharge](https://waterservices.usgs.gov/docs/dv-service/) (00060, statistic 00003) and [site metadata](https://waterservices.usgs.gov/docs/site-service/). The nine IDs in [request.json](gauges/request.json) are candidate matches to the published rivers. Review `terrain/network/station_crosswalk.csv` before interpreting scores. The network snaps by projected distance within 450 m and reserves drainage area for an independent check.

| USGS | River | Reconstructed reach | Area difference |
| --- | --- | ---: | ---: |
| 01463500 | Delaware at Trenton | 8883 | +0.018% |
| 01474500 | Schuylkill | 8737 | −0.360% |
| 01465798 | Poquessing | 7071 | −0.931% |
| 01467048 | Pennypack | 7729 | +0.291% |
| 01467081 | South Branch Pennsauken | 6001 | −2.486% |
| 01467087 | Frankford | 7360 | −1.630% |
| 01467150 | Cooper | 6908 | +6.627% |
| 01477000 | Chester | 7828 | −1.181% |
| 01481500 | Brandywine | 8473 | +1.377% |

The first retrieval had 3,285 approved daily means, including 158 estimates. Preserve `gauges/raw` and `source_manifest.json` for offline replay. The scorer converts ft³/s to m³/s and compares common accepted days at each site. Civil days in `America/New_York` include 23- and 25-hour days. Keep the last spin-up interval to cover the first hour of April 1 in daylight time.

The [network procedure](terrain/README.md#structural-assumptions-and-checks) uses priority flooding, D8 drainage, a 2 km² channel threshold and explicit coastal exits. Verify `terrain/network/validation.json` for 8,943 reaches, nine saved records, 378 outlets and zero inland outlets. Hydraulic classes use provisional Chiwawa parameters. The largest local terrain fill exceeded 127 m. Review the fills and gauge locations before calibration. Reservoir operations, diversions, sewers and tidal backwater are absent.

## 4. Reconstruct forcing and terrain radiation

Use the **conditioned** DEM for weather station elevations. [Weather processing](weather/README.md) reads daily 1/16° precipitation, minimum and maximum temperature and wind from [NOAA NCEI Livneh 0129374](https://www.ncei.noaa.gov/data/oceans/ncei/archive/data/0129374/daily/) for 2012–2013 and [Lu Su's extension](ftp://livnehpublicstorage.colorado.edu/public/sulu/extended_PrecTminTmaxWind_2012_2018/) for January–April 2014. The 29 monthly files include spin-up history, an extra month and December 2013 from both products. The Su source requires anonymous FTP. Retain the initial hashes and cached files.

```bash
F="$ROOT/weather"
# fetch_daily.py invokes curl.exe. Supply that name inside the Linux venv.
ln -s "$(command -v curl)" "$ROOT/met/bin/curl.exe"
PATH="$ROOT/met/bin:$PATH" "$W" weather/fetch_daily.py "$F"
"$W" weather/prepare_daily.py "$F"
"$W" weather/gridmet.py "$F" --mask "$M" --dem "$D"
"$W" weather/gridmet.py "$F" --mask "$M" --dem "$D" --verify-only
"$W" weather/bundle.py "$F"
```

Check `weather/daily.json` for the product change. In December 2013, mean Su precipitation was 0.069 mm/day lower across 2,132 common points (correlation 0.945). Retain NCEI for that month. MetSim 2.4.4 estimates subdaily temperature, humidity and radiation. Uniform precipitation preserves daily totals but smooths storm peaks. Check `gridmet.json` and `stations.csv` for 885 stations with 5,840 rows each. Sixteen of 901 active centers lack common coverage. DHSVM interpolates using VARCRESS from the remaining stations. Keep only the station files in `gridmet/`.

For [terrain radiation](shading/README.md), use the **unconditioned** DEM across the entire rectangle so neighboring hills cast shadows. The stock utilities use eight sky directions and hourly solar positions on the 15th of each month in 2000. Each monthly file holds eight three-hour byte grids. Sky view is zero on the 37,161 active cells at or below sea level, an important coastal limitation.

```bash
H="$ROOT/shading"
"$P" shading/build_shading.py "$T/delaware_3dep_90m.tif" "$M" "$DECK" "$H" \
  --cc gcc --jobs 4
"$P" shading/bundle_shading.py "$H"
```

For a smaller transfer, send `shading/elev.f32` (optionally XZ-compressed) and the original `shadow01.sha256`. After extracting the static bundle, run `"$P" shading/build_raw.py "$H/elev.f32" "$CASE/input/mask.bin" "$CASE/input/shadow" --cc gcc --jobs 32` from this directory in place of extracting `shadow01.tgz`. This [fallback](shading/build_raw.py) requires Python, NumPy, the checkout and a C compiler. It verifies the exact raw terrain and mask hashes. Use a fresh shadow directory and apply the same checksum test below.

## 5. Assemble and verify one immutable case

[assemble.py](assemble.py) keeps the archived parameter tables and adapts paths, dates, output and missing snow settings. Assumptions are a shared rain/snow threshold of 0 °C, fresh snow albedo 0.85 and melting/accumulation minima 0.30/0.40. The binary grids are headerless, west to east within north-to-south rows. Mask, vegetation and soil classes are bytes. Depth, elevation and land states are little-endian float32. Inactive vegetation and soil cells need valid class 1 padding for whole-grid table lookups.

The cold start uses field capacity in three root layers and repeats the deepest value below them. Soil and surface temperatures start at 5 °C. Interception, snow, heat, runoff and channel storage start at zero. `spinup.in` requests the April 1, 2013 00 restart. The optional [sensitivity case](spinup/README.md) writes a separate initial state with wetter soil, high-elevation snow and channel water.

```bash
"$P" assemble.py "$ROOT" --tag static02
"$P" spinup/sensitivity.py generate "$ROOT/packages/static02" "$ROOT/packages/sensitivity"
CASE="$ROOT/case"
mkdir "$CASE"
tar -xzf "$ROOT/packages/static02.tgz" -C "$CASE"
tar -xzf "$F/weather01.tgz" -C "$CASE"
tar -xzf "$H/shadow01.tgz" -C "$CASE"

(
  cd "$CASE"
  sha256sum --quiet -c "$ROOT/packages/static02.sha256"
  sha256sum --quiet -c "$F/weather01.sha256"
  sha256sum --quiet -c "$H/shadow01.sha256"
  {
    for dir in input gridmet state; do
      find "$dir" -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum
    done
    sha256sum spinup.in
  } > all.sha256
  test "$(wc -l < all.sha256)" -eq 912
  echo 'f861e470b232a198ac59e96cd70a7c2f06ce7e60eb4cef3d4776eadaddfaf8bc  all.sha256' | sha256sum -c -
  sha256sum --quiet -c all.sha256
)
```

The pinned manifest covers **14 static files, 885 weather files and 13 radiation files**. It hashes extracted bytes, so tar metadata can vary. Expected SHA-256 digests of the three LF-terminated inventories are below.

| Manifest | SHA-256 |
| --- | --- |
| `packages/static02.sha256` | `526d78ccebca74f006806550ca487108adc8b643a5a7e57d5095ed0dcad64503` |
| `weather/weather01.sha256` | `5cbb2790aaff6815ce04ed961620dbdff2a734d3d854faba175c06344998ac2d` |
| `shading/shadow01.sha256` | `a046b8898c2aa4274e40f1f19275e27c164d04e498a840b3563e7ed5f09c3522` |

The public services and software can change. Preserve the cached source files, `sources.json` receipts, grid and network reports, `land/veg.json`, weather inventories, `shading.json`, gauge records and package manifests with the run. A changed hash warrants investigation. If inputs differ, label a new case and repeat the reference before comparing decompositions.

Keep the verified tree read-only during runs. Each run needs its own output directory. The [spin-up tests](spinup/README.md#choice-for-the-annual-benchmark) selected a common nominal start after two additional years of PNNL weather. Retain the original cold states in the 912-file inventory. Point the separate `state` setting at the preconditioned files for annual benchmarking. Use [field comparisons](fields/README.md) and [annual water balance, discharge and USGS checks](validation/README.md) to evaluate numerical agreement separately from [parallel scaling](scaling/README.md).

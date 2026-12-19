# Delaware meteorological forcing

This recipe reconstructs the station inputs for the 90 m Delaware DHSVM
hydrology case. The original three-hour forcing files were unavailable. Shortwave,
longwave, humidity and subdaily temperatures are modeled values. Uniform
precipitation preserves the daily water input and smooths subdaily storm peaks.

## Data and clock

* [NOAA NCEI accession 0129374](https://www.ncei.noaa.gov/metadata/geoportal/rest/metadata/item/gov.noaa.nodc%3A0129374/html) provides Livneh daily precipitation, minimum and maximum air temperature and wind for January 2012 through December 2013. The script reads the [daily archive](https://www.ncei.noaa.gov/data/oceans/ncei/archive/data/0129374/daily/).
* [Lu Su's extension](ftp://livnehpublicstorage.colorado.edu/public/sulu/extended_PrecTminTmaxWind_2012_2018/) provides January through April 2014. Compare its December 2013 overlap with NCEI using means, bias, RMSE and correlation. Keep NCEI for that month. Report the product change without adjusting the data.
* Both use daily data on the same 1/16° grid. The source arrays have different extents and coastal masks. Match exact coordinates and use centers with complete data in both products throughout the padded period. Keep one fixed station list for the spinup and validation. Each missing active center is listed in gridmet.json. The model interpolates from the remaining centers.
* The model clock is fixed local standard time (UTC−05:00, 75°W) with no daylight saving change. Assign source dates to that clock. MetSim uses local solar geometry by latitude, without a longitude shift. Start-of-interval labels cover 1 April 2012 at 00 through 31 March 2014 at 21. The first 2,920 rows provide spinup and the remaining 2,920 provide the comparison year.
* The first 90 days initialize the annualized precipitation and smoothed temperature range histories. An extra input day on each side of the output period protects interpolation boundaries. The scripts use the [MetSim 2.4.4](https://pypi.org/project/metsim/2.4.4/) MTCLIM and disaggregation functions, with the package defaults for uniform precipitation, constant daily wind, Prata longwave radiation and Deardorff cloud correction.

## Rebuild

Run from this directory in Windows PowerShell with Python 3.13 and curl.exe
with FTP support. Provide a single-band mask GeoTIFF and the model DEM in
EPSG 26918, 1,931 columns by 4,681 rows north-up at 90 m, west edge
380574.07495199 m and north edge 4702136.29886 m. Use a binary 0/1 mask
and elevation in metres. The final conditioned DEM is the model's headerless
row-major little-endian float32 raster. A GeoTIFF DEM on the identical grid
is also supported for preliminary checks. Keep data outside the repository.

```powershell
$storage = 'D:\data\delaware'
$weather = Join-Path $storage 'weather'
New-Item -ItemType Directory -Force -Path "$weather\tmp" | Out-Null
$env:TEMP = "$weather\tmp"
$env:TMP = $env:TEMP
$env:PIP_CACHE_DIR = "$weather\pip"
$env:NUMBA_CACHE_DIR = "$weather\numba"
py -3.13 -m venv "$weather\venv"
$python = "$weather\venv\Scripts\python.exe"
& $python -m pip install --no-compile -r requirements.txt
& $python -B -m unittest -v test_weather
& $python -B fetch_daily.py $weather
& $python -B prepare_daily.py $weather
$inputs = @('--mask', "$storage\basin\final\mask.tif", '--dem', "$storage\terrain\network\dem_filled002.bin")
& $python -B gridmet.py $weather @inputs
& $python -B gridmet.py $weather @inputs --verify-only
& $python -B bundle.py $weather
```

The download is about 7.6 GB across 29 monthly files. Completed files are
checked by SHA-256 before reuse. Initial digests document the retrieved copies.
The Su server uses anonymous unencrypted FTP. Archive the digests with the run.
Review the overlap and coverage before accepting the forcing.

## Coupling to PNNL

The reconstructed 4,116,905-cell land mask contains 901 source centers.
Of these, 885 have complete weather across both archives. The nearest
supported center is at most 20.71 km away, with median 2.47 km and 99th
percentile 5.79 km. These are planar distances between model cell centers.
For the December 2013 comparison using all 2,132 shared centers in the
padded rectangle, the mean Su precipitation was 0.069 mm/day lower
(correlation 0.945). The two temperature means differed by less than 0.07 °C
and wind values matched. This check documents a source change at the start
of 2014. It cannot establish the exact historical three-hour forcing.

The model reads projected cell centers using its float UTM routine. The
station locator follows [deg2utm.c](https://github.com/pnnl/DHSVM-PNNL/blob/29da29452ab516bb10eb72a5b7bc7a845c4bcd08/DHSVM/sourcecode/deg2utm.c) and
[InitMetSources.c](https://github.com/pnnl/DHSVM-PNNL/blob/29da29452ab516bb10eb72a5b7bc7a845c4bcd08/DHSVM/sourcecode/InitMetSources.c#L310-L414).
Use the same gridded elevation data for MetSim and DHSVM. Check the actual
PNNL startup cell positions, counts and elevations against stations.csv,
especially where a center is close to a pixel edge. Use the selected count
plus one or greater for the Number of Grids allocation. The archived 890
slots are sufficient here. Set UTM zone 18, prefix data,
GRID_DECIMAL 5, Outside FALSE, and a trailing slash on the meteorology directory.
Select station wind and precipitation, constant lapse rates, no precipitation
separation, no soil heat flux, and the archived VARCRESS settings.

Only the station files belong in gridmet/. Each is headerless ASCII with
seven fields. These are the timestamp (MM/DD/YYYY-HH), temperature (°C),
wind (m/s), relative humidity (%), shortwave and longwave (W/m²) and
precipitation (m per 3 h). All values round-trip to the input reader's float
precision. Keep the directory immutable. The GA reader enumerates the
directory independently per rank, so compare ordered station lists across
ranks and confirm the file descriptor budget before timing. Manifest order
alone cannot enforce enumeration order on a filesystem.

The [recorded order](../manifests/gridmet-order.txt) comes from `LC_ALL=C ls -1U`
in the Perlmutter forcing directory. From the weather script directory, run
`python catalog.py /data/stations.csv --directory /case/gridmet` on the model
filesystem. The [checker](catalog.py) independently computes the catalog
fingerprint from station cell coordinates, DEM elevations, wind flags and
basenames. Omit the directory argument to verify just the recorded list
against a rebuilt station file. The expected result is `2197a75293091d6e`.
Repeat this check on the spin-up forcing directory. Every model rank must
also report the same catalog and weights through the runtime audit.

Keep daily.json, gridmet.json, stations.csv, and raw source metadata alongside
the external benchmark archive. The scripts check dates, grid identity,
active-cell support, physical limits, exact serialization, daily wind and
precipitation closure. The verify-only command also checks file digests.

The transfer bundle weather01.tgz contains only gridmet/ and its station
files. The packaging script verifies the float32 coordinate round trip used by
the GRIDMET reader and hashes all files again inside the archive. Extract into
a clean parent directory. Place weather01.sha256 in that directory and run
`sha256sum --check weather01.sha256` there.

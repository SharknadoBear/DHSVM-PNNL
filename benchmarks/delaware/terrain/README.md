# Delaware terrain and routing

This procedure reconstructs a **90 m hydrology benchmark** using public terrain and the grid geometry in the [archived Delaware inputs](https://zenodo.org/records/20452089). The [coupling study](https://www.nature.com/articles/s41598-026-57910-7) describes the 90 m terrain grid and DEM-derived network. The archive lists `dem_filled002.bin` and a revised stream network by filename. The original rasters, flow paths and calibrated channel classes are unavailable in that archive. The files generated here use new estimates.

## Grid and sources

All eight archived DHSVM configurations agree on 4,681 rows, 1,931 columns, 90 m spacing, UTM zone 18 and the **outer** northwest corner (380574.07495199, 4702136.29886) m. The first center is 45 m east and 45 m south of that point. The archive does not specify a horizontal datum. The reconstruction uses NAD83 / UTM 18N (EPSG:26918) to retain the datum of [USGS 3DEP 1/3 arc-second elevation](https://data.usgs.gov/datacatalog/data/USGS%3A3a81321b-c153-416f-98b7-cc8e5f0e17c3). Vertical units are meters relative to NAVD88.

`fetch_3dep.py` obtains the 15 one-degree tiles spanning 77°W–74°W and 38°N–43°N. The USGS current collection changes over time. Retain the cached GeoTIFFs, XML metadata and `sources.json` for exact reproduction. The first reconstruction used tiles with title dates from 2021 to 2026 and approximately 6.31 GB of GeoTIFFs. These dates can differ from the dates of the elevation surveys. Inputs are public domain.

The following dates come from each tile's USGS metadata title. Row and column labels identify the northwest corner of each tile, for example [n41w075](https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/n41w075/USGS_13_n41w075.xml).

| North edge | 77°W | 76°W | 75°W |
|---|---|---|---|
| 43°N | 2023-02-27 | 2023-02-27 | 2024-10-10 |
| 42°N | 2026-10-28 | 2026-10-28 | 2026-09-17 |
| 41°N | 2026-10-28 | 2026-10-28 | 2026-10-28 |
| 40°N | 2026-10-28 | 2026-10-28 | 2021-06-24 |
| 39°N | 2026-05-12 | 2026-03-24 | 2021-06-24 |

`build_dem.py` checks the source checksums and datums, clips overlap pixels from the original tiles and creates a native-resolution virtual mosaic. GDAL's average resampling computes elevations from valid source support. A second warp of a binary validity field supplies the coverage fraction. The unconditioned DEM retains physical zero, negative values and NoData (−9999). No interpolation across missing ocean terrain is required in the active watershed.

## Running the scripts

Use Python 3.11 or later with NumPy, Rasterio, SciPy and Requests. The initial build used Python 3.13, NumPy 2.5.1, Rasterio 1.5.1 with GDAL 3.12.4, SciPy 1.18.0 and Requests 2.34.2. From this directory, set `DATA` to an external directory containing the archive and the other benchmark inputs.

```sh
T="$DATA/terrain"
A="$DATA/archive/DHSVM_FVCOM_coupling_set_up/DHSVM_input_namelist"
M="$DATA/basin/final/mask.tif"
S="$DATA/soils/soildepth.bin"

python -m unittest -v
python fetch_3dep.py "$T" --workers 4
python build_dem.py "$T" --namelist "$A/Delaware.INPUT.MP.2012" --mask "$DATA/basin/mask.tif"
```

Repeat `--namelist` to check the other seven configurations. The first warp can run before the final marine exclusions. Once the final basin mask, soil depths and USGS sites are available, run the following commands.

```sh
python condition.py "$T" --mask "$M"
python network.py "$T" --mask "$M" --soil-depth "$S" --sites "$DATA/gauges/sites.csv"
python check_network.py "$T" --mask "$M" --soil-depth "$S"
```

Use a fresh output directory for a new source vintage and avoid simultaneous writers. The build regenerates derived products. Keep all raw data, binary inputs, receipts and QA summaries outside Git.

## Output contract

| Product | Meaning |
|---|---|
| `delaware_3dep_90m.tif`, `delaware_3dep_coverage_90m.tif` | Unconditioned elevations and fraction of valid source support on the entire rectangle |
| `network/dem_filled002.bin` | Little-endian Float32 elevations, north-to-south rows, west-to-east columns, no header, −9999 outside the final mask |
| `network/flow_direction.tif` | D8 powers of two, east = 1, clockwise, outlet = 0, outside = 255 |
| `network/accumulation.tif` | Number of contributing cells, including the cell itself |
| `network/stream.network.dat`, `network/stream.map.dat`, `network/stream.class.dat` | DHSVM reach graph, channel grid mapping and hydraulic classes |
| `network/surface.routing.txt` | Zero-based source row, column, destination row, column for every active cell in global row-major order |
| `network/Channel.State.04.01.2012.00.00.00` | One record per reach with zero initial storage, requiring spin-up |
| `network/station_crosswalk.csv` | USGS identifiers, exact SAVE names, reach and grid location, snap distance, contributing area and discrepancy |
| `network/segments.tif`, `network/outlets.csv` | Reach IDs, terminal positions and areas for spatial checks |
| `terrain.json`, `network/conditioning.json`, `network/network.json`, `network/validation.json` | Grid, source metadata, hashes, conditioning changes and serialized input checks |

The [serial reader](../../../DHSVM/sourcecode/InitNetwork.c) and [PNNL parallel reader](https://github.com/pnnl/DHSVM-PNNL/blob/29da29452ab516bb10eb72a5b7bc7a845c4bcd08/DHSVM/sourcecode/InitNetwork.c#L180-L224) consume the same surface-routing columns. The separate stream map lists **column first**. The model computes D8 internally from the conditioned terrain. The direction GeoTIFF supports QA.

## Structural assumptions and checks

* Ocean exit candidates are nonpositive active elevations bordering nonpositive inactive terrain connected to the southeast offshore corner. One candidate per occupied 10 × 10 block is retained, closest to the block center. These represent provisional estuarine drainage locations. A coupled FVCOM simulation would need a separate mapping to the published coupling points.
* An eight-neighbor priority flood raises depressions and resolves flats from the selected exits. The minimum outlet elevation is 0.00001 m because [DHSVM's slope routine](../../../DHSVM/sourcecode/SlopeAspect.c) treats zero as outside. Upland increments are at least 0.00001 m or 1.2 × 10⁻⁷ times the previous elevation to maintain representable descent in Float32. The first build raised 220,688 cells by a domain-wide mean of 0.0632 m. The largest local change was 127.18 m. Inspect major fills and consider controlled breaching or hydrography constraints before physical calibration.
* Each nonterminal cell uses steepest descent with DHSVM's D8 tie order. Terminal channel cells discharge through the reach graph. Stream initiation uses 2 km² of contributing area plus explicit terminal cells. Reaches split at junctions and downstream of gauges. Each stream cell owns one outgoing grid step, with half a cell at the terminal margin. Segment lengths and azimuths approximate grid-scale paths. Reach slopes have a 10⁻⁵ lower bound following the [repository preprocessor](../../../CreateStreamNetwork_PythonV/createstreamnetwork.py).
* Effective widths and class breaks follow [channelclass.py](../../../CreateStreamNetwork_PythonV/channelclass.py). Hydraulic parameters use the [Chiwawa example](../../../TestCase/Chiwawa/input/stream.class.dat) as provisional values. Cell cut heights use 95% of local soil depth. Independent Delaware-specific hydraulic geometry, tidal backwater, managed reservoirs, diversions, urban sewers and gauged discharges require further work.
* The closest channel cell within 450 m is selected by projected distance. USGS drainage area is reserved for comparison. In the first reconstruction the nine gauges snapped 15.84–250.60 m. Trenton differed by +0.018% in contributing area. Cooper had the largest absolute difference at +6.627%. Catchment agreement alone does not validate streamflow.
* The initial 4,116,905 active cells were all covered by the DEM and drained to 378 seaward cells. The network contained 167,981 mapped cells and 8,943 reach IDs across 303 consecutive orders. `check_network.py` reads the files back, checks the 16-bit ID limit, connectivity, per-cell and terminal area conservation, stream lengths, gauge records, initial storage and every impervious link to its first downstream stream cell.

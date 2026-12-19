# Delaware vegetation grid

Build a reconstruction from the [MRLC 2013 NLCD coverage](https://www.mrlc.gov/geoserver/mrlc_download/wcs?service=WCS&version=1.0.0&request=DescribeCoverage&coverage=mrlc_download%3ANLCD_2013_Land_Cover_L48) and the [published Delaware namelist](https://zenodo.org/records/20452089). The original vegetation raster and its precise resampling settings were unavailable.

Use Python 3.11 or newer with NumPy, Rasterio and Requests. Run from this directory, keeping generated files outside the source tree.

```sh
python -m unittest -v test_land
python build_veg.py /data/basin/mask.tif /data/Delaware.INPUT.MP.2013 /data/land
python build_veg.py /data/basin/mask.tif /data/Delaware.INPUT.MP.2013 /data/land --offline
```

The builder checks the grid and all 15 vegetation descriptions in the namelist. It requests only tiles intersecting the buffered basin footprint from the native 30 m NAD83 Albers coverage (EPSG:5070). Each raw tile is cached with a URL, retrieval time and SHA-256 hash. Offline replay checks all hashes. GDAL categorical mode transfers these classes to the 90 m NAD83 UTM zone 18N grid (EPSG:26918). Cells without a mapped class inside the mask stop the build.

The [NLCD legend](https://www.mrlc.gov/data/legends/national-land-cover-database-class-legend-and-description) maps to the archived one-based vegetation table in the order below.

| NLCD | DHSVM | Cover |
| --- | --- | --- |
| 11 | 1 | Open water |
| 21, 22, 23, 24 | 2, 3, 4, 5 | Developed open space through high intensity |
| 31 | 6 | Barren |
| 41, 42, 43 | 7, 8, 9 | Deciduous, evergreen, mixed forest |
| 52 | 10 | Shrub and scrub |
| 71 | 11 | Grassland and herbaceous |
| 81, 82 | 12, 13 | Pasture or hay, cultivated crops |
| 90, 95 | 14, 15 | Woody and emergent herbaceous wetlands |

* `veg.bin` is a headerless 4,681 by 1,931 uint8 array in north-to-south row order with west-to-east columns. It contains 9,039,011 bytes. Outside the basin, use class 1 as padding because [InitTerrainMaps.c](../../../DHSVM/sourcecode/InitTerrainMaps.c) indexes the vegetation table for **every** pixel during leaf-area initialization. Apply the basin mask before interpreting or counting classes.
* `nlcd_2013.tif` retains the 90 m grid in NLCD codes and uses zero for inactive cells.
* `veg.json` contains provenance, software versions, coordinate information, hashes, the class table and active-cell counts. Preserve it with the raw tile cache and the exact mask and namelist used.

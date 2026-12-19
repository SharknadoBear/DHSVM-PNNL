"""Exclude tidal bay cells from the WBD footprint without cutting the main river."""
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np
from scipy.ndimage import label
import rasterio


def refine(root):
    with rasterio.open(root/'basin/mask.tif') as src:
        profile = src.profile
        wbd = src.read(1) == 1
    with rasterio.open(root/'terrain/delaware_3dep_90m.tif') as src:
        assert src.crs==profile['crs'] and src.transform==profile['transform']
        dem=src.read(1)
        valid=(dem!=src.nodata)&np.isfinite(dem)
    with rasterio.open(root/'basin/huc8.tif') as src:
        codes=src.read(1)
    veg=np.fromfile(root/'land/veg.bin',dtype='u1').reshape(wbd.shape)
    keys=np.fromfile(root/'soils/stat_keys.bin',dtype='<i4').reshape(wbd.shape)
    structure=np.ones((3,3),dtype=np.uint8)
    zones,_=label(valid & (dem<=0),structure=structure)
    assert zones[-1,-1]>0, "Ocean seed must be a valid sea level cell"
    sea=(zones==zones[-1,-1]) & (veg==1) & (keys==0) & wbd
    groups,n=label(wbd & ~sea,structure=structure)
    areas=np.bincount(groups.ravel())[1:]
    main=groups==(1+areas.argmax())
    size=np.bincount(codes[main],minlength=13)
    assert len(size)==13 and size[0]==0 and np.all(size[1:]>0)
    assert not np.any(main & ~valid)
    dest=root/'basin'/'final'
    dest.mkdir(parents=True,exist_ok=True)
    main.astype('uint8').tofile(dest/'mask.bin')
    for name,grid in [('mask',main),('huc8',codes*main),('sea',sea)]:
        with rasterio.open(dest/(name+'.tif'),'w',**profile) as dst:
            dst.write(grid.astype(np.uint8),1)
    data=dict(source_cells=int(wbd.sum()),marine_cells=int(sea.sum()),
              excluded_components=int(n-1),excluded_islands=int(areas.sum()-areas.max()),
              active_cells=int(main.sum()),area_km2=float(main.sum())*0.0081,
              counts_per_huc8=size[1:].tolist(),
              sha256=hashlib.sha256((dest/'mask.bin').read_bytes()).hexdigest())
    (dest/'mask.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    refine(p.parse_args().root)

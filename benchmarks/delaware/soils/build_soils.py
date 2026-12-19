"""Rasterize dominant topsoil texture and component-weighted depth from STATSGO2.

Run after fetch_statsgo.py. Keep the 38 classes in the archived Delaware
namelist. "Silt loam" is the archive's SILTY LOAM. Additional mappings and
fallbacks are documented below and counted in the output table.
"""
import argparse
import csv
import io
import json
import zipfile
from collections import defaultdict, Counter
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from rasterio.features import rasterize
from scipy.ndimage import distance_transform_edt

CODES = {
    "Silt loam":1, "Loam":2, "Sand":3, "Fine sandy loam":4, "Loamy sand":5,
    "Clay loam":6, "Silty clay loam":7, "Loamy fine sand":8, "Silt":9,
    "Loamy coarse sand":10, "Silty clay":11, "Sandy clay loam":12, "Clay":13,
    "Very fine sandy loam":14, "Very fine sand":15, "Coarse sandy loam":16,
    "Coarse sand":17, "Sandy loam":18, "Loamy very fine sand":19, "Fine sand":20,
    "Bedrock":22, "Unweathered bedrock":23, "Weathered bedrock":24,
    "Mucky peat":25, "Peat":26, "Muck":27, "Sand and gravel":28,
    "Highly decomposed plant material":29, "Moderately decomposed plant material":30,
    "Slightly decomposed plant material":31, "Material":32, "Fragmental material":33,
    "Channers":34, "Variable":35, "Unknown":37, "Water":38,
    # Textures without an exact archive entry.
    "Gravel":28, "Sandy clay":13, "Coprogenous earth":27, "Marl":32,
}


def rows(z, table):
    name, = (n for n in z.namelist() if n.endswith('/'+table+'.txt'))
    with z.open(name) as f:
        for row in csv.reader(io.TextIOWrapper(f,encoding='latin1',newline=''),delimiter='|'):
            if len(row)>1:
                yield [v.strip() for v in row]


def map_units(z):
    # STATSGO2 column order validated against the metadata within each package.
    cols = {(r[0],r[2]):int(r[1])-1 for r in rows(z,'mstabcol')}
    required = {('component','comppct_r'):1, ('component','mukey'):107,
                ('component','cokey'):108, ('chorizon','hzdept_r'):6,
                ('chorizon','hzdepb_r'):9, ('chorizon','cokey'):169,
                ('chorizon','chkey'):170, ('corestrictions','resdept_r'):3,
                ('corestrictions','cokey'):11, ('chtexturegrp','chkey'):4,
                ('chtexture','chtgkey'):2}
    if any(cols[key] != value for key,value in required.items()):
        raise ValueError("STATSGO schema changed")
    textures = {r[2]:r[0] or r[1] for r in rows(z,'chtextur')}
    groups = {}
    for row in rows(z,'chtexgrp'):
        text = textures.get(row[5])
        if text and (row[4] not in groups or row[2]=='Yes'):
            groups[row[4]]=text
    restriction = defaultdict(lambda:float("inf"))
    for r in rows(z,'crstrcts'):
        if r[3]:
            restriction[r[11]]=min(restriction[r[11]],float(r[3]))
    top, bottom = {}, defaultdict(float)
    for r in rows(z,'chorizon'):
        c, text = r[169], groups.get(r[170])
        if text and r[6]:
            top[c]=min(top.get(c,(float('inf'),'')),(float(r[6]),text))
        if r[9] and text not in ('Weathered bedrock','Unweathered bedrock'):
            bottom[c]=max(bottom[c],float(r[9]))
    components = defaultdict(list)
    for r in rows(z,'comp'):
        c=r[108]
        text = top[c][1] if c in top else ('Water' if 'water' in r[3].lower() else 'Unknown')
        depth=min(bottom[c],restriction[c]) if bottom[c] else None
        components[int(r[107])].append((float(r[1] or 0),text,depth))
    results={}
    for k, parts in components.items():
        areas=Counter()
        for weight,text,_ in parts:
            areas[text]+=weight
        main=min(areas,key=lambda text:(-areas[text],text))
        valid=[(w,d) for w,_,d in parts if d is not None and w>0]
        # With no profile, use a documented 1.50 m approximation, including water.
        depth=sum(w*d for w,d in valid)/sum(w for w,_ in valid)/100 if valid else 1.5
        results[k]=(main,CODES[main],max(0.85,depth),depth,len(valid),len(parts))
    return results


def build(directory,mask_path):
    with rasterio.open(mask_path) as src:
        mask=src.read(1)==1
        transform,crs=src.transform,src.crs
    keys=np.zeros(mask.shape,dtype='int32')
    units={}
    for rec in json.loads((directory/'sources.json').read_text()):
        path=directory/rec['filename']
        with zipfile.ZipFile(path) as z:
            layer, = (p for p in z.namelist() if p.endswith('.shp'))
            g=gpd.read_file('/vsizip/'+path.resolve().as_posix()+'/'+layer).to_crs(crs)
            data=map_units(z)
            for k,v in data.items():
                if k in units and v != units[k]:
                    raise ValueError(f"conflicting map unit {k}")
                units[k]=v
        print(rec['state'],len(g),'polygons',len(data),'map units',flush=True)
        rasterize(zip(g.geometry,g['MUKEY'].astype(int)),out=keys,transform=transform)
    keys.astype("<i4").tofile(directory/"stat_keys.bin")
    missing=(keys==0)&mask
    n=int(missing.sum())
    maxdist=0.
    if n:
        if not (keys[mask]>0).any():
            raise ValueError('No STATSGO coverage')
        dist,idx=distance_transform_edt(keys==0,return_indices=True)
        maxdist=float(dist[missing].max()*90)
        keys[missing]=keys[tuple(idx[:,missing])]
    classes=np.full(mask.shape,1,dtype='uint8')
    depths=np.full(mask.shape,1.5,dtype='<f4')
    uniq,inv,cts=np.unique(keys[mask],return_inverse=True,return_counts=True)
    classes[mask]=np.array([units[k][1] for k in uniq])[inv]
    depths[mask]=np.array([units[k][2] for k in uniq])[inv]
    assert classes.min()>=1 and classes.max()<=38
    assert np.isfinite(depths).all() and depths.min()>0.75
    with (directory/'crosswalk.csv').open('w',newline='',encoding='utf8') as f:
        writer=csv.writer(f)
        writer.writerow(['mukey','texture','soil_class','depth_m','unclipped_m',
                         'profiles','components','active_cells'])
        for k,c in zip(uniq,cts):
            writer.writerow([k,*units[k],c])
    classes.tofile(directory/'soilclass.bin')
    depths.tofile(directory/'soildepth.bin')
    report={'unmapped_cells_filled_from_nearest':n,'max_fill_distance_m':maxdist,
            'profile_depth_floor_m':0.85,'no_profile_default_m':1.5,
            'depth_quantiles_m':np.quantile(depths[mask],[0,.25,.5,.75,1]).tolist(),
            'cells_per_class':np.bincount(classes[mask],minlength=39).tolist(),
            'map_units':len(uniq)}
    print(report)
    (directory/'qa.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("mask",type=Path)
    args=parser.parse_args()
    build(args.directory,args.mask)

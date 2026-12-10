"""Re-delineate noise scenarios and compare native versus harmonized grids."""
import argparse
from importlib import import_module
import json
import math
from pathlib import Path
import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.windows import Window
from scipy import ndimage as ndi
from shapely.geometry import box

from inventory import ArrayGrid
from sensitivity import SCALES, labels_from, residual, overlap_pairs


def slope(z,res):
    result=np.full_like(z,np.nan)
    x=(z[1:-1,2:]-z[1:-1,:-2])/(2*res[0])
    y=(z[2:,1:-1]-z[:-2,1:-1])/(2*res[1])
    result[1:-1,1:-1]=np.where(np.isfinite(z[1:-1,1:-1]),np.degrees(np.arctan(np.hypot(x,y))),np.nan)
    return result


def metrics(measurement,geom,z,s,affine):
    v=measurement.measure(geom,ArrayGrid(z,affine),ArrayGrid(s,affine))
    fields=('relief_to_ring_m','upper_slope_deg','middle_minus_upper_deg')
    return {k:float(v[k]) for k in fields}


def labels_on(z,res):
    valid=np.isfinite(z)
    return {scale:labels_from(*residual(z,valid,scale,res),res) for scale in SCALES}


def grid_experiment(infos, root, run, out, measurement):
    package=run/'inventory/multitile_footprints.gpkg'
    representatives=gpd.read_file(package,layer='representative_candidates',columns=['tile','object_id'])
    rows,counts=[],[]
    for info in infos:
        tile=info['tile']
        with rasterio.open(info['source_dem']) as native, rasterio.open(info['grid']) as archived:
            z0=native.read(1,masked=True).astype('float32').filled(np.nan)
            if tile=='tile_5-6':
                affine,width,height=archived.transform,archived.width,archived.height
            else:
                affine=from_origin(native.bounds.left,native.bounds.top,8,8)
                width,height=math.ceil((native.bounds.right-native.bounds.left)/8),math.ceil((native.bounds.top-native.bounds.bottom)/8)
            native_z=ArrayGrid(z0,native.transform)
            with WarpedVRT(native,crs=native.crs,transform=affine,width=width,height=height,
                          dtype='float32',nodata=np.nan,resampling=Resampling.bilinear) as vrt:
                z8=vrt.read(1,masked=True).filled(np.nan)
            slope0,slope8=slope(z0,native.res),slope(z8,(8,8))
            cases=representatives.loc[representatives.tile.eq(tile)].to_crs(native.crs)
            # Measurement uses the actual native geometries rather than a round trip from the viewing CRS.
            records=[]
            for scale,path in info['scales'].items():
                source=gpd.read_file(path['vectors'],columns=['region_id']).set_index('region_id')
                ids=cases.object_id.str.startswith(f'{tile}:s{scale}:')
                keys=cases.loc[ids].object_id
                idx=keys.str.rsplit(':',n=1).str[-1].astype(int)
                records.extend(zip(keys,source.loc[idx].geometry))
            for key,geom in records:
                raw=metrics(measurement,geom,native_z.values,slope0,native_z.transform)
                common=metrics(measurement,geom,z8,slope8,affine)
                rows.append(dict(tile=tile,object_id=key,**{f'orig_{k}':v for k,v in raw.items()},
                                 **{f'common_{k}':v for k,v in common.items()}))
            # Native-versus-archive is an end-to-end delineation rerun in the merged domain.
            # The other native-grid baselines were verified in the archived seed run.
            if tile=='tile_5-6':
                for scale, labels in labels_on(z0,native.res).items():
                    counts.append(dict(tile=tile,grid='native',sigma_m=scale,
                                       footprints=int(labels.max()),mapped_km2=(labels>0).sum()*np.prod(native.res)/1e6))
            for scale, labels in labels_on(z8,(8,8)).items():
                counts.append(dict(tile=tile,grid='8m',sigma_m=scale,
                                   footprints=int(labels.max()),mapped_km2=(labels>0).sum()*64/1e6))
        pd.DataFrame(rows).to_csv(out/'grid_metrics.csv',index=False)
        pd.DataFrame(counts).to_csv(out/'grid_counts.csv',index=False)
        print(tile,'grid check',len(records),flush=True)


def noise_experiment(infos,out,measurement,pilot):
    rng=np.random.default_rng(20261116)
    rows=[]
    for info in infos:
        if info['tile'] not in ('tile_3','tile_8'):
            continue
        with rasterio.open(info['grid']) as src:
            # Exact aligned central square and halo, selected solely by DEM extent.
            half=round(4000/src.res[0])
            window=Window(src.width//2-half,src.height//2-half,2*half,2*half)
            affine,res=src.window_transform(window),src.res
            z=src.read(1,window=window,masked=True).astype('float32').filled(np.nan)
            profile=dict(transform=affine)
        valid=np.isfinite(z)
        baseline=labels_from(*residual(z,valid,500,res),res)
        baseline_n=np.bincount(baseline.ravel())
        a=round(2000/res[0]); b=2*half-a
        core=box(*rasterio.windows.bounds(Window(a,a,b-a,b-a),affine))
        sv=slope(z,res)
        references={}
        for region,geom,_,_ in pilot.seed_records(baseline,profile):
            if core.covers(geom):
                stats=metrics(measurement,geom,z,sv,affine)
                if all(np.isfinite(v) for v in stats.values()):
                    references[region]=(geom,stats)
        for amplitude in (1.,2.):
            for replicate in range(1,21):
                displacement=ndi.gaussian_filter(rng.standard_normal(z.shape).astype('float32'),
                                                tuple(16/d for d in res[::-1]),mode='reflect')
                displacement*=amplitude/displacement[valid].std()
                perturbed=z+displacement
                new=labels_from(*residual(perturbed,valid,500,res),res)
                new_n=np.bincount(new.ravel())
                i,j,n=overlap_pairs(baseline,new,len(new_n)-1)
                iou=n/(baseline_n[i]+new_n[j]-n)
                best={}
                for x,y,u in zip(i,j,iou):
                    if x in references and u>best.get(x,(0,0))[1]:
                        best[x]=(y,u)
                new_shapes={rid:g for rid,g,_,_ in pilot.seed_records(new,profile)}
                sn=slope(perturbed,res)
                for rid,(geom,v) in references.items():
                    match,iou=best.get(rid,(0,0.))
                    record=dict(tile=info['tile'],sigma_z_m=amplitude,replicate=replicate,
                                baseline_id=rid,iou=iou,**{'base_'+k:a for k,a in v.items()})
                    fixed=metrics(measurement,geom,perturbed,sn,affine)
                    record.update({f'fixed_{k}':val for k,val in fixed.items()})
                    if iou>=.5:
                        variable=metrics(measurement,new_shapes[match],perturbed,sn,affine)
                        record.update({f'matched_{k}':val for k,val in variable.items()})
                    rows.append(record)
            pd.DataFrame(rows).to_csv(out/'noise.csv',index=False)
            print(info['tile'],'noise',amplitude,'m',len(references),'reference bodies',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('noise','grid'))
    for name in ('root','run','out'):
        p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'methods'))
    measurement=import_module('10_characterize_multitile')
    pilot=import_module('03_run_geometry_pilot')
    report=json.loads((a.run/'delineations/delineation_report.json').read_text(encoding='utf-8'))
    infos=[i for i in report['tiles'] if i['status']=='complete']
    if a.mode=='noise':
        noise_experiment(infos,a.out,measurement,pilot)
    else:
        grid_experiment(infos,a.root,a.run,a.out,measurement)


if __name__=='__main__':
    main()

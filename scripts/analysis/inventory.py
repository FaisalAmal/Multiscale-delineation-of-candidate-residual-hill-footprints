"""Characterize all archived scale alternatives and evidence-independent groups."""
import argparse
import json
from pathlib import Path
from importlib import import_module
import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling
from rasterio.windows import transform
from shapely import minimum_rotated_rectangle, get_coordinates


class ArrayGrid:
    """In-memory access for the archived footprint measurement function."""
    def __init__(self, values, affine):
        self.values, self.transform = values, affine
        self.height, self.width = values.shape
        self.scales, self.offsets = (1.,), (0.,)

    def read(self, band, window, masked):
        return np.ma.masked_invalid(self.values[window.toslices()])

    def window_transform(self, window):
        return transform(window, self.transform)


def read_tiles(root, info):
    with rasterio.open(info['grid']) as grid, rasterio.open(info['source_dem']) as source:
        settings = dict(crs=grid.crs, transform=grid.transform, width=grid.width, height=grid.height,
                        nodata=np.nan, dtype='float32')
        if (source.transform,source.shape,source.crs)==(grid.transform,grid.shape,grid.crs):
            z=source.read(1,masked=True).astype('float32').filled(np.nan)
        else:
            with WarpedVRT(source, **settings, resampling=Resampling.bilinear) as vrt:
                z=vrt.read(1,masked=True).filled(np.nan)
        with rasterio.open(root/'01_data/prepared/terrain'/info['tile']/'slope.tif') as src:
            assert (src.transform,src.shape,src.crs)==(grid.transform,grid.shape,grid.crs)
            s=src.read(1,masked=True).astype('float32').filled(np.nan)
        return ArrayGrid(z,grid.transform),ArrayGrid(s,grid.transform)


def eligible_selection(frame, links):
    """Apply archived match/support/rank rules with evidence removed as an eligibility condition."""
    grouped=frame.groupby('group_id',sort=False)
    sizes=grouped.size()
    distinct=grouped.sigma_m.nunique()
    edge_counts=links.groupby('group_id').size().reindex(sizes.index,fill_value=0)
    reciprocal=(links[['fraction_a','fraction_b']].min(axis=1)>=.5).groupby(links.group_id).all().reindex(sizes.index,fill_value=True)
    shape_ok=(sizes==distinct)&(edge_counts==sizes*(sizes-1)//2)&reciprocal
    ranges=(frame.manual_object_class.eq('mountain_range')|frame.provisional_range_flag).groupby(frame.group_id).any()
    candidates=frame.loc[frame.group_id.isin(shape_ok.index[shape_ok & ~ranges]) & frame.full_support_frac.ge(.95)
                         & ~frame.work_edge.astype(bool)&frame.terrain_measured].copy()
    incidence=pd.concat([links.set_index(k).iou for k in ('object_a','object_b')])
    scores=incidence.groupby(level=0).mean()
    frame['scale_links_count']=frame.object_id.map(incidence.groupby(level=0).size()).fillna(0).astype(int)
    frame['mean_link_iou']=frame.object_id.map(scores)
    frame['scales_in_group']=frame.group_id.map(distinct)
    frame['split_merge_group']=frame.group_id.map(sizes.ne(distinct))
    frame['boundary_disagreement_group']=frame.group_id.map(~shape_ok & sizes.eq(distinct))
    frame['group_has_association']=frame.group_id.map(grouped.evidence_associated.any())
    candidates['iou']=candidates.object_id.map(scores).fillna(0)
    candidates['from500']=(candidates.sigma_m-500).abs()
    chosen=candidates.sort_values(['iou','from500','sigma_m','region_id'],ascending=[False,True,True,True]).drop_duplicates('group_id')
    frame['independent_representative']=frame.object_id.isin(chosen.object_id)
    return frame


def metrics_tile(root, run, info, measurement, release):
    tile=info['tile']
    folder=run/'inventory'/tile
    saved=pd.read_csv(folder/'candidate_index.csv')
    fields=['object_id','group_id','sigma_m','region_id','area_m2','full_support_frac','work_edge',
            'manual_object_class','provisional_range_flag','representative','evidence_associated',
            'collars_record_count','collars_unique_xy_count','resources_union_overlap_m2','mined_union_overlap_m2',
            'resources_available','mined_available']
    frame=saved[fields].copy()
    z,s=read_tiles(root,info)
    result=[]
    public=[]
    for sigma, spec in info['scales'].items():
        shapes=gpd.read_file(spec['vectors'],layer='seed_regions',columns=['region_id']).set_index('region_id')
        subset=frame.loc[frame.sigma_m.eq(int(sigma))]
        assert len(shapes)==len(subset)
        geometries=shapes.loc[subset.region_id].geometry
        assert np.allclose(geometries.area,subset.area_m2,rtol=0,atol=.01)
        for obj, geom in zip(subset.object_id,geometries):
            stats=measurement.measure(geom,z,s)
            coords=get_coordinates(minimum_rotated_rectangle(geom))
            sides=np.linalg.norm(np.diff(coords[:5],axis=0),axis=1)
            stats.update(object_id=obj,compactness=4*np.pi*geom.area/geom.length**2,
                         elongation=float(sides.max()/sides.min()),solidity=geom.area/geom.convex_hull.area)
            result.append(stats)
        public.append(gpd.GeoDataFrame({'object_id':subset.object_id.to_numpy(),'tile':tile,'sigma_m':int(sigma)},
                                       geometry=geometries.to_numpy(),crs=geometries.crs).to_crs(4326))
    frame=frame.merge(pd.DataFrame(result),on='object_id',validate='one_to_one')
    old=saved.set_index('object_id')
    measured=frame.loc[frame.representative]
    for column in ('relief_to_ring_m','upper_slope_deg','middle_minus_upper_deg','upper_gentle_pct'):
        original=old.loc[measured.object_id,column].to_numpy()
        delta=np.max(np.abs(measured[column].to_numpy()-original),initial=0)
        assert delta<=1e-5, (tile,column,delta)
    frame['tile']=tile
    for kind in ('resources','mined'):
        frame[kind+'_fraction']=frame[kind+'_union_overlap_m2']/frame.area_m2
    links=pd.read_csv(folder/'scale_links.csv')
    frame=eligible_selection(frame,links)
    known=frame.collars_record_count.fillna(0).gt(0)
    area=frame[['resources_union_overlap_m2','mined_union_overlap_m2']].fillna(0).max(axis=1)
    cell_area=np.prod(info['res_m'])
    frame['assoc_one_cell']=known|area.ge(cell_area)
    frame['assoc_one_pct']=known|((frame[['resources_fraction','mined_fraction']].fillna(0).ge(.01)) &
                                  (frame[['resources_union_overlap_m2','mined_union_overlap_m2']].set_axis(['resources_fraction','mined_fraction'],axis=1).fillna(0).ge(cell_area))).any(axis=1)
    assert (frame.assoc_one_pct<=frame.assoc_one_cell).all() and (frame.assoc_one_cell<=frame.evidence_associated).all()
    public=gpd.GeoDataFrame(pd.concat(public,ignore_index=True),crs=4326)
    public.to_file(release/'footprints.gpkg',layer=tile.replace('-','_'),driver='GPKG',engine='pyogrio')
    return frame.drop(columns='context_relief_1km_m')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','run','out','release'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--resume',action='store_true',help='Reuse completed tile tables from the same run')
    a=p.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'methods'))
    measurement=import_module('10_characterize_multitile')
    report=json.loads((a.run/'delineations/delineation_report.json').read_text(encoding='utf-8'))
    frames=[]
    a.out.mkdir(parents=True,exist_ok=True)
    a.release.mkdir(parents=True,exist_ok=True)
    for info in report['tiles']:
        if info['status']=='complete':
            path=a.out/(info['tile']+'_metrics.csv')
            if a.resume and path.is_file():
                frame=pd.read_csv(path)
            else:
                frame=metrics_tile(a.root,a.run,info,measurement,a.release)
                frame.to_csv(path,index=False)
            frames.append(frame)
            print(info['tile'],len(frame),int(frame.terrain_measured.sum()),int(frame.independent_representative.sum()),flush=True)
    table=pd.concat(frames,ignore_index=True)
    assert len(table)==35111 and table.object_id.is_unique
    assert (table.representative.sum(),table.evidence_associated.sum())==(772,4370)
    table.to_csv(a.out/'all_footprint_metrics_private.csv.gz',index=False)
    keep=['object_id','tile','sigma_m','group_id','area_km2','compactness','elongation','solidity','full_support_frac',
          'work_edge','terrain_measured','relief_to_ring_m','upper_slope_deg','middle_slope_deg','middle_minus_upper_deg',
          'upper_gentle_pct','valid_foot_fraction','valid_ring_fraction','upper_cells','middle_cells',
          'scales_in_group','scale_links_count','mean_link_iou','split_merge_group','boundary_disagreement_group',
          'independent_representative']
    table[keep].to_csv(a.release/'footprint_measurements.csv.gz',index=False)


if __name__=='__main__':
    main()

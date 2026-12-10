"""Create publication tables and distribution plots from the completed checks."""
import argparse
import json
from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rasterio.transform import rowcol

from inventory import read_tiles

METRICS={'relief_to_ring_m':'Relief above 250 m ring (m)',
         'upper_slope_deg':'Upper-zone median slope (°)',
         'middle_minus_upper_deg':'Middle minus upper slope (°)',
         'upper_gentle_pct':'Upper-zone cells at ≤5° (%)',
         'area_ha':'Footprint area (ha)','compactness':'Compactness',
         'elongation':'Elongation','solidity':'Solidity'}


def tag(tile):
    return tile.replace('tile_','Tile ').replace('5-6','5–6')


def quantiles(frame,groups,cols):
    rows=[]
    for key,group in frame.groupby(groups,observed=True,dropna=False):
        row=dict(zip(groups,key if isinstance(key,tuple) else (key,)))
        row.update(n=len(group),measured=int(group.terrain_measured.sum()))
        for k in cols:
            d=group[k].dropna()
            row.update({f'{k}_{label}':d.quantile(q) for label,q in [('p10',.10),('q1',.25),('median',.50),('q3',.75),('p90',.90)]})
        row['positive_delta']=int((group.middle_minus_upper_deg>0).sum())
        rows.append(row)
    return pd.DataFrame(rows)


def cliffs(a,b):
    b=np.sort(b)
    lo=np.searchsorted(b,a,side='left')
    hi=np.searchsorted(b,a,side='right')
    return float((lo+hi-len(b)).sum()/(len(a)*len(b)))


def effect_table(frame):
    rng=np.random.default_rng(20261116)
    rows=[]
    for tile,group in frame.loc[frame.independent_representative].groupby('tile'):
        for metric in METRICS:
            a=group.loc[group.evidence_associated,metric].dropna().to_numpy()
            b=group.loc[~group.group_has_association,metric].dropna().to_numpy()
            if min(len(a),len(b))==0:
                continue
            draws=[cliffs(rng.choice(a,len(a)),rng.choice(b,len(b))) for _ in range(999)]
            lo,hi=np.quantile(draws,[.025,.975])
            rows.append(dict(tile=tile,metric=metric,n_associated=len(a),n_no_association=len(b),
                             median_associated=np.median(a),median_no_association=np.median(b),
                             cliffs_delta=cliffs(a,b),ci_low=lo,ci_high=hi))
    return pd.DataFrame(rows)


def make_ecdf(frame,fields,out,title):
    fig,axes=plt.subplots(2,2,figsize=(10.2,6),layout='constrained')
    for ax,metric in zip(axes.ravel(),fields):
        for scale,color in zip((250,500,1000),('#007e87','#574e9d','#ac502b')):
            subset=frame.loc[frame.sigma_m.eq(scale)]
            for associated,style in [(False,'--'),(True,'-')]:
                v=np.sort(subset.loc[subset.evidence_associated.eq(associated),metric].dropna())
                if len(v):
                    ax.step(v,np.arange(1,len(v)+1)/len(v),where='post',ls=style,color=color,lw=1.35)
        ax.set(xlabel=METRICS[metric],ylabel='Cumulative fraction',ylim=(0,1.01))
        ax.grid(alpha=.18)
        if metric in ('area_ha','elongation'):
            ax.set_xscale('log')
        if metric=='relief_to_ring_m':
            ax.set_xscale('symlog',linthresh=30)
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([0],[0],c=c,label=l) for c,l in zip(('#007e87','#574e9d','#ac502b'),('250 m','500 m','1,000 m'))]+[
        Line2D([0],[0],c='#363636',label='Evidence-associated'),Line2D([0],[0],c='#363636',ls='--',label='No recorded intersection')],
        loc='outside lower center',ncol=5,frameon=False,fontsize=8)
    fig.suptitle(title,fontsize=13,fontweight='bold')
    fig.savefig(out,dpi=310,facecolor='white')
    plt.close(fig)


def capture(run,root):
    report=json.loads((run/'inventory/inventory_report.json').read_text(encoding='utf-8'))
    snapshot=next(i['snapshot'] for i in report['input_snapshots'] if Path(i['source']).name=='collars.gpkg')
    tiles=json.loads((run/'delineations/delineation_report.json').read_text(encoding='utf-8'))['tiles']
    rows=[]
    import rasterio
    for item in tiles:
        if item['status']!='complete':
            continue
        tile=item['tile']
        z,_=read_tiles(root,item)
        valid=np.isfinite(z.values)
        del z
        with rasterio.open(item['grid']) as grid:
            crs,affine=grid.crs,grid.transform
        locations=gpd.read_file(snapshot,layer=tile,columns=[]).to_crs(crs).geometry
        xy=np.array(list(set(zip(locations.x,locations.y))))
        ri,ci=map(np.asarray,rowcol(affine,xy[:,0],xy[:,1]))
        good=(ri>=0)&(ri<valid.shape[0])&(ci>=0)&(ci<valid.shape[1])
        keep=good.copy()
        keep[good]=valid[ri[good],ci[good]]
        denominator=set(map(tuple,xy[keep]))
        links=pd.read_csv(run/'inventory'/tile/'evidence_links.csv',float_precision='round_trip').query("predicate == 'covered_point'")
        union=np.zeros(valid.shape,dtype=bool)
        for sigma in ('250','500','1000','union'):
            if sigma!='union':
                with rasterio.open(item['scales'][sigma]['labels']) as ds:
                    present=ds.read(1)>0
                union |= present
                covered=links.loc[links.object_id.str.startswith(f'{tile}:s{sigma}:')]
            else:
                present=union
                covered=links
            n=len(denominator.intersection(zip(covered.point_x,covered.point_y)))
            a=(present&valid).sum()/valid.sum()
            p=n/len(denominator)
            rows.append(dict(tile=tile,scale=sigma,eligible_distinct_collars=len(denominator),covered_distinct_collars=n,
                             mapped_area_pct=100*a,covered_collar_pct=100*p,area_normalized_ratio=p/a))
    return pd.DataFrame(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','run','work','release','figures'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--coverage', type=Path, help='Reuse collar coverage computed from the same completed run')
    a=p.parse_args()
    frame=pd.read_csv(a.work/'all_footprint_metrics_private.csv.gz')
    frame['area_ha']=frame.area_m2/10000
    frame['association']=np.where(frame.evidence_associated,'Associated','No recorded intersection')
    frame['area_band_ha']=pd.cut(frame.area_ha,[0,2,5,10,20,np.inf],right=False,labels=['1–<2','2–<5','5–<10','10–<20','20+'])
    frame['has_collar']=frame.collars_record_count.fillna(0).gt(0)
    reports={
        'descriptors_by_tile_scale_evidence':quantiles(frame,['tile','sigma_m','association'],METRICS),
        'descriptors_by_scale_evidence':quantiles(frame,['sigma_m','association'],METRICS),
        'descriptors_by_scale':quantiles(frame,['sigma_m'],METRICS),
        'representatives_by_tile':quantiles(frame.loc[frame.representative],['tile'],METRICS),
        'representative_effect_sizes':effect_table(frame),
        'collar_intersection_by_size':frame.groupby(['tile','sigma_m','area_band_ha'],observed=True).has_collar.agg(footprints='size',intersecting='sum').reset_index(),
        'collar_and_area_coverage':pd.read_csv(a.coverage) if a.coverage else capture(a.run,a.root),
        'cross_scale_stability':frame.groupby(['tile','scales_in_group','split_merge_group','boundary_disagreement_group'],observed=True).agg(
            footprints=('object_id','size'),groups=('group_id','nunique'),median_link_iou=('mean_link_iou','median')).reset_index()}
    thresh=[]
    for tile,f in frame.groupby('tile'):
        for col in ('evidence_associated','assoc_one_cell','assoc_one_pct'):
            eligible=f.loc[f[col]]
            thresh.append(dict(tile=tile,rule=col,associated=len(eligible),groups=eligible.group_id.nunique(),
                               retained_baseline_representatives=int(eligible.representative.sum())))
    reports['evidence_threshold_sensitivity']=pd.DataFrame(thresh)
    sizes=reports['collar_intersection_by_size']
    sizes['intersecting_pct']=100*sizes.intersecting/sizes.footprints
    for name,data in reports.items():
        data.to_csv(a.release/(name+'.csv'),index=False)
    # Read-only structure and evidence summaries are kept separate from private per-feature joins.
    make_ecdf(frame,list(METRICS)[:4],a.figures/'descriptor_distributions.png','Object-level terrain descriptors by scale and evidence status')
    make_ecdf(frame,list(METRICS)[4:],a.figures/'shape_distributions.png','Footprint size and shape by scale and evidence status')


if __name__=='__main__':
    main()

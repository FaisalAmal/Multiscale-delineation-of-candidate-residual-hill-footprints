"""One-factor delineation sensitivity, including footprint recovery and graph grouping."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

SCALES = (250, 500, 1000)
CONNECTIVITY = np.ones((3, 3))


def residual(z, valid, sigma, res):
    px = tuple(sigma / d for d in res[::-1])
    weight = ndi.gaussian_filter(valid.astype('float32'), px, mode='constant', cval=0, truncate=3)
    background = ndi.gaussian_filter(np.where(valid,z,0), px, mode='constant', cval=0, truncate=3)
    np.divide(background,weight,out=background,where=weight>0)
    return z-background, weight


def labels_from(residual_grid, weight, res, relief=5, area=10000, support=.8):
    raw,_=ndi.label((residual_grid>=relief)&(weight>=support),structure=CONNECTIVITY)
    select=np.bincount(raw.ravel())>=np.ceil(area/np.prod(res))
    select[0]=False
    return ndi.label(select[raw],structure=CONNECTIVITY)[0]


def overlap_pairs(a,b,bmax):
    counts=Counter()
    stride=bmax+1
    for row in range(0,a.shape[0],256):
        x,y=a[row:row+256],b[row:row+256]
        valid=(x>0)&(y>0)
        code,count=np.unique(x[valid].astype('int64')*stride+y[valid],return_counts=True)
        counts.update(dict(zip(code.tolist(),count.tolist())))
    code=np.fromiter(counts,dtype='int64')
    return code//stride,code%stride,np.fromiter(counts.values(),dtype='int64')


def best_overlap(a,b,an,bn):
    i,j,n=overlap_pairs(a,b,len(bn)-1)
    result=np.zeros(len(an))
    np.maximum.at(result,i,n/(an[i]+bn[j]-n))
    return result[1:]


def graph_stats(labels,sizes,threshold,pair_cache=None):
    scales=list(labels)
    if pair_cache is None:
        pair_cache={(a,b):overlap_pairs(labels[a],labels[b],len(sizes[b])-1) for a,b in combinations(scales,2)}
    count={s:len(sizes[s])-1 for s in scales}
    offset={s:sum(count[t] for t in scales[:i])-1 for i,s in enumerate(scales)}
    xs,ys,reciprocal=[],[],[]
    for a,b in combinations(scales,2):
        i,j,n=pair_cache[a,b]
        fa,fb=n/sizes[a][i],n/sizes[b][j]
        keep=np.maximum(fa,fb)>=threshold
        xs.extend(i[keep]+offset[a]); ys.extend(j[keep]+offset[b])
        reciprocal.extend(np.minimum(fa[keep],fb[keep])>=threshold)
    x,y=np.asarray(xs,dtype=int),np.asarray(ys,dtype=int)
    nodes=sum(count.values())
    graph=coo_matrix((np.ones(len(x)),(x,y)),shape=(nodes,nodes)).tocsr()
    groups,group=connected_components(graph,directed=False)
    n=np.bincount(group,minlength=groups)
    edges=np.bincount(group[x],minlength=groups)
    bad=np.bincount(group[x[~np.asarray(reciprocal,dtype=bool)]],minlength=groups)>0
    distinct=np.zeros(groups,dtype=int)
    for s in scales:
        start=offset[s]+1
        distinct[np.unique(group[start:start+count[s]])]+=1
    consistent=(distinct==n)&(edges==n*(n-1)//2)&~bad
    return groups,int(consistent.sum()),int((~consistent).sum())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--report',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    info=json.loads(args.report.read_text(encoding='utf-8'))['tiles']
    results=[]
    variants=[('baseline',{}),('relief_3',{'relief':3}),('relief_8',{'relief':8}),('relief_10',{'relief':10}),
              ('area_0.5ha',{'area':5000}),('area_2ha',{'area':20000}),('area_5ha',{'area':50000}),
              ('support_0.7',{'support':.7}),('support_0.9',{'support':.9}),
              ('overlap_0.3',{}),('overlap_0.7',{}),('omit_250',{}),('omit_1000',{})]
    for tile in (entry for entry in info if entry['tile'] in ('tile_3','tile_8')):
        with rasterio.open(tile['grid']) as ds:
            z=ds.read(1,masked=True).astype('float32').filled(np.nan)
            res=ds.res
        valid=np.isfinite(z)
        components={s:residual(z,valid,s,res) for s in SCALES}
        base={s:labels_from(*components[s],res) for s in SCALES}
        sizes={s:np.bincount(base[s].ravel()) for s in SCALES}
        for s in SCALES:
            with rasterio.open(tile['scales'][str(s)]['labels']) as ds:
                assert np.array_equal(np.maximum(ds.read(1),0),base[s]),(tile['tile'],s)
        pair_cache={(a,b):overlap_pairs(base[a],base[b],len(sizes[b])-1) for a,b in combinations(SCALES,2)}
        for name, settings in variants:
            scales=[s for s in SCALES if name!=f'omit_{s}']
            labels={s:labels_from(*components[s],res,**settings) if settings else base[s] for s in scales}
            count={s:np.bincount(a.ravel()) if settings else sizes[s] for s,a in labels.items()}
            graph_threshold=float(name.removeprefix('overlap_')) if name.startswith('overlap_') else .5
            n,compatible,unresolved=graph_stats(labels,count,graph_threshold,None if settings else pair_cache)
            cell=np.prod(res)
            mapped=np.logical_or.reduce([a>0 for a in labels.values()]).sum()*cell/1e6
            recovery=np.concatenate([best_overlap(base[s],labels[s],sizes[s],count[s]) if settings else np.ones(len(sizes[s])-1) for s in scales])
            results.append(dict(tile=tile['tile'],variant=name,scales='+'.join(map(str,scales)),
                                footprints=sum(len(a)-1 for a in count.values()),union_km2=mapped,
                                median_footprint_ha=np.median(np.concatenate([a[1:] for a in count.values()]))*cell/10000,
                                graph_groups=n,graph_compatible=compatible,graph_unresolved=unresolved,
                                baseline_at_retained_scales=len(recovery),recovered_50=int((recovery>=.5).sum()),
                                recovery_pct=100*(recovery>=.5).mean()))
            pd.DataFrame(results).to_csv(args.out,index=False)
            print(tile['tile'],name,results[-1]['footprints'],round(results[-1]['recovery_pct'],1),flush=True)


if __name__=='__main__':
    main()

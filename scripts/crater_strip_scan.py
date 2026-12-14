"""Full 4 m C strip, annular peak proposals with terrain detrending."""
from pathlib import Path
import numpy as np
import rasterio
from scipy.ndimage import uniform_filter,maximum_filter,map_coordinates,distance_transform_edt
import csv,json

folder=Path('outputs/formal_abc_20261203/safety.P9e6PS/results/C')
out=Path('outputs/geometry/crater_strip')
out.mkdir(exist_ok=True,parents=True)
angle=np.arange(36)*np.pi/18
unit=np.c_[np.sin(angle),np.cos(angle)]


def terrain():
    with rasterio.open(folder/'dem_4m.tif') as ds:
        z=ds.read(1,masked=True).filled(np.nan)
        t=ds.transform
        with rasterio.open(folder/'gross_4m.tif') as mask:
            assert ds.transform==mask.transform and ds.crs==mask.crs
            z[mask.read(1)!=0]=np.nan
    return z,t


def fit(z,p,r):
    d=np.linspace(0,1.65,50)
    first=p.copy()
    for _ in range(3):
        xy=unit[:,None,:]*d[None,:,None]*r
        h=map_coordinates(z,(xy+p).transpose(2,0,1),order=1,cval=np.nan)
        if not np.isfinite(h).all():
            return
        gradient=2*(h[:,-8:].mean(axis=1)@unit)/36/(r*d[-8:].mean())
        v=h-xy@gradient
        idx=v[:,18:40].argmax(axis=1)+18
        rad=d[idx]*r
        med=np.median(rad)
        p=p+np.clip(rad-med,-.25*r,.25*r)@unit/18
        r=med
        if not 5<=r<80 or np.linalg.norm(p-first)>.6*r:
            return
    err=np.median(abs(rad-med))/r
    depth=np.median(v[:,25:35],axis=1)-np.median(v[:,:8],axis=1)
    if err>.16 or ((idx==18)|(idx==39)).sum()>9 or (depth>1).sum()<30 or np.median(depth)<2:
        return
    return *p,r,np.median(depth),err,np.std(depth)/np.median(depth)


if __name__=='__main__':
    z,t=terrain()
    valid=np.isfinite(z)
    dist=distance_transform_edt(valid)
    data=np.nan_to_num(z)
    proposals=[]
    count=0
    for r in [6,9,14,21,32,48,68]:
        score=uniform_filter(data,2*r+1)-uniform_filter(data,2*round(.25*r)+1)
        score[dist<1.72*r]=0
        seeds=np.argwhere((score==maximum_filter(score,r+1))&(score>max(1,.05*r)))
        count+=len(seeds)
        for p in seeds:
            result=fit(z,p.astype(float),r)
            if result:
                proposals.append(result)
        print(r,len(seeds),len(proposals),flush=True)
    kept=[]
    for a in sorted(proposals,key=lambda q:q[4]+.3*q[5]):
        if any((a[0]-k[0])**2+(a[1]-k[1])**2<max(a[2],k[2])**2 for k in kept):
            continue
        kept.append(a)
    with (out/'terrain.csv').open('w',newline='') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow('id,x,y,D,depth,scatter,asymmetry'.split(','))
        for i,(a,b,r,h,e,s) in enumerate(kept):
            w.writerow([i+1,*(t*(b+.5,a+.5)),8*r,h,e,s])
    print(count,len(kept),valid.sum()*16e-6)
    (out/'coverage.json').write_text(json.dumps(dict(seeds=count,proposals=len(proposals),
        candidates=len(kept),valid_km2=float(valid.sum()*16e-6),
        search_km2={str(r):float((dist>=1.72*r).sum()*16e-6) for r in [6,9,14,21,32,48,68]})))

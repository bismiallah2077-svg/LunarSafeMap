from pathlib import Path
import os,sys,subprocess,shutil,concurrent.futures as cf,re
asp=Path.home()/'miniconda3/envs/asp'
env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'),PATH=str(asp/'bin')+':'+os.environ['PATH'],LC_ALL='C.UTF-8')
src=Path('data/interim/impact/MIDAS-20130911')
a=Path('outputs/geometry/impact_camera_04B2_v1')
ids=['M1119014742LE','M1149637354LE']
import rasterio as rio,numpy as np
b=Path('outputs/geometry/impact_midas_v1')
import json,csv
from scipy.ndimage import gaussian_filter
f=json.loads((b/'fit.json').read_text())
with rio.open(b/'aligned.tif') as d: l=d.read(3)
with rio.open(b/'change.tif') as d:m=d.read(2)
yy,xx=np.indices(l.shape,dtype='f4')
x,y=f['col'],f['row']
r=np.hypot(xx-x,yy-y)
az=np.degrees(np.arctan2(xx-x,y-yy))%360
assert (np.nansum(m[r<600]==1),np.nansum(m[r<600]==-1))==(467051,6503)
g=gaussian_filter(np.nan_to_num(l),3)
rows=[]
for lo,hi in [(1100,1450),(1200,1450),(1300,1450)]:
 bg=(r>=lo)&(r<hi)
 v=g-np.median(g[bg])
 for q in (98,99,99.5):
  t=np.percentile(abs(v[bg]),q)
  hit=abs(v)>t
  n=np.bincount((r/25).astype(int).ravel())
  k=np.bincount((r[hit]/25).astype(int))
  frac=k[:44]/n[:44]
  reach=next((25*i for i in range(1,43) if (frac[i:i+2]<.05).all()),1100)
  a1=(r>=f['diameter']/2)&(r<1100)
  pos=int((a1&(v>t)).sum());neg=int((a1&(v< -t)).sum())
  d=dict(bg_inner=lo,q=q,threshold=float(t),bright=pos,dark=neg,excess=int(round(pos+neg-a1.sum()*hit[bg].mean())),reach=reach)
  for j in (90,270):
   sel=(abs(az-j)<22.5)
   d[str(j)]=int((sel&(r<600)&(r>=f['diameter']/2)&hit).sum())
  rows.append(d);print(d)
with (b/'extent.csv').open('x') as s:
 w=csv.DictWriter(s,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('geometry',np.load(b/'params.npz')['coef'])
print(Path('docs/impact_progress_CN.md').read_text()[:1080])

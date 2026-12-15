from pathlib import Path
import csv,json,numpy as np,rasterio as rio
src=Path('outputs/geometry/impact_midas_v1')
out=Path('outputs/geometry/impact_midas_intensity_05B_v3')
f=json.loads((src/'fit.json').read_text())
with rio.open(src/'change.tif') as ds:g=ds.read(1)
y,x=np.indices(g.shape,dtype=float)
x-=f['col'];y-=f['row']
r=np.hypot(x,y)
az=np.degrees(np.arctan2(x,-y))%360
rows=[]
for a in range(0,360,45):
 s=((az-a+22.5)%360<45)
 v=g[s&(r>=f['diameter']/2)&(r<600)]
 for lo in [1100,1200,1300]:
  u=g[s&(r>=lo)&(r<1450)]
  off=np.median(u)
  t=np.percentile(abs(u-off),99)
  z=dict(az=a,lo=lo,n=len(v),bg_n=len(u),offset=off,threshold=t,centered_mean=abs(v-off).mean(),excess_mean=abs(v-off).mean()-abs(u-off).mean(),local_fraction=(abs(v-off)>t).mean())
  rows.append(z)
  if a in (90,270):print(*z.values())
with (out/'sector_background.csv').open('x') as fh:
 w=csv.DictWriter(fh,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

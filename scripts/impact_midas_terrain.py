from pathlib import Path
import requests,re,concurrent.futures as cf,json,sys,subprocess
b=Path('outputs/geometry/impact_05DE_v1')
raw=Path('data/raw/impact/05DE')
site='https://data.lroc.im-ldi.com'

keys=['NAC_DTM_SEPTIMPACT_E172S3396','NAC_PHO_E207N3357_M183689789L','NAC_PHO_E207N3357_M1129645568L']
import numpy as np
from scipy.ndimage import gaussian_filter as gf,uniform_filter,map_coordinates
import csv
def load(k):
 a=np.load(raw/(k+'.npz'))
 return a['data'],float(a['x']),float(a['y'])
def save(name,rows):
 with (b/name).open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
import rasterio as rio
src=b.parent/'impact_midas_05C_v1/run01'
with rio.open(src/'stack.tif') as ds:I=ds.read()
z,x0,y0=load(keys[0]);z=z[0]
y,x=np.indices(I.shape[1:],dtype='f4');x-=799.92273;y-=800.42934
r=np.hypot(x,y);az=np.degrees(np.arctan2(x,-y))%360
bg=(r>=650)&(r<760)
# March 2013 and March 2014 ISIS ground azimuth, other dates from subsolar coordinates.
def sun(lat,lon):
 phi,d,h=np.deg2rad([-17.167,lat,lon-339.599])
 e=np.cos(d)*np.sin(h);n=np.sin(d)*np.cos(phi)-np.cos(d)*np.sin(phi)*np.cos(h)
 return np.degrees(np.arctan2(e,n))%360,np.degrees(np.arcsin(np.hypot(e,n)))
geom=[sun(1.53,341.79),(41.99697,23.952),(40.6341,23.30779),sun(1.26,336.54)]
print(geom)
L=np.array([gf(np.log(np.clip(np.nan_to_num(a,nan=.06),.001,1)),3) for a in I])
rows=[];terrain=[]
for sigma in [1,2]:
 zz=gf(z[200:700,1170:1690],sigma)
 assert np.isfinite(zz).all() and zz.min()>-5000
 dr,dc=np.gradient(zz,5)
 for dx,dy in [(0,0),(-30,0),(30,0),(0,-30),(0,30),(-31,-53)]:
  coords=[y0-200+(y-52.57-dy)/5,x0-1170+(x-31.08-dx)/5]
  H,V,Z=[map_coordinates(a,coords,order=1) for a in [dc,-dr,zz]]
  slope=np.degrees(np.arctan(np.hypot(H,V)))
  F=[]
  for angle,inc in geom:
   A,J=np.deg2rad([angle,inc])
   mu=(np.cos(J)-np.sin(J)*(H*np.sin(A)+V*np.cos(A)))/np.sqrt(1+H*H+V*V)
   assert (mu[r<780]>.1).all()
   F.append(gf(np.log(mu).astype('f4'),3))
  for a in [270,90]:
   m=(r>=100)&(r<600)&(abs(az-a)<22.5)
   terrain.append(dict(sigma_m=5*sigma,dx=dx,dy=dy,az=a,n=m.sum(),height_m=Z[m].mean(),slope_deg=slope[m].mean()))
  for i,j in [(0,1),(1,2),(0,3),(2,3),(0,2),(1,3)]:
   diff=L[j]-L[i];pred=F[j]-F[i]
   d=dict(pair=['2010','2013','2014','2022'][i]+'-'+['2010','2013','2014','2022'][j],sigma_m=5*sigma,dx=dx,dy=dy)
   for name,v in [('raw',diff),('corrected',diff-pred)]:
    v=v-np.median(v[bg])
    west,east=[v[(r>=100)&(r<600)&(abs(az-a)<22.5)] for a in [270,90]]
    d[name+'_ratio']=np.abs(west).mean()/np.abs(east).mean()
    d[name+'_gap']=west.mean()-east.mean()
    d[name+'_mean']=(np.abs(west).mean()+np.abs(east).mean())/2
   rows.append(d)
save('terrain.csv',terrain);save('correction.csv',rows)
print(terrain[:2])
for d in rows[:6]:
 print(d['pair'],*[round(float(v),6) for v in list(d.values())[4:]],'range',min(t['corrected_ratio'] for t in rows if t['pair']==d['pair']),max(t['corrected_ratio'] for t in rows if t['pair']==d['pair']))

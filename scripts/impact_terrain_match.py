from pathlib import Path
import numpy as np,pandas as pd,rasterio as rio
from scipy.ndimage import gaussian_filter as gf,map_coordinates
dest=Path('outputs/geometry/impact_07_v1')
dest.mkdir(exist_ok=False)
raw=Path('data/raw/impact/05DE')
def load(k):
 a=np.load(raw/(k+'.npz'))
 return a['data'],float(a['x']),float(a['y'])
keys=['NAC_DTM_SEPTIMPACT_E172S3396']
b=dest
src=dest.parent/'impact_midas_05C_v1/run01'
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
  valid=np.all(np.isfinite(I)&(I>0),axis=0)
  roi=valid&(r>=100)&(r<600)&(np.minimum(abs(az-90),abs(az-270))<22.5)
  west=az[roi]>180
  group=((r[roi]//50)*10000+np.clip(np.floor(H[roi]*30)+50,0,99)*100+np.clip(np.floor(V[roi]*30)+50,0,99)).astype(int)
  _,g=np.unique(group,return_inverse=True)
  n=np.bincount(g)
  nw=np.bincount(g,weights=west)
  ne=n-nw
  weight=np.minimum(nw,ne)
  for i,j in [(0,1),(1,2),(0,3),(2,3),(0,2),(1,3)]:
   u=(L[j]-L[i])-(F[j]-F[i])
   h=abs(u[roi]-np.median(u[bg&valid]))
   mw=np.bincount(g,weights=h*west)/np.maximum(nw,1)
   me=np.bincount(g,weights=h*(~west))/np.maximum(ne,1)
   rows.append(dict(pair=['2010','2013','2014','2022'][i]+'-'+['2010','2013','2014','2022'][j],sigma=sigma*5,dx=dx,dy=dy,raw=h[west].mean()/h[~west].mean(),matched=(mw@weight)/(me@weight),support=weight.sum()/max(nw.sum(),ne.sum())))
df=pd.DataFrame(rows)
assert len(df)==72
df.to_csv(dest/'terrain.csv',index=False)
print(df.groupby('pair').matched.agg(['min','median','max']),df.support.min(),df.support.max())

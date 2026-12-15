from pathlib import Path
import pandas as pd,numpy as np,cv2 as cv
from scipy.ndimage import gaussian_filter as gf
o=Path('outputs/geometry/impact_06C_v1')
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
r=np.hypot(X,Y)
zone=(r>=20)&(r<400)
ref=(r>=1100)&(r<1450)
rows=[];tiles=[]
for i,x,y in [(215,1669,1387),(56,1706,1362),(45,1475,1814),(61,1495,1796),(68,1615,1621)]:
 z=np.load(o/f'pair{i}.npz')
 a,b=z['a'],z['b']
 good=cv.erode(z['good'],np.ones((9,9),'uint8'))
 x0,y0=x,y
 for dx,dy in [(0,0),(5,0),(-5,0),(0,5),(0,-5)]:
  x,y=x0+dx,y0+dy
  def sample(im):
   return cv.remap(im,(X+x).astype('f'),(Y+y).astype('f'),cv.INTER_NEAREST)
  A,B=[sample(cv.GaussianBlur(im.astype('f'),(9,9),1.5)) for im in (a,b)]
  mask=sample(good)>0
  v=np.log(np.maximum(B,1)/np.maximum(A,1))
  weight=gf(mask.astype(float),1)
  w=gf(v*mask,1)/np.maximum(weight,.001)
  ok=mask&(weight>.99)
  m=ok&zone
  bg=ok&ref
  w-=np.median(w[bg])
  t=np.percentile(abs(w[bg]),99)
  h=w[m]
  net=((abs(h)>t).sum()-len(h)*(abs(w[bg])>t).mean())*25
  rows.append(dict(record=i,x=x,y=y,coverage=m.sum()/zone.sum(),background=bg.sum()/ref.sum(),mean=abs(h).mean(),p99=t,bright_m2=25*(h>t).sum(),dark_m2=25*(h<-t).sum(),net_m2=net))
df=pd.DataFrame(rows)
assert np.allclose(df.iloc[::5],pd.read_csv(o/'measure.csv'))
df.to_csv(o/'sensitivity.csv',index=False)
for k,g in df.groupby('record'):
 print(k,((g[['mean','net_m2']]/g[['mean','net_m2']].iloc[0]-1).abs().max()*100).round(2).tolist())
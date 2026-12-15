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
 rows.append((i,w,ok))
dest=o.parent/'impact_06C_scale_v1'
dest.mkdir(exist_ok=False)
D=pd.read_csv('outputs/geometry/impact_06A_v1/queue.csv').set_index('record').diam_m
common=ref&np.logical_and.reduce([a[2] for a in rows])
print(common.sum()/ref.sum())
res=[]
for i,v,ok in rows:
 d=D[i]
 for bgname,bg in [('own',ok&ref),('common',common)]:
  w=v-np.median(v[bg])
  t=np.percentile(abs(w[bg]),99)
  for name,m in [('fixed',zone),('scaled',(r>=4*d)&(r<13*d))]:
   assert ok[m].all()
   h=w[m]
   res.append(dict(record=i,D=d,bg=bgname,zone=name,n=len(h),mean=abs(h).mean(),signed=h.mean(),excess=(abs(h)>t).mean()-(abs(w[bg])>t).mean(),bg_n=bg.sum()))
df=pd.DataFrame(res)
base=pd.read_csv(o/'measure.csv')
assert np.allclose(base['mean'],df.query("bg=='own' and zone=='fixed'")['mean'])
df.to_csv(dest/'compare.csv',index=False)
import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,2,figsize=(10,4))
for (b,n),g in df.groupby(['bg','zone']):
 g=g.sort_values('D')
 print(b,n,g['mean'].round(4).tolist(),g.excess.round(3).tolist(),g.D.rank().corr(g['mean'].rank()))
 for ax,k in zip(axs,['mean','excess']):
  ax.plot(g.D,g[k],marker='o',ls='-' if b=='own' else '--',color='#bf582e' if n=='fixed' else '#00796b',label=b+' / '+n)
  ax.set_xlabel('Catalog diameter (m)')
axs[0].set_title('Mean absolute log change')
axs[1].set_title('Excess fraction above background P99')
axs[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig(dest/'compare.png',dpi=160)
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
dest=o.parent/'impact_06C_radial_v1'
dest.mkdir(exist_ok=False)
D=pd.read_csv('outputs/geometry/impact_06A_v1/queue.csv').set_index('record').diam_m
prev=pd.read_csv(o.parent/'impact_06C_scale_v1/compare.csv').query("bg=='own' and zone=='scaled'").set_index('record')
records=[]
for i,v,ok in rows:
 d=D[i]
 for low,high in [(1100,1450),(850,1200)]:
  bg=ok&(r>=low)&(r<high)
  w=v-np.median(v[bg])
  t=np.percentile(abs(w[bg]),99)
  for dx,dy in [(0,0),(5,0),(-5,0),(0,5),(0,-5)]:
   dist=np.hypot(X-dx,Y-dy)
   for k in range(4,13):
    m=(dist>=k*d)&(dist<(k+1)*d)
    assert ok[m].all()
    h=w[m]
    records.append(dict(record=i,D=d,low=low,bg_cov=bg.sum()/((r>=low)&(r<high)).sum(),dx=dx,dy=dy,k=k,n=len(h),strength=abs(h).mean(),bright=np.maximum(h,0).mean(),dark=np.maximum(-h,0).mean(),bright_frac=(h>t).mean(),dark_frac=(h< -t).mean(),threshold=t))
df=pd.DataFrame(records)
assert np.allclose(df.strength,df.bright+df.dark)
base=df.query('low==1100 and dx==0 and dy==0').sort_values(['D','k'])
assert len(base)==45 and len(df)==450
def bands(g):
 return np.array([np.average(a.strength,weights=a.n) for a in [g.iloc[:3],g.iloc[3:6],g.iloc[6:]]])
import matplotlib.pyplot as plt
fig,axes=plt.subplots(2,3,figsize=(12,6),sharex=True)
for ax,(i,g) in zip(axes.flat,base.groupby('record',sort=False)):
 assert g.n.sum()==prev.loc[i,'n'] and np.isclose(np.average(g.strength,weights=g.n),prev.loc[i,'mean'])
 tests=np.array([bands(a) for _,a in df[df.record==i].groupby(['low','dx','dy'])])
 print(i,bands(g).round(5),sum(np.diff(g.strength)<0),sum(tests[:,0]>tests[:,2]),sum((np.diff(tests)<0).all(axis=1)),''.join(np.where(g.bright>g.dark,'+','-')),df[df.record==i].bg_cov.min())
 for key,c in [('strength','#263749'),('bright','#ca6026'),('dark','#107d82')]:
  ax.plot(g.k+.5,g[key],'.-',color=c,label=key)
 ax.set_title(f'#{i}   {D[i]} m')
 ax.set_ylim(bottom=0)
 ax.set_xticks([4,7,10,13])
 ax.grid(alpha=.15)
axes[1,2].axis('off')
axes[1,2].legend(*axes[0,0].get_legend_handles_labels(),loc='center')
fig.supxlabel('Radius / catalog diameter')
fig.supylabel('Mean log-change contribution (panel scales vary)')
fig.tight_layout()
fig.savefig(dest/'profiles.png',dpi=150)
base.to_csv(dest/'rings.csv',index=False)
df.to_csv(dest/'checks.csv',index=False)
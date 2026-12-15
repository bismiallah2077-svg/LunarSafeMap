from pathlib import Path
import pandas as pd,numpy as np,cv2 as cv
from scipy.ndimage import gaussian_filter as gf
o=Path('outputs/geometry/impact_06C_v1')
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
r=np.hypot(X,Y)
zone=(r>=20)&(r<400)
ref=(r>=1100)&(r<1450)
dest=o.parent/'impact_07_v1'
D=pd.read_csv('outputs/geometry/impact_06A_v1/queue.csv').set_index('record').diam_m
rows=[];places=[]
for i,x,y in [(215,1669,1387),(56,1706,1362),(45,1475,1814),(61,1495,1796),(68,1615,1621)]:
 z=np.load(o/f'pair{i}.npz')
 a,b=z['a'],z['b']
 good=cv.erode(z['good'],np.ones((9,9),'uint8'))
 def sample(im):
  return cv.remap(im,(X+x).astype('f'),(Y+y).astype('f'),cv.INTER_NEAREST)
 A,B=[sample(cv.GaussianBlur(im.astype('f'),(9,9),1.5)) for im in (a,b)]
 mask=sample(good)>0
 v=np.log(np.maximum(B,1)/np.maximum(A,1))
 d=D[i]
 for mode,sigma in [('fixed',1),('scaled',d/5)]:
  weight=gf(mask.astype(float),sigma)
  w=gf(v*mask,sigma)/np.maximum(weight,.001)
  ok=mask&(weight>.99)
  bg=ok&ref
  w-=np.median(w[bg])
  m=ok&(r>=4*d)&(r<13*d)
  def avg(lo,hi):return abs(w[m&(r>=lo*d)&(r<hi*d)]).mean()
  rows.append(dict(record=i,D=d,mode=mode,inner=avg(4,7),middle=avg(7,10),outer=avg(10,13),mean=avg(4,13),fixed_mean=abs(w[zone&ok]).mean(),bg=bg.sum()/ref.sum(),coverage=m.sum()/((r>=4*d)&(r<13*d)).sum()))
  for j in range(-4,5):
   for k in range(-4,5):
    if (j or k) and not 600<=np.hypot(j,k)*320<=1250:continue
    sl=np.s_[270+64*j:331+64*j,270+64*k:331+64*k]
    rr=r[270:331,270:331]
    theta=np.degrees(np.arctan2(X[270:331,270:331],-Y[270:331,270:331]))%360
    ring=(rr>=8*d)&(rr<9*d)
    if not ok[sl][ring].all():continue
    val=w[sl][ring]
    az=theta[ring]
    b=np.maximum(val,0)
    # maximum over every 120 degree arc starting on a 30 degree boundary
    arcs=np.array([b[(az-a)%360<120].sum() for a in range(0,360,30)])
    places.append(dict(record=i,mode=mode,x=k*320,y=j*320,target=int(not(j or k)),peak=arcs.max()/len(val),start=30*arcs.argmax(),share=arcs.max()/max(b.sum(),1e-12),strength=abs(val).mean(),bright=b.mean(),dark=np.maximum(-val,0).mean()))
import matplotlib.pyplot as plt
df=pd.DataFrame(rows)
p=pd.DataFrame(places)
df.to_csv(dest/'resolution.csv',index=False);p.to_csv(dest/'controls.csv',index=False)
print(df.round(5).to_string(index=False))
for mode,g in p.groupby('mode'):
 u=g[g.record==68]
 print(mode,len(u),u[u.target==1].to_string(index=False),u[u.target==0].peak.max())
fig,ax=plt.subplots(1,3,figsize=(13,4))
t=pd.read_csv(dest/'terrain.csv')
for n,(k,g) in enumerate(t.groupby('pair')):
 ax[0].plot([g.matched.min(),g.matched.max()],[n,n],lw=3,color='#26837c')
 ax[0].scatter(g.matched.median(),n,color='#183954')
ax[0].set_yticks(range(6),sorted(t.pair.unique()))
ax[0].axvline(1,ls=':',color='gray')
ax[0].set_title('September | matched W/E')
for mode,g in p[p.record==68].groupby('mode'):
 h=g.query('target==0')
 ax[1].scatter(h.peak,[mode]*len(h),alpha=.45)
 ax[1].scatter(g.query('target==1').peak,[mode],marker='*',s=150,color='#c85325')
ax[1].set_title('#68 | peak bright arc')
for k,g in df.groupby('mode'):
 g=g.sort_values('D')
 ax[2].plot(g.D,g['mean'],'.-',label=k)
ax[2].set_title('4–13 D | mean change')
ax[2].set_xlabel('Diameter (m)')
ax[2].legend()
fig.tight_layout()
fig.savefig(dest/'summary.png',dpi=150)

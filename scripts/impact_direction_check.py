from pathlib import Path
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
g=Path('outputs/geometry');o=g/'impact_08_v1';s=g/'impact_strengthen_v1'
d=pd.read_csv(o/'geometry.csv')
cent=pd.read_csv(s/'wide_placebo.csv')
y,x=np.mgrid[-1500:1501:5,-1500:1501:5]
rows=[]
for h in d.itertuples():
 for mode,folder in [('main',s),('refit',g/('impact_extra_center_v1' if h.record in [11,19,24,33,44,73,153,163,213] else 'impact_recenter_v1'))]:
  z=np.load(folder/f'surface{h.record}.npz')
  r=np.hypot(x,y)
  bg=z['mask']&(r>=1100)&(r<1450)
  w=z['v']-np.median(z['v'][bg])
  for c in cent[cent.record==h.record].itertuples():
   if mode=='refit' and c.kind!='event':continue
   yy=y-c.y;xx=x-c.x
   dist=np.hypot(xx,yy)
   mask=(dist>=4*h.D)&(dist<13*h.D)
   assert z['mask'][mask].all()
   theta=np.arctan2(xx[mask],-yy[mask])
   for label,v in [('absolute',abs(w[mask])),('bright',np.maximum(w[mask],0)),('dark',np.maximum(-w[mask],0))]:
    if v.sum()==0:continue
    vec=(v*np.exp(1j*theta)).sum()/v.sum()
    gap=abs((np.degrees(np.angle(vec))-h.sun+180)%360-180)
    rows.append([h.record,c.kind,mode,label,c.x,c.y,abs(vec),gap,-np.cos(np.radians(gap))*abs(vec)])
t=pd.DataFrame(rows,columns='record kind mode signal x y concentration gap anti'.split())
t.to_csv(o/'direction.csv',index=False)
for key,v in t.groupby(['kind','mode','signal']):
 b=v.groupby('record').median(numeric_only=True)
 print(key,len(b),sum(b.gap>90),sum(b.gap>=150),b.gap.median(),b.anti.median())
p=t.query("mode=='main' and signal=='absolute'").groupby(['record','kind']).anti.median().unstack()
print('paired',sum(p.event>p.peak))
q=pd.read_csv(o/'prediction.csv')
assert len(q)==7*9*6
u=q.query('ref==1100 and not refit').pivot(index='record',columns='model',values='error')
print('wins',u.gt(u.Power,axis=0).sum())
fig,ax=plt.subplots(1,2,figsize=(10,4))
for kind in ['peak','event']:
 v=t.query("mode=='main' and signal=='absolute' and kind==@kind").groupby('record').median(numeric_only=True)
 ax[0].scatter(v.gap,v.concentration,label=kind,color='#b9512c' if kind=='event' else '#397797')
ax[0].set(xlim=(0,180),xlabel='Separation from Sun (deg)',ylabel='Directional concentration',title='Sites and peripheral peaks')
ax[0].legend()
for k,v in d.groupby('mare'):
 ax[1].scatter(v.D,v.beta,label='Mapped mare' if k else 'Outside mapped mare')
ax[1].axhline(0,ls=':',color='#333333')
ax[1].set(xlabel='Catalog diameter (m)',ylabel='Radial log-log slope',title='Regional setting')
ax[1].legend()
fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(o/('direction.'+ext),dpi=350)
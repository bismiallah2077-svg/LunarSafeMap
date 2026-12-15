from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import linregress,spearmanr
import matplotlib.pyplot as plt
g=Path('outputs/geometry')
o=g/'impact_strengthen_v1'
a=pd.read_csv(o/'events.csv')
a=a[a.test|(a.status=='training')].copy()
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
r=np.hypot(X,Y)
m=(r>=20)&(r<400)
common=np.logical_and.reduce([np.load(o/f'surface{i}.npz')['mask'] for i in a.record])
out=[]
for low,hi in [(1100,1450),(850,1200),(650,1000),(500,850)]:
 b=(r>=low)&(r<hi)
 print('common',low,common[b].mean())
for h in a.itertuples():
 for change in [False,True]:
  folder=o if not change else g/('impact_extra_center_v1' if h.test else 'impact_recenter_v1')
  z=np.load(folder/f'surface{h.record}.npz')
  for low,hi in [(1100,1450),(850,1200),(500,850)]:
   for shared in ([False,True] if low==500 and not change else [False]):
    ring=(r>=low)&(r<hi)
    bg=ring&(common if shared else z['mask'])
    v=z['v']-np.median(z['v'][bg])
    assert z['mask'][m].all()
    val=abs(v[m])
    t=np.percentile(abs(v[bg]),99)
    A=25*((val>t).sum()-len(val)*(abs(v[bg])>t).mean())
    radii=np.arange(4,13)
    u=np.array([abs(v[(r>=k*h.D)&(r<(k+1)*h.D)]).mean() for k in radii])
    slope=linregress(np.log(radii+.5),np.log(u))
    out.append(dict(record=h.record,D=h.D,test=h.test,strict=h.strict,ref=low,common=shared,refit=change,I=val.mean(),A=A,background=abs(v[bg]).mean(),excess=val.mean()-abs(v[bg]).mean(),threshold=t,beta=slope.slope,r2=slope.rvalue**2,declines=(np.diff(u)<0).sum(),**{f'r{k}':v for k,v in zip(radii,u)}))
t=pd.DataFrame(out)
t.to_csv(o/'sensitivity.csv',index=False)
base=t.query("ref==1100 and not refit")
assert np.allclose(base.I,a.I) and np.allclose(base.A,a.A)
print(base[['record','background','excess','beta','r2','declines']].round(4).to_string(index=False))
stats=[]
for (low,c,f),s in t.groupby(['ref','common','refit']):
 train=s[~s.test]
 for key in ['I','A']:
  if (train[key]<=0).any():continue
  b,k=np.polyfit(np.log(train.D),np.log(train[key]),1)
  for group,v in [('new',s[s.test]),('strict',s[s.strict])]:
   y=v[key];pred=np.exp(k)*v.D**b
   null=np.exp(np.log(train[key]).mean())
   factor=lambda x:np.exp(abs(np.log(x/y)).mean()) if (y>0).all() else np.nan
   stats.append([low,c,f,key,group,b,factor(pred),factor(null),abs(pred-y).mean(),abs(null-y).mean(),(v.beta<0).sum()])
res=pd.DataFrame(stats,columns='ref common refit key group slope error baseline mae null_mae negative'.split())
print(res.query('group=="new"').round(3).to_string(index=False))
res.to_csv(o/'robustness.csv',index=False)
fig,ax=plt.subplots(1,2,figsize=(11,4.5))
for _,h in base[base.test].iterrows():
 u=h[[f'r{k}' for k in range(4,13)]].astype(float).values
 ax[0].plot(np.arange(4.5,13),u,label=str(h.record))
ax[0].legend(ncol=3,fontsize=8)
ax[0].set(xlabel='Radius / D',ylabel='Mean absolute log change',title='New cases | radial profiles')
for j,h in enumerate(base.sort_values('D').itertuples()):
 vals=t[t.record==h.record].beta
 ax[1].plot([vals.min(),vals.max()],[j,j],color='gray',lw=2)
 ax[1].scatter(h.beta,j,color='#b5562f' if h.test else '#137a72')
ax[1].axvline(0,ls=':',color='gray')
ax[1].set_yticks(np.arange(len(base)),base.sort_values('D').record)
ax[1].set(xlabel='Log-log slope across 4–13 D',title='Sensitivity range | 7 processing settings')
fig.tight_layout()
fig.savefig(o/'radial.png',dpi=160)
print(t.groupby('record').beta.agg(['min','max']).round(3))
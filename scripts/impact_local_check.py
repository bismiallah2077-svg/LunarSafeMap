from pathlib import Path
import sys,numpy as np,pandas as pd
import matplotlib.pyplot as plt
o=Path(sys.argv[1])
d=o.parent/'impact_06B_local_v2'
t=pd.read_csv(d/'compare.csv')
ref=pd.read_csv(o/'vregistration.csv').set_index('record')
assert len(t)==12 and set(t.record)==set(ref.index)
for r in t.itertuples():
 z=np.load(d/f'model{r.record}.npz')
 assert abs(ref.loc[r.record,'p90']-r.old)<.001
 assert abs(np.quantile(z['new'][~z['train']],.9)-r.local)<.001
 assert r.passed==(r.local<=1 and r.area>=.95 and r.bg>=.5)
print(t.round(3).to_string(index=False))
print((t.local<t.old).sum(),t.old.median(),t.local.median())
fig,axes=plt.subplots(1,2,figsize=(10,5),sharey=True)
for ax,a,b,title in zip(axes,[t.old,t.near_old],[t.local,t.near_new],['All held-out matches','500–800 m from catalog center']):
 y=np.arange(len(t))
 ax.hlines(y,a,b,color='#a2aeb4')
 ax.scatter(a,y,c='#bf582e',label='Global')
 ax.scatter(b,y,c='#00796b',label='Local',marker='D',s=21)
 ax.axvline(1,color='#425671',ls='--')
 ax.set_yticks(y,t.record)
 ax.set_xlabel('P90 error (nominal m)')
 ax.set_title(title)
axes[0].invert_yaxis()
axes[0].legend()
fig.tight_layout()
fig.savefig(d/'comparison.png',dpi=150)
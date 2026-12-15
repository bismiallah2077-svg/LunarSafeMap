import pandas as pd,numpy as np,sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
o=Path(sys.argv[1])
s=pd.read_csv(o/'screen.csv')
v=pd.read_csv(o/'vregistration.csv')
assert len(s)==15 and set(v.record)==set(s.query("fail=='pass'").record)
d=s.merge(v,how='left',validate='one_to_one')
for r in v.itertuples():
 if pd.isna(r.p90):continue
 t=pd.read_csv(o/f'vties{r.record}.csv')
 assert abs(t.loc[~t.train,'error'].quantile(.9)-r.p90)<.001
 assert r.prelim==bool(r.test>=20 and r.area>=.95 and r.bg>=.5 and r.p90<=1)
d['status']=np.where(d.fail!='pass','sampling',np.where(d.prelim==True,'provisional','registration/coverage'))
d.to_csv(o/'quality.csv',index=False)
print(d[['record','D','test','p90','area','bg','status']].round(3).to_string(index=False))
fig,ax=plt.subplots(1,2,figsize=(10,5),sharey=True)
y=np.arange(len(d))
for a,x,label in zip(ax,[d.max_res*5/d.D,d.p90],['Sampling / limit','Held-out P90 (nominal m)']):
 a.barh(y,x,color=np.where(x<=1,'#178378','#c15937'))
 a.axvline(1,color='#223649',ls='--')
 a.set_xlabel(label)
 a.set_yticks(y,d.record)
ax[0].invert_yaxis()
ax[0].set_ylabel('Catalog row')
fig.suptitle('06-B   |   Dashed line = limit    /    Blank = no estimate')
fig.tight_layout()
fig.savefig(o/'quality.png',dpi=160)

import pandas as pd,numpy as np,json
from pathlib import Path
o=Path('outputs/geometry/impact_07_v1')
t=pd.read_csv(o/'terrain.csv')
c=pd.read_csv(o/'controls.csv')
p=pd.read_csv(o/'march.csv')
r=pd.read_csv(o/'resolution.csv')
prev=pd.read_csv(o.parent/'impact_05DE_v1/correction.csv').rename(columns={'sigma_m':'sigma'})
j=t.merge(prev,on=['sigma','dx','dy','pair'],validate='one_to_one')
print(len(j),max(abs(j.raw-j.corrected_ratio)))
assert len(j)==72 and np.allclose(j.raw,j.corrected_ratio,atol=.001)
assert len(c.query('record==68'))==74 and len(p)==50
assert np.allclose(r.query("mode=='fixed'").fixed_mean,pd.read_csv(o.parent/'impact_06C_v1/measure.csv')['mean'])
print('changes',max(abs(r.query("mode=='scaled'")['mean'].values/r.query("mode=='fixed'")['mean'].values-1)))
u=p[p.id!='M1129645568L']
print(u.groupby('id').contrast.agg(['min','max']))
print('without highest',u.query('dx==0 and dy==0 and phase<60').phase.corr(u.query('dx==0 and dy==0 and phase<60').contrast,method='spearman'))
print(c.query("mode=='fixed' and target==1").round(5))
a=[]
for h in sorted(Path('data/raw/impact/07').glob('*.hdr')):
 im=np.fromfile(h.with_suffix('.bin'),dtype='<f4').reshape(201,-1)[:,1246:1447]
 a.append(dict(image=h.stem,coverage=((im>0)&(im<1)).mean(),used=h.with_suffix('.npz').exists()))
pd.DataFrame(a).to_csv(o/'inventory.csv',index=False)
assert len(a)==21 and sum(v['used'] for v in a)==10
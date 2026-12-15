from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import linregress
o=Path('outputs/geometry/impact_06_final_v1')
df=pd.read_csv(o/'events.csv')
tests=pd.read_csv(o/'loo.csv')
assert len(tests)==36
for h in pd.read_csv(o/'models.csv').itertuples():
 g=df.iloc[:h.n]
 a=tests[(tests.n==h.n)&(tests.metric==h.metric)]
 assert np.isclose(linregress(np.log(g.D),np.log(g[h.metric])).slope,h.slope)
 for t in a.itertuples():
  m=g.id!=t.held
  z=linregress(np.log(g.D[m]),np.log(g[h.metric][m]))
  assert np.isclose(t.pred,np.exp(z.intercept)*g.D[~m].iloc[0]**z.slope)
 for v,target in [(a.pred,h.factor),(a.baseline,h.baseline)]:
  assert np.isclose(np.exp(abs(np.log(v/a.actual)).mean()),target)
s=pd.read_csv(o/'sectors.csv')
assert len(s)==108
a=s[s.D_start==8]
print('share',a.bright[a.az_start.between(150,240)].sum()/a.bright.sum(),[v['az'] for v in json.loads((o.parent/'impact_06B_v1/68.json').read_text())])
print(df)
print(tests.query("n==5 and metric=='I'"))
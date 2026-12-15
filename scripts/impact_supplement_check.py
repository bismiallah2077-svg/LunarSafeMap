from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
from scipy.stats import linregress
g=Path('outputs/geometry');o=g/'impact_strengthen_v1';e=g/'impact_extra_v1'
a=pd.read_csv(o/'events.csv')
tr=a.query("status=='training'")
assert len(tr)==5 and a.test.sum()==9 and a.strict.sum()==6
screen=pd.read_csv(o/'screen.csv')
assert len(screen)==51 and screen.record.is_unique
urls=[v['url'] for i in screen.query("fail=='pass'").record for v in json.loads((e/f'{i}.json').read_text())]
print('urls',len(urls),len(set(urls)))
print('pairs unique',len(set([x.split('/')[-1] for x in urls])))
for t in pd.read_csv(o/'scores.csv').itertuples():
 h=a[a.test]
 if t.group=='clear':h=h[h.status=='clear']
 if t.group=='strict':h=h[h.strict]
 if t.group=='range':h=h[h.D>=6.2]
 b=linregress(np.log(tr.D),np.log(tr[t.metric]))
 y=np.log(h[t.metric])
 assert np.isclose(np.exp(np.mean(abs(y-b.intercept-b.slope*np.log(h.D)))),t.factor)
 assert np.isclose(np.exp(np.mean(abs(y-np.log(tr[t.metric]).mean()))),t.baseline)
for f in ['wide_placebo','placebo']:
 p=pd.read_csv(o/(f+'_summary.csv'))
 assert len(p)==14 and (p.exceed==0).sum()==13
 print(f,p.n.sum(),p[p.record.isin(a[a.test].record)].n.sum())
print(a[a.test].I_shift_max.max(),a[a.test].windows.min())
print('new overlap sites',a[a.test].record.tolist())
meta=pd.read_csv(g/'impact_06A_v1/audit.csv').set_index('record')
seen=set()
for i in a[a.test|(a.status=='training')].record:
 images=set(meta.loc[i,['before_img','after_img']])
 assert not images&seen
 seen|=images
print('strict')
print(pd.read_csv(o/'robustness.csv').query('group=="strict"')[['ref','key','error','baseline']].round(2).to_string(index=False))
print('ASP and controls checked')

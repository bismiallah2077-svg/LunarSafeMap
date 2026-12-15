from pathlib import Path
import pandas as pd,json,urllib.request as u,re,concurrent.futures as cf
root=Path('data/raw/impact/extra_v1')
q=pd.read_csv('outputs/geometry/impact_06A_v1/queue.csv')
def pair(r):
 p=root/f'{r.record}.json'
 if not p.exists():
  x,y=r.lon%360,r.lat
  url=f'https://oderest.rsl.wustl.edu/live2/?query=product&target=moon&ihid=LRO&iid=LROC&pt=CDRNAC4&minlat={y-.002:.6f}&maxlat={y+.002:.6f}&westernlon={x-.002:.6f}&easternlon={x+.002:.6f}&results=copmf&output=JSON'
  b=u.urlopen(url,timeout=30).read()
  json.loads(b)
  p.open('xb').write(b)
 vs=json.loads(p.read_bytes())['ODEResults']['Products']['Product']
 return [next(v for v in vs if v['pdsid'].upper().endswith(i+'C')) for i in (r.before_img,r.after_img)]
def page(v):
 p=root/(v['pdsid']+'.html')
 if not p.exists():
  b=u.urlopen(v['External_url'],timeout=35).read()
  assert b'Sub solar latitude' in b
  p.open('xb').write(b)
 return p.read_text()

import numpy as np
root.mkdir(exist_ok=True)
out=Path('outputs/geometry/impact_extra_v1')
out.mkdir(exist_ok=True)
cat=pd.read_csv('outputs/geometry/impact_06A_v1/audit.csv')
q=cat[(cat.diam_m>=5)&~cat.record.isin(q.record)].sort_values('record')
assert len(q)==51
q.to_csv(out/'queue.csv',index=False)
def meta(v,r):
 s=page(v)
 def val(k):return float(s.split(k+'</th>')[1].split('<td>')[1].split('<')[0])
 lat,sl,dl=np.radians([r.lat,val('Sub solar latitude'),val('Sub solar longitude')-r.lon])
 az=np.degrees(np.arctan2(np.sin(dl),np.cos(lat)*np.tan(sl)-np.sin(lat)*np.cos(dl)))%360
 corners=np.array([[((val(k+' longitude')-r.lon+180)%360-180)*np.cos(lat),val(k+' latitude')-r.lat] for k in ['Upper left','Upper right','Lower right','Lower left']])*30323
 return dict(id=v['pdsid'],url=v['Product_files']['Product_file'][0]['URL'],res=float(v['Map_resolution']),inc=float(v['Incidence_angle']),em=float(v['Emission_angle']),az=az,corners=corners.tolist(),h=int(val('Image lines')),w=int(val('Line samples')))

def screen(r):
 a,b=[meta(v,r) for v in pair(r)]
 da=abs((a['az']-b['az']+180)%360-180)
 di=abs(a['inc']-b['inc'])
 m=max(a['res'],b['res'])
 e=max(a['em'],b['em'])
 fail=','.join(k for k,c in zip(['sampling','incidence','azimuth','emission'],[m>r.diam_m/5,di>5,da>10,e>20]) if c)

 (out/f'{r.record}.json').write_text(json.dumps([a,b]))
 return dict(record=r.record,D=r.diam_m,max_res=m,di=di,da=da,em=e,fail=fail or 'pass')
def safe(r):
 for _ in range(2):
  try:return screen(r)
  except Exception as ex:err=repr(ex)
 return dict(record=r.record,D=r.diam_m,fail=err)
with cf.ThreadPoolExecutor(6) as ex:
 tasks=[ex.submit(safe,r) for r in q.itertuples()]
 rows=[]
 for f in cf.as_completed(tasks):
  rows.append(f.result())
  pd.DataFrame(rows).sort_values('record').to_csv(out/'screen.csv',index=False)
  if len(rows)%10==0:print(len(rows),flush=True)

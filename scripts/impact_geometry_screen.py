from pathlib import Path
import pandas as pd,json,urllib.request as u,re,concurrent.futures as cf
root=Path('data/raw/impact/06B')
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
vs=[v for r in q.itertuples() for v in pair(r)]
with cf.ThreadPoolExecutor(5) as ex:
 for f in cf.as_completed([ex.submit(page,v) for v in vs]):
  if f.exception():print(f.exception(),flush=True)
import numpy as np,sys
out=Path(sys.argv[1])
out.mkdir(parents=True)
def meta(v,r):
 s=page(v)
 def val(k):return float(s.split(k+'</th>')[1].split('<td>')[1].split('<')[0])
 lat,sl,dl=np.radians([r.lat,val('Sub solar latitude'),val('Sub solar longitude')-r.lon])
 az=np.degrees(np.arctan2(np.sin(dl),np.cos(lat)*np.tan(sl)-np.sin(lat)*np.cos(dl)))%360
 corners=np.array([[((val(k+' longitude')-r.lon+180)%360-180)*np.cos(lat),val(k+' latitude')-r.lat] for k in ['Upper left','Upper right','Lower right','Lower left']])*30323
 return dict(id=v['pdsid'],url=v['Product_files']['Product_file'][0]['URL'],res=float(v['Map_resolution']),inc=float(v['Incidence_angle']),em=float(v['Emission_angle']),az=az,corners=corners.tolist(),h=int(val('Image lines')),w=int(val('Line samples')))
rows=[]
for r in q.itertuples():
 a,b=[meta(v,r) for v in pair(r)]
 da=abs((a['az']-b['az']+180)%360-180)
 di=abs(a['inc']-b['inc'])
 m=max(a['res'],b['res'])
 e=max(a['em'],b['em'])
 fail=','.join(k for k,c in zip(['sampling','incidence','azimuth','emission'],[m>r.diam_m/5,di>5,da>10,e>20]) if c)
 rows.append(dict(record=r.record,D=r.diam_m,max_res=m,di=di,da=da,em=e,fail=fail or 'pass'))
 (out/f'{r.record}.json').write_text(json.dumps([a,b]))
df=pd.DataFrame(rows)
df.to_csv(out/'screen.csv',index=False)
print(df.round(2).to_string(index=False))

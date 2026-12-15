from pathlib import Path
import numpy as np,json,urllib.request as u,concurrent.futures as cf,re
raw=Path('data/raw/impact/07')
raw.mkdir(exist_ok=True)
urls=json.loads(Path('outputs/geometry/impact_05DE_v1/NAC_PHO_E207N3357.json').read_text())
def fetch(url):
 name=url.split('_')[-1][:-4]
 def get(a,n,key):
  p=raw/(name+key)
  if not p.exists():
   with u.urlopen(u.Request(url,headers={'Range':f'bytes={a}-{a+n-1}'}),timeout=45) as f:
    assert f.headers.get('Content-Range','').startswith(f'bytes {a}-{a+n-1}/')
    b=f.read()
   assert len(b)==n
   p.open('xb').write(b)
  return p.read_bytes()
 s=get(0,12164,'.hdr').decode('ascii','ignore')
 def num(k):return float(re.search(r'(?m)^\s*'+k+r'\s*=\s*([-0-9.]+)',s)[1])
 assert num('RECORD_BYTES')==12164 and num('LINES')==12882 and num('LINE_PROJECTION_OFFSET')==131847.5 and num('SAMPLE_PROJECTION_OFFSET')==-880034.5 and num(r'\^IMAGE')==2
 date=re.search('START_TIME +[=] (.{10})',s)[1]
 assert date>'2013-03-17'
 a=np.frombuffer(get((1+6227-100)*12164,201*12164,'.bin'),'<f4').reshape(201,-1)[:,1246:1447]
 ok=(a>0)&(a<1)
 if ok.mean()<.9:print(name,'coverage',ok.mean(),flush=True);return
 phase=np.frombuffer(get((1+6227+12882)*12164,12164,'.phase'),'<f4')[1346]
 print(name,date,phase,ok.mean(),flush=True)
 np.savez(raw/(name+'.npz'),data=a,phase=phase,date=date,url=url)
ids=['M1129645568L','M1131985103L','M1132006428L','M1139065512L','M1142603627L','M1149673670L','M1177926823L','M1193217767L','M1208530377L']
ids+=["M1129638457L","M1131999331R","M1134351922R","M1144964287R","M1147310942R","M1152022883R","M1157905715R","M1160254917R","M1164966432R","M1182637218R","M1197927842R","M1210886396R"]
with cf.ThreadPoolExecutor(4) as ex:
 tasks={ex.submit(fetch,x):x for x in urls if x.endswith('.IMG') and x.split('_')[-1][:-4] in ids}
 for t in cf.as_completed(tasks):
  if t.exception():print(tasks[t][-20:],repr(t.exception()),flush=True)

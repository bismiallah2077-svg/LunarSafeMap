from pathlib import Path
import json,numpy as np,cv2 as cv
g=Path('outputs/geometry')
o=g/'impact_mc10g_v1';o.mkdir(exist_ok=True)
r=Path('data/raw/impact/mc10g');r.mkdir(parents=True,exist_ok=True)
a=json.loads((g/'impact_mc10b_v1/candidates.json').read_text())
ids=['M1113730318LC','M1542395927RC','M1529539464RC','M1542395927LC','M1529539464LC','M1113730318RC']
sel=[next(h for h in a if h['id']==i) for i in ids]
import requests,re,concurrent.futures as cf
(o/'metadata.json').write_text(json.dumps(sel,indent=2))
def fetch(h):
 i=h['id'];f=r/(i+'.npy')
 if f.exists():return
 def read(l,u):
  p=requests.get(h['url'],headers={'Range':f'bytes={l}-{u}'},stream=True,timeout=75)
  with p:
   p.raise_for_status()
   assert p.headers.get('Content-Range','').startswith(f'bytes {l}-{u}/'),p.headers
   b=p.content;assert len(b)==u-l+1
   return b
 hdr=read(0,16383);(r/(i+'.hdr')).write_bytes(hdr)
 txt=hdr.decode('ascii','ignore')
 def num(k):return int(re.search(k+r'\s*=\s*(\d+)',txt)[1])
 w=h['w'];assert num('LINE_SAMPLES')==w and num('SAMPLE_BITS')==16 and num('LINES')==h['h']
 off=(num(r'\^IMAGE')-1)*num('RECORD_BYTES')
 A=cv.getPerspectiveTransform(np.float32(h['corners']),np.float32([[0,0],[w,0],[w,h['h']],[0,h['h']]]))
 v=int(A[1,2]);l=max(0,v-5200);u=min(h["h"],v+5200)
 assert u>l
 b=read(off+l*w*2,off+u*w*2-1)
 im=np.frombuffer(b,'<i2').reshape(-1,w)
 print(i,l,len(b),np.percentile(im,[5,50,95]),flush=True)
 np.save(f,im)
def run(h):
 for j in range(2):
  try:fetch(h);return
  except Exception as ex:print(h['id'],repr(ex)[:190],flush=True)
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(run,sel))

assert all((r/(i+'.npy')).exists() for i in ids)
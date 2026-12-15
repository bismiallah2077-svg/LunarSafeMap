from pathlib import Path
import pandas as pd,json,urllib.request as u,re,concurrent.futures as cf
root=Path('data/raw/impact/06B')
q=pd.read_csv('outputs/geometry/impact_06A_v1/queue.csv')
import sys,cv2 as cv,numpy as np
cv.setNumThreads(1)
out=Path(sys.argv[1])
ids=pd.read_csv(out/'screen.csv').query("fail=='pass'").record.tolist()
def geom(v):
 w,h=v['w'],v['h']
 A=cv.getPerspectiveTransform(np.float32(v['corners']),np.float32([[0,0],[w,0],[w,h],[0,h]]))
 y=A[1,2]
 n=1900*np.linalg.norm(A[1,:2])
 return A,max(0,int(y-n)),min(h,int(y+n))
def file(v):return root/(v['id']+'.i16')
def grab(v):
 p=file(v)
 if p.exists():return
 A,l,h=geom(v)
 url=v['url']
 hdr=root/(Path(url).stem+'.hdr')
 if not hdr.exists():
  with u.urlopen(u.Request(url,headers={'Range':'bytes=0-16383'}),timeout=50) as f:hdr.write_bytes(f.read(16384))
 s=hdr.read_bytes().decode('ascii','ignore')
 def num(k):return int(re.search(k+r'\s*=\s*(\d+)',s)[1])
 assert num('LINE_SAMPLES')==v['w'] and num('SAMPLE_BITS')==16 and num('LINES')==v['h']
 off=(num(r'\^IMAGE')-1)*num('RECORD_BYTES')
 a,b=[off+i*v['w']*2 for i in (l,h)]
 with u.urlopen(u.Request(url,headers={'Range':f'bytes={a}-{b-1}'}),timeout=100) as f:
  assert f.headers.get('Content-Range','').startswith(f'bytes {a}-{b-1}/'),f.headers
  data=f.read()
 assert len(data)==b-a
 p.open('xb').write(data)
 print(p.name,len(data),flush=True)
with cf.ThreadPoolExecutor(5) as ex:
 jobs={ex.submit(grab,v):v['id'] for i in ids for v in json.loads((out/f'{i}.json').read_text())}
 for f in cf.as_completed(jobs):
  if f.exception():print(jobs[f],str(f.exception())[:150],flush=True)

from pathlib import Path
import requests,json,concurrent.futures as cf,re,math
r=Path('data/raw/impact/mc10b')
o=Path('outputs/geometry/impact_mc10b_v1')
url='https://oderest.rsl.wustl.edu/live2/?query=product&target=moon&ihid=LRO&iid=LROC&pt=CDRNAC4&minlat=1.245&maxlat=1.462&westernlon=67.068&easternlon=67.285&results=copmf&output=JSON'
f=r/'wide.json'
if not f.exists():
 p=requests.get(url,timeout=60);p.raise_for_status();p.json();f.write_bytes(p.content)
vs=json.loads(f.read_text())['ODEResults']['Products']['Product']
def name(v):return v['pdsid'].split('.')[-1].upper()
def meta(v):
 i=name(v);f=r/(i+'.html')
 if not f.exists():
  p=requests.get(v['External_url'],timeout=20);p.raise_for_status()
  assert 'Sub solar latitude' in p.text
  f.write_bytes(p.content)
 s=f.read_text()
 def val(k):return float(s.split(k+'</th>')[1].split('<td>')[1].split('<')[0])
 sl=math.radians(val('Sub solar latitude'));dl=math.radians(val('Sub solar longitude')-67.1765);lat=math.radians(1.3536)
 az=math.degrees(math.atan2(math.sin(dl),math.cos(lat)*math.tan(sl)-math.sin(lat)*math.cos(dl)))%360
 return dict(id=i,date=v['Observation_time'][:10],inc=float(v['Incidence_angle']),em=float(v['Emission_angle']),az=az,res=float(v['Map_resolution']),w=int(val('Line samples')),h=int(val('Image lines')),corners=[[(val(k+' longitude')-67.1765)*30323*math.cos(lat),(val(k+' latitude')-1.3536)*30323] for k in ['Upper left','Upper right','Lower right','Lower left']],url=v['Product_files']['Product_file'][0]['URL'])
def get(v):
 try:return meta(v)
 except Exception as exc:print(name(v),str(exc)[:65])
sel=[v for v in vs if float(v['Incidence_angle'])<90 and float(v['Emission_angle'])<25]
with cf.ThreadPoolExecutor(6) as ex:a=[v for v in ex.map(get,sel) if v]
v=next(v for v in vs if name(v)=='M1521345601RC')
import copy
v=copy.deepcopy(v)
v['pdsid']='nac.m1521345601lc'
v['External_url']=v['External_url'].replace('5601R','5601L')
v['Product_files']['Product_file'][0]['URL']=v['Product_files']['Product_file'][0]['URL'].replace('5601R','5601L')
h=meta(v)
page=(r/'M1521345601LC.html').read_text()
for k,key in [('Incidence angle','inc'),('Emission angle','em'),('Scaled pixel width','res')]:
 val=page.split(k+'</th>')[1].split('<td>')[1].split('<')[0]
 print(k,val);h[key]=float(val.split()[0])
a=[z for z in a if z['id']!=h['id']]+[h]
(o/'candidates.json').write_text(json.dumps(a))
import numpy as np,cv2 as cv
sel=[h for h in a if h['id'][:-2] in ['M1243223980','M1521345601']]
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
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
Y,X=np.mgrid[3400:-3401:-5,-3400:3401:5].astype('f')
R=np.hypot(X,Y)/222
def mosaic(group):
 img=np.zeros_like(X)
 for h in group:
  w=h['w'];im=np.load(r/(h['id']+'.npy'),mmap_mode='r')
  A=cv.getPerspectiveTransform(np.float32(h['corners']),np.float32([[0,0],[w,0],[w,h['h']],[0,h['h']]]))
  l=max(0,int(A[1,2])-5200)
  xy=cv.perspectiveTransform(np.dstack([X,Y]),A)
  v=cv.remap(im,xy[:,:,0],xy[:,:,1]-l,cv.INTER_LINEAR).astype('f')
  img[v>0]=v[v>0]/np.median(v[v>0])
 return img
pre,post=[mosaic([h for h in sel if h['id'].startswith(k)]) for k in ['M124','M152']]
fig,ax=plt.subplots(1,3,figsize=(10.5,3.7),layout='constrained')
for i,(v,title) in enumerate([(pre,'A   3 March 2017'),(post,'B   25 December 2025')]):
 ax[i].imshow(v,cmap='gray',vmin=.6,vmax=1.55,extent=[-3.4,3.4,-3.4,3.4])
 ax[i].set(title=title,xlabel='East offset (km)',xticks=[-3,-2,-1,0,1,2,3])
 if i==0:ax[i].set_ylabel('North offset (km)')
 for k in [4,7,13]:ax[i].add_patch(plt.Circle((0,0),k*.222,fill=False,lw=.85,color='#ffc341'))
valid=(pre>0)&(post>0)
rows=[]
for k in range(4,13):
 a=(R>=k)&(R<k+1)
 rows.append([k,*[(v[a]>0).mean() for v in [pre,post,valid]]])
t=pd.DataFrame(rows,columns=['D','pre','post','common'])
print(t.round(4).to_string(index=False))
t.to_csv(o/'coverage.csv',index=False)
for j,col in enumerate(['pre','post','common']):
 ax[2].plot(t.D+.5,100*t[col],['o-','s--','x:'][j],label=['Before','After','Common'][j],color=['#137a75','#bd4823','#1a3045'][j])
ax[2].set(title='C   Nominal image support',xlabel='Distance (crater diameters)',ylabel='Positive samples (%)',xticks=[4.5,6.5,8.5,10.5,12.5],ylim=(0,105))
ax[2].legend(frameon=False)
for ext in ['png','pdf']:fig.savefig(o/('coverage.'+ext),dpi=320)
from PIL import Image
im=Image.open(o/'coverage.png');im.thumbnail((960,380));im.save(o/'preview.png')
pd.DataFrame(sel).to_csv(o/'selected.csv',index=False)
def features(v):
 a=np.uint8(np.clip((v-.5)*210,0,255))
 return cv.SIFT_create(8000,contrastThreshold=.02).detectAndCompute(a,np.uint8((v>0)&(R>4)))
k1,f1=features(pre);k2,f2=features(post)
matches=[m for m,n in cv.BFMatcher().knnMatch(f2,f1,k=2) if m.distance<.7*n.distance]
print('matches',len(matches))
if len(matches)>=20:
 x=np.float32([k2[m.queryIdx].pt for m in matches]);y=np.float32([k1[m.trainIdx].pt for m in matches])
 M,keep=cv.findHomography(x,y,cv.RANSAC,2)
 print('inliers',keep.sum(),'shift',np.median(y-x,axis=0)*5)
# Approximate center manually read at col 675, row 505 on first 1361-square preview
Y,X=np.mgrid[4900:-4901:-5,-4100:4101:5].astype('f')
R=np.hypot(X+25,Y-875)/222
pre,post=[mosaic([h for h in sel if h['id'].startswith(k)]) for k in ['M124','M152']]
def feat(v):
 z=np.log(np.maximum(v,.1))
 u=np.uint8(np.clip((z-cv.GaussianBlur(z,(0,0),3))*500+128,0,255))
 return cv.SIFT_create(20000,contrastThreshold=.025).detectAndCompute(u,cv.erode(np.uint8(v>0),np.ones((15,15),'uint8')))
a1,b1=feat(pre);a2,b2=feat(post)
matches=[m for m,n in cv.BFMatcher().knnMatch(b2,b1,k=2) if m.distance<.72*n.distance]
x=np.float32([a2[m.queryIdx].pt for m in matches]);y=np.float32([a1[m.trainIdx].pt for m in matches])
use=np.linalg.norm(x-[815,805],axis=1)>222
x=x[use];y=y[use]
train=(x[:,0]//100+x[:,1]//100)%2==0
M,inl=cv.findHomography(x[train],y[train],cv.RANSAC,2)
err=np.linalg.norm(cv.perspectiveTransform(x[:,None],M)[:,0]-y,axis=1)*5
print('train / inliers / test / median / p90 / within10m',train.sum(),inl.sum(),(~train).sum(),np.percentile(err[~train],[50,90]),(err[~train]<10).mean())
print('center',cv.perspectiveTransform(np.float32([[[815,805]]]),M))
pd.DataFrame(dict(x=x[:,0],y=x[:,1],train=train,error_m=err)).to_csv(o/'ties.csv',index=False)
np.savetxt(o/'warp.txt',M)
aligned=cv.warpPerspective(pre,M,(pre.shape[1],pre.shape[0]),flags=cv.INTER_LINEAR|cv.WARP_INVERSE_MAP)
fig,ax=plt.subplots(2,3,figsize=(10.5,6.65),layout='constrained')
for j,(v,title) in enumerate([(aligned,'2017-03-03'),(post,'2025-12-25')]):
 for i,n in enumerate([640,100]):
  a=ax[i,j];sub=v[805-n:806+n,815-n:816+n]
  ext=(n+.5)*5/1000
  a.imshow(np.log(np.maximum(sub,.1)),extent=[-ext,ext,-ext,ext],cmap='gray',vmin=-.48,vmax=.66 if i==0 else 1.48)
  a.set_title('ABDE'[2*i+j]+'   '+title,loc='left',weight='bold')
  if not i:
   for k in [4,7,13]:a.add_patch(plt.Circle((0,0),k*.222,fill=False,lw=.85,color='#ffc341'))
  else:a.add_patch(plt.Circle((0,0),.111,ls='--',fill=False,lw=.8,color='#ffc341'))
  if not j:a.set_ylabel('Grid north (km)')
  if i:a.set_xlabel('Grid east (km)')
valid=(aligned>0)&(post>0)
rows=[]
for k in range(4,13):
 mask=(R>=k)&(R<k+1)
 rows.append([k,*[(v[mask]>0).mean() for v in [aligned,post,valid]]])
t=pd.DataFrame(rows,columns=['D','before','after','common'])
print(t.round(3).to_string(index=False))
t.to_csv(o/'centered.csv',index=False)
a=ax[0,2]
for j,col in enumerate(['before','after','common']):
 a.plot(t.D+.5,t[col]*100,['o-','s--','x:'][j],label=col.title(),color=['#137a75','#bd4823','#1a3045'][j])
a.set(xlabel='Distance (crater diameters)',ylabel='Positive samples (%)',xticks=[4.5,6.5,8.5,10.5,12.5],ylim=(45,103))
a.set_title('C   Image coverage',loc='left',weight='bold')
a.legend(frameon=False,fontsize=8)
a=ax[1,2]
u=np.sort(err[~train]);a.step(u,np.arange(1,len(u)+1)/len(u)*100,color='#137a75')
a.set(xscale='log',xlabel='Residual (m)',ylabel='Cumulative share (%)',ylim=(0,102))
a.axhline(90,color='gray',ls=':')
a.set_title('F   Held-out matches',loc='left',weight='bold')
for ext in ['png','pdf']:fig.savefig(o/('centered.'+ext),dpi=320)
im=Image.open(o/'centered.png');im.thumbnail((980,700));im.save(o/'centered_preview.png')
# Separate transforms for each before/after sensor combination.
def labels(prefix):
 lab=np.zeros(X.shape,np.uint8)
 for h in sel:
  if h['id'].startswith(prefix):lab[mosaic([h])>0]=1 if h['id'][-2]=='L' else 2
 return lab
aa,bb=labels('M124'),labels('M152')
def lookup(lab,pts):
 u,v=np.rint(pts).astype(int).T
 return lab[v,u]
chips=10*lookup(aa,y)+lookup(bb,x)
summary=[];residual=np.full(len(x),np.nan)
for k in np.unique(chips):
 f=(chips==k)&train;tst=(chips==k)&~train
 if f.sum()<12:continue
 A,ins=cv.findHomography(x[f],y[f],cv.RANSAC,2)
 if A is None or ins.sum()<10:continue
 residual[tst]=np.linalg.norm(cv.perspectiveTransform(x[tst,None],A)[:,0]-y[tst],axis=1)*5
 summary.append([k,f.sum(),ins.sum(),tst.sum(),*np.percentile(residual[tst],[50,90])])
out=pd.DataFrame(summary,columns=['pair','train','inliers','test','median','p90'])
out.to_csv(o/'chips.csv',index=False)
print(out.to_string(index=False))
print('test N, quantiles',np.isfinite(residual).sum(),np.nanpercentile(residual,[50,90]))

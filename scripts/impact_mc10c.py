from pathlib import Path
import requests,re,shutil,os,subprocess,concurrent.futures as cf
r=Path('data/raw/impact/mc10b')
src=Path('data/interim/impact/mc10c')
b=Path('outputs/geometry/impact_mc10c_v1')
for folder in (src,b):folder.mkdir(exist_ok=True)
asp=Path.home()/'miniconda3/envs/asp'
env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'),PATH=str(asp/'bin')+':'+os.environ['PATH'],LC_ALL='C.UTF-8')
ids=[i+j+'E' for i in ['M1243223980','M1521345601'] for j in 'RL']
def call(i,k,cmd):
 p=b/(i+k+'.log')
 with p.open('a') as fp:
  print(*cmd,file=fp,flush=True)
  ret=subprocess.run(cmd,env=env,stdout=fp,stderr=subprocess.STDOUT,timeout=600)
 if ret.returncode:print(i,k,p.read_text()[-400:],flush=True)
 return ret.returncode==0
import struct
k=src/'kernels'
u='https://asc-isisdata.s3.us-west-2.amazonaws.com/usgs_data/lro/kernels/ck/moc42r_2017059_2017091_v01.bc'
def fetch(a,n):
 p=requests.get(u,headers={'Range':f'bytes={a}-{a+n-1}'},timeout=80)
 assert p.status_code==206 and len(p.content)==n and p.headers['Content-Range'].startswith(f'bytes {a}-')
 return p.content
out=k/'subset_moc42r_2017062.bc'
if not out.exists():
 raw=bytearray(fetch(0,208*1024))
 tt=510277512*65536+46611
 rec=207
 while rec:
  start=(rec-1)*1024
  seg=raw[start:start+2048] if rec==207 else fetch(start,2048)
  nxt,_,count=struct.unpack_from('<ddd',seg)
  for j in range(int(count)):
   off=24+40*j
   a,b1,obj,frame,typ,av,l,h=struct.unpack_from('<dd6i',seg,off)
   if a<tt and tt+12*65536<b1 and obj==-85000:
    print(rec,j,a,b1,l,h,flush=True)
    data=fetch((l-1)*8,(h-l+1)*8)
    L=len(raw)//8+1;H=L+h-l
    struct.pack_into('<iii',raw,76,207,207,H+1)
    off=206*1024
    raw[off:]=bytes(2048)
    struct.pack_into('<ddddd6i',raw,off,0.,0.,1.,a,b1,obj,frame,typ,av,L,H)
    raw[off+1024:off+1064]=seg[1024+40*j:1064+40*j]
    out.write_bytes(raw+data+bytes(-len(data)%1024))
    break
  if out.exists():break
  rec=int(nxt)
  assert rec and rec<500000
k=(src/'kernels').resolve()
def init(i):
 return call(i,'explicit',['spiceinit','from='+str(src/(i+'.cub')),'ck='+str(out.resolve()),'extra='+str(k/'lrolc_2017059_2017091_v01.bc'),'spk='+str(k/'fdf29r_2017060_2017091_v01.bsp')])
import rasterio as rio,numpy as np
with rio.open(asp/'data/base/dems/ldem_128ppd_Mar2011_clon180_radius_pad.cub') as ds:
 i,j=ds.index(*np.deg2rad([67.1765-180,1.3536])*1737400)
 win=rio.windows.Window(j-32,i-32,65,65)
 z=ds.read(1,window=win).astype('f4')*.5
 print(z[32,32],flush=True)
 if not (b/'height.tif').exists():
  with rio.open(b/'height.tif','w',driver='GTiff',width=65,height=65,count=1,transform=ds.window_transform(win),crs=ds.crs,dtype='float32',nodata=-32768) as dst:dst.write(z,1)
def project(i):
 cal=src/(i+'_cal.cub')
 if not cal.exists() and not call(i,'cal',['lronaccal','from='+str(src/(i+'.cub')),'to='+str(cal)]):return
 return call(i,'map',['mapproject_single','--threads','3','--tr','1','--t_srs','+proj=stere +lat_0=1.3536 +lon_0=67.1765 +k=1 +R=1737400 +units=m +no_defs','--t_projwin','-1500','-1500','1500','1500',str(b/'height.tif'),str(cal),str(b/(i+'_core.tif'))])

for i in ids:
 if not (b/(i+'_core.tif')).exists():
  assert (src/(i+'.cub')).exists(), 'Import the archived EDR with lronac2isis first'
  if not (src/(i+'_cal.cub')).exists():
   ok=init(i) if i in ids[:2] else call(i,'web',['spiceinit','from='+str(src/(i+'.cub')),'web=yes'])
   assert ok
  assert project(i)
import numpy as np,cv2 as cv,pandas as pd,rasterio as rio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
cv.setNumThreads(2)
Y,X=np.mgrid[-1500:1501,-1500:1501]
R=np.hypot(Y,X)
def get(i):
 with rio.open(b/(i+'_core.tif')) as ds:
  a=ds.read(1,masked=True).filled(0)
  print(i,ds.shape,(a>0).mean(),ds.transform.c,ds.transform.f)
  assert a.shape==R.shape and abs(ds.transform.c+1500)<1 and abs(ds.transform.f-1500)<1
  return np.where((a>0)&(a<2),a,0).astype('f')
a,c,e,h=map(get,ids)
pre=np.where(a>0,a,c);post=np.where(h>0,h,e)
def feat(v):
 mask=cv.erode(np.uint8(v>0),np.ones((35,35),'uint8'))
 mask[R<700]=0
 z=np.log(np.maximum(v,.0001))
 u=np.uint8(np.clip((z-cv.GaussianBlur(z,(0,0),4))*500+128,0,255))
 return cv.SIFT_create(14000,contrastThreshold=.025).detectAndCompute(u,mask)
k,f=feat(pre);l,t=feat(post)
matches=[m for m,n in cv.BFMatcher().knnMatch(t,f,k=2) if m.distance<.72*n.distance]
x=np.float32([l[m.queryIdx].pt for m in matches]);y=np.float32([k[m.trainIdx].pt for m in matches])
train=(x[:,0]//400+x[:,1]//400)%2==0
print(len(x),train.sum())
M,ins=cv.findHomography(x[train],y[train],cv.RANSAC,2)
delta=cv.perspectiveTransform(x[:,None],M)[:,0]-y
err=np.linalg.norm(delta,axis=1)
raw=np.linalg.norm(x-y,axis=1)
print('inliers',ins.sum(),'holdout',sum(~train),'raw',np.percentile(raw[~train],[50,90]),'fit',np.percentile(err[~train],[50,90]))
pd.DataFrame(dict(x=x[:,0],y=x[:,1],train=train,raw=raw,residual=err)).to_csv(b/'qc.csv',index=False)
np.savetxt(b/'transform.txt',M)
v=cv.warpPerspective(pre,M,(3001,3001),flags=cv.INTER_LINEAR|cv.WARP_INVERSE_MAP)
fig,axs=plt.subplots(1,3,figsize=(10.4,3.6),layout='constrained')
for ax,img,title in zip(axs,[v,post],['A   March 2017','B   December 2025']):
 img=img/np.median(img[img>0])
 ax.imshow(np.log(np.maximum(.01,img)),vmin=-.6,vmax=1.25,cmap='gray',extent=[-1500,1500,-1500,1500])
 for rad in [111,888,1332]:ax.add_patch(plt.Circle((0,0),rad,color='#ffb940',lw=.7,fill=False))
 ax.set_xlabel('East (m)');ax.set_title(title,loc='left',fontweight='bold')
axs[0].set_ylabel('North (m)')
ax=axs[-1]
for z,label,col in [(raw,'ASP only','#bd5125'),(err,'ASP + alignment','#006965')]:
 z=np.sort(z[~train])
 ax.step(np.maximum(z,.01),np.arange(1,len(z)+1)/len(z)*100,label=label,c=col)
ax.set(xscale='log',xlabel='Held-out residual (m)',ylabel='Cumulative share (%)')
ax.axhline(90,color='grey',ls=':');ax.axvline(1,color='grey',ls=':')
ax.set_title('C   Registration check',loc='left',fontweight='bold');ax.legend(loc='lower right',frameon=False,fontsize=8)
for ext in ['png','pdf']:fig.savefig(b/('core.'+ext),dpi=320)
from PIL import Image
im=Image.open(b/'core.png');im.thumbnail((930,350));im.save(b/'preview.png')

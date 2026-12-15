from pathlib import Path
import os,sys,subprocess,shutil,concurrent.futures as cf,re
asp=Path.home()/'miniconda3/envs/asp'
env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'),PATH=str(asp/'bin')+':'+os.environ['PATH'],LC_ALL='C.UTF-8')
src=Path('data/interim/impact/MIDAS-20130911')
a=Path('outputs/geometry/impact_camera_04B2_v1')
ids=['M1119014742LE','M1149637354LE']
import rasterio as rio,numpy as np
b=Path('outputs/geometry/impact_midas_v1')
import csv,json
from scipy.ndimage import gaussian_filter as blur,map_coordinates,uniform_filter
from scipy.signal import fftconvolve
from PIL import Image
def table(name,rows):
 with (b/name).open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def read(id):
 with rio.open(b/(id+'.tif')) as ds:
  im=ds.read(1,masked=True).filled(np.nan)
  print(ds.shape,ds.transform,np.isfinite(im).sum(),flush=True)
  assert ds.res==(1,1)
  return im,ds.profile
before,p=read(ids[0]);after,q=read(ids[1])
assert p['transform']==q['transform'] and before.shape==after.shape
iy,ix=np.indices(before.shape,dtype='f4')
X=ix+p['transform'].c+.5;Y=iy-p['transform'].f+.5
def dog(a):
 a=np.log(np.clip(np.nan_to_num(a,nan=.06),.015,.25))
 return blur(a,1.3)-blur(a,6)
def match(a,c):
 r=fftconvolve(c,a[::-1,::-1],mode='valid')
 sums=uniform_filter(c.astype(float),128)[64:-63,64:-63]
 ss=uniform_filter(c.astype(float)**2,128)[64:-63,64:-63]
 r=(r-a.sum()*sums)/np.sqrt(np.maximum(ss-sums**2,1e-15))/a.std()/a.size
 i,j=np.unravel_index(r.argmax(),r.shape)
 if min(i,j,128-i,128-j)<1:return [0,0,0]
 def off(x,y,z):return .5*(x-z)/(x+z-2*y)
 return [i-64+off(*r[i-1:i+2,j]),j-64+off(*r[i,j-1:j+2]),r[i,j]]
A,C=map(dog,[before,after])
pts=[]
for u,i in enumerate(range(200,len(A)-160,260)):
 for v,j in enumerate(range(200,A.shape[1]-160,260)):
  if np.hypot(X[i,j],Y[i,j])<850:continue
  if not np.isfinite(before[i-128:i+128,j-128:j+128]).all() or not np.isfinite(after[i-128:i+128,j-128:j+128]).all():continue
  pts.append([i,j,(u+v)%2,*match(A[i-64:i+64,j-64:j+64],C[i-128:i+128,j-128:j+128])])
t=np.array(pts)
design=np.column_stack([np.ones(len(t)),t[:,:2]])
train=(t[:,2]==0)&(t[:,5]>.45)
test=(t[:,2]==1)&(t[:,5]>.45)
print('ties',len(t),train.sum(),test.sum(),np.median(t[:,3:],0),flush=True)
assert min(train.sum(),test.sum())>=12
for _ in range(4):
 coef=np.linalg.lstsq(design[train],t[train,3:5],rcond=None)[0]
 err=np.linalg.norm(design@coef-t[:,3:5],axis=1)
 train &= err<max(1,3*np.median(err[train]))
print('check',coef,np.percentile(err[test],[50,90,100]),flush=True)
table('ties.csv',[dict(row=r[0],col=r[1],holdout=r[2],dy=r[3],dx=r[4],ncc=r[5],used=train[k],check=test[k],error=err[k]) for k,r in enumerate(t)])
dy,dx=[c[0]+c[1]*iy+c[2]*ix for c in coef.T]
aligned=map_coordinates(after,[iy+dy,ix+dx],order=1,cval=np.nan)
rad=np.hypot(X,Y)
ok=np.isfinite(before+aligned)&(before>.001)&(aligned>.001)
bg=ok&(rad>1100)&(rad<1500)
ratio=np.log(np.where(ok,aligned/before,1))
gain=np.median(ratio[bg]);ratio-=gain
score=uniform_filter(ratio**2,45)
score[~ok|(rad>1200)]=0
i,j=np.unravel_index(score.argmax(),score.shape)
print('peak row col xy',i,j,X[i,j],-Y[i,j],score[i,j]**.5,'gain',np.exp(gain),'missing',((~ok)&(rad<1400)).sum(),flush=True)
with rio.open(b/'aligned.tif','w',driver='GTiff',width=before.shape[1],height=len(before),dtype='float32',count=4,crs=p['crs'],transform=p['transform'],compress='deflate',nodata=np.nan) as ds:
 for k,im in enumerate([before,aligned,ratio,score],1):ds.write(np.where(ok,im,np.nan),k)
fig=[]
for im in [before,aligned,ratio]:
 patch=im[i-55:i+56,j-55:j+56]
 lo,hi=np.percentile(patch,[.5,99.7])
 fig.append(np.uint8(np.clip((patch-lo)*255/(hi-lo),0,255)))
Image.fromarray(np.hstack(fig)).resize((1332,444),0).save(b/'detail.png')
np.savez(b/'params.npz',coef=coef,i=i,j=j,gain=gain)

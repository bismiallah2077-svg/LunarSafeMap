from pathlib import Path
import numpy as np,cv2 as cv,pandas as pd,rasterio as rio
from scipy.ndimage import gaussian_filter as gf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
g=Path('outputs/geometry')
b=g/'impact_mc10d_v1'
ids=[i+j+'E' for i in ['M1243223980','M1521345601'] for j in 'RL']
cv.setNumThreads(2)
def read(i,step):
 f=(g/'impact_mc10c_v1'/(i+'_core.tif')) if step==1 else b/(i+'_wide.tif')
 with rio.open(f) as ds:
  v=ds.read(1,masked=True).filled(0)
  assert v.shape==(3001,3001) if step==1 else v.shape==(2801,2801)
  return np.where((v>0)&(v<2),v,0).astype('f')
def pair(step):
 A,C,E,H=[read(i,step) for i in ids]
 return np.where(A>0,A,C),np.where(H>0,H,E),np.uint8(A>0)+2*np.uint8(H>0)
def register(step):
 a,h,lab=pair(step)
 n=len(a);mid=n//2
 Y,X=np.mgrid[:n,:n].astype('f')
 qx=X-24/step;qy=Y-45/step
 a=cv.remap(a,qx,qy,cv.INTER_LINEAR)
 L=(lab//2)*2+cv.remap(lab%2,qx,qy,cv.INTER_NEAREST)
 def hp(im):
  z=np.log(np.maximum(im,.001))
  return np.clip(cv.GaussianBlur(z,(0,0),.9)-cv.GaussianBlur(z,(0,0),5),-.25,.25)
 u,v=hp(a),hp(h)
 rad=52;pad=24
 pts=[]
 for y in range(100,n-90,100):
  for x in range(100,n-90,100):
   if np.hypot(x-mid,y-mid)*step<700:continue
   s=np.s_[y-76:y+77,x-76:x+77]
   if (a[s]<=0).any() or (h[s]<=0).any() or L[s].min()!=L[s].max():continue
   t=cv.matchTemplate(u[s],v[y-rad:y+rad+1,x-rad:x+rad+1],cv.TM_CCOEFF_NORMED)
   _,cc,_,(j,i)=cv.minMaxLoc(t)
   if not (0<i<48 and 0<j<48):continue
   def sub(z):return .5*(z[0]-z[2])/(z[0]+z[2]-2*z[1]+1e-10)
   pts.append([x,y,L[y,x],j-pad+sub(t[i,j-1:j+2]),i-pad+sub(t[i-1:i+2,j]),cc,(x//400+y//400)%2==0])
 p=pd.DataFrame(pts,columns='x y chip dx dy cc train'.split())
 p['res']=np.nan;valid=np.zeros_like(a,bool)
 for k,t in p.groupby('chip'):
  f=t[t.train&(t.cc>=.45)]
  print('group',step,k,len(t),len(f))
  if len(f)<6:continue
  xy=f[['x','y']].values.astype('f');delta=f[['dx','dy']].values.astype('f')
  M,keep=cv.estimateAffine2D(xy,xy+delta,ransacReprojThreshold=2)
  if M is None or keep.sum()<5:continue
  M[:,:2]-=np.eye(2)
  txy=t[['x','y']].values
  pred=txy@M[:,:2].T+M[:,2]
  p.loc[t.index,'res']=np.linalg.norm(t[['dx','dy']].values-pred,axis=1)*step
  from scipy.interpolate import RBFInterpolator
  from scipy.spatial import cKDTree
  dist,idx=cKDTree(xy).query(xy,k=min(6,len(f)))
  good=np.linalg.norm(delta-np.median(delta[idx],axis=1),axis=1)<3
  if good.sum()<5:continue
  model=RBFInterpolator(xy[good]/100,delta[good],smoothing=.2)
  pred=model(txy/100)
  p.loc[t.index,'local']=np.linalg.norm(t[['dx','dy']].values-pred,axis=1)*step
  mask=L==k
  gy,gx=np.mgrid[:n:25,:n:25]
  field=model(np.c_[gx.ravel(),gy.ravel()]/100).reshape((*gx.shape,2)).astype('f')
  shift=cv.remap(field,X/25,Y/25,cv.INTER_LINEAR,borderMode=cv.BORDER_REPLICATE)
  X[mask]+=shift[:,:,0][mask];Y[mask]+=shift[:,:,1][mask]
  valid|=mask
 p.to_csv(b/f'ties{step}.csv',index=False)
 for cc in [.35,.45,.6]:
  subp=p[(~p.train)&(p.cc>=cc)]
  print('QC',step,cc,len(subp),subp.res.count(),subp.res.quantile([.5,.9]).values,subp.local.quantile([.5,.9]).values)
 mask=valid&(a>0)&(h>0)&(cv.remap(L,X,Y,cv.INTER_NEAREST)==L)
 aa=cv.remap(a,X,Y,cv.INTER_LINEAR)
 mask=mask&(aa>0)
 mask=cv.erode(np.uint8(mask),np.ones((9,9),'uint8')).astype(bool)
 np.savez(b/f'pair{step}.npz',a=aa,h=h,mask=mask)
import sys
for step in map(int,sys.argv[1:]):register(step)

def refine(step):
 a,h,lab=pair(step)
 n=len(a);mid=n//2
 Y,X=np.mgrid[:n,:n].astype('f')
 qx=X-24/step;qy=Y-45/step
 a=cv.remap(a,qx,qy,cv.INTER_LINEAR)
 L=(lab//2)*2+cv.remap(lab%2,qx,qy,cv.INTER_NEAREST)
 def hp(im):
  z=np.log(np.maximum(im,.001))
  return np.clip(cv.GaussianBlur(z,(0,0),.9)-cv.GaussianBlur(z,(0,0),5),-.25,.25)
 u,v=hp(a),hp(h)
 rad=30;pad=12
 pts=[]
 for y in range(60,n-60,50):
  for x in range(60,n-60,50):
   if np.hypot(x-mid,y-mid)*step<700:continue
   s=np.s_[y-42:y+43,x-42:x+43]
   if (a[s]<=0).any() or (h[s]<=0).any() or L[s].min()!=L[s].max():continue
   t=cv.matchTemplate(u[s],v[y-rad:y+rad+1,x-rad:x+rad+1],cv.TM_CCOEFF_NORMED)
   _,cc,_,(j,i)=cv.minMaxLoc(t)
   if not (0<i<24 and 0<j<24):continue
   def sub(z):return .5*(z[0]-z[2])/(z[0]+z[2]-2*z[1]+1e-10)
   pts.append([x,y,L[y,x],j-pad+sub(t[i,j-1:j+2]),i-pad+sub(t[i-1:i+2,j]),cc,(x//150+y//150)%2==0])
 p=pd.DataFrame(pts,columns='x y chip dx dy cc train'.split())
 p['res']=np.nan;valid=np.zeros_like(a,bool)
 for k,t in p.groupby('chip'):
  f=t[t.train&(t.cc>=.45)]
  print('group',step,k,len(t),len(f))
  if len(f)<6:continue
  xy=f[['x','y']].values.astype('f');delta=f[['dx','dy']].values.astype('f')
  M,keep=cv.estimateAffine2D(xy,xy+delta,ransacReprojThreshold=2)
  if M is None or keep.sum()<5:continue
  M[:,:2]-=np.eye(2)
  txy=t[['x','y']].values
  pred=txy@M[:,:2].T+M[:,2]
  p.loc[t.index,'res']=np.linalg.norm(t[['dx','dy']].values-pred,axis=1)*step
  from scipy.interpolate import RBFInterpolator
  from scipy.spatial import cKDTree
  dist,idx=cKDTree(xy).query(xy,k=min(6,len(f)))
  good=np.linalg.norm(delta-np.median(delta[idx],axis=1),axis=1)<3
  if good.sum()<5:continue
  model=RBFInterpolator(xy[good]/100,delta[good],smoothing=.07)
  pred=model(txy/100)
  p.loc[t.index,'local']=np.linalg.norm(t[['dx','dy']].values-pred,axis=1)*step
  mask=L==k
  gy,gx=np.mgrid[:n:25,:n:25]
  field=model(np.c_[gx.ravel(),gy.ravel()]/100).reshape((*gx.shape,2)).astype('f')
  shift=cv.remap(field,X/25,Y/25,cv.INTER_LINEAR,borderMode=cv.BORDER_REPLICATE)
  X[mask]+=shift[:,:,0][mask];Y[mask]+=shift[:,:,1][mask]
  valid|=mask
 p.to_csv(b/f'dense{step}.csv',index=False)
 for cc in [.35,.45,.6]:
  subp=p[(~p.train)&(p.cc>=cc)]
  print('QC',step,cc,len(subp),subp.res.count(),subp.res.quantile([.5,.9]).values,subp.local.quantile([.5,.9]).values)
 mask=valid&(a>0)&(h>0)&(cv.remap(L,X,Y,cv.INTER_NEAREST)==L)
 aa=cv.remap(a,X,Y,cv.INTER_LINEAR)
 mask=mask&(aa>0)
 mask=cv.erode(np.uint8(mask),np.ones((9,9),'uint8')).astype(bool)
 np.savez(b/f'fine{step}.npz',a=aa,h=h,mask=mask)

if '3' in sys.argv:refine(3)

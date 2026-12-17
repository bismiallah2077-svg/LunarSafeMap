from pathlib import Path
import json,numpy as np,cv2 as cv
g=Path('outputs/geometry')
o=g/'impact_mc10g_v1';o.mkdir(exist_ok=True)
r=Path('data/raw/impact/mc10g');r.mkdir(parents=True,exist_ok=True)
a=json.loads((g/'impact_mc10b_v1/candidates.json').read_text())
ids=['M1113730318LC','M1542395927RC','M1529539464RC','M1542395927LC','M1529539464LC']
sel=[next(h for h in a if h['id']==i) for i in ids]
import pandas as pd
from PIL import Image
cv.setNumThreads(3)
n=3201
Y,X=np.mgrid[:n,:n].astype('f')
def project(h):
 w=h['w'];hh=h['h']
 A=cv.getPerspectiveTransform(np.float32(h['corners']),np.float32([[0,0],[w,0],[w,hh],[0,hh]]))
 l=max(0,int(A[1,2])-5200)
 im=np.load(r/(h['id']+'.npy'),mmap_mode='r')
 xy=cv.perspectiveTransform(np.dstack([(X-1600)*2,(1600-Y)*2]),A)
 v=cv.remap(im,xy[:,:,0],xy[:,:,1]-l,cv.INTER_LINEAR).astype('f')
 return v/np.median(v[v>0])
def stretch(a):
 return np.uint8(np.clip(75+85*np.log(np.maximum(.01,a)),0,255))
from scipy.interpolate import RBFInterpolator
def feat(v):
 z=np.log(np.maximum(v,.01))
 u=np.uint8(np.clip((z-cv.GaussianBlur(z,(0,0),4))*500+128,0,255))
 return cv.SIFT_create(26000,contrastThreshold=.015).detectAndCompute(u,cv.erode(np.uint8(v>.12),np.ones((35,35),'uint8')))
ref=project(sel[0]);k,f=feat(ref)
rows=[]
for j,h in enumerate(sel[1:]):
 v=project(h);l,t=feat(v)
 matches=[m for m,n in cv.BFMatcher().knnMatch(t,f,k=2) if m.distance<.75*n.distance]
 x=np.float32([k[m.trainIdx].pt for m in matches]);y=np.float32([l[m.queryIdx].pt for m in matches])
 train=(x[:,0]//200+x[:,1]//200)%2==0
 M,ins=cv.findHomography(x[train],y[train],cv.RANSAC,4)
 pred=cv.perspectiveTransform(x[:,None],M)[:,0]
 err=np.linalg.norm(pred-y,axis=1)*2
 print(h['id'],len(x),ins.sum(),np.percentile(err[~train],[50,90]),flush=True)
 if j<2:
  center=cv.perspectiveTransform(np.float32([[[1727,1617] if j==0 else [1569,1153]]]),np.linalg.inv(M))[0,0]
  print('center',center,flush=True)
 good=train&(err<12)
 if good.sum()<8:continue
 rb=RBFInterpolator(x[good]/100,y[good]-pred[good],smoothing=.5,neighbors=min(45,good.sum()))
 err2=np.linalg.norm(pred+rb(x/100)-y,axis=1)*2
 print('local',np.percentile(err2[~train],[50,90]),flush=True)
 rows.append([h['id'],len(x),sum(~train),*np.percentile(err[~train],[50,90]),*np.percentile(err2[~train],[50,90])])
 grid=np.dstack([X,Y]);xy=cv.perspectiveTransform(grid,M)
 delta=rb(grid[::40,::40].reshape(-1,2)/100).reshape(81,81,2).astype('f')
 dv=cv.remap(delta,grid/40,None,cv.INTER_LINEAR)
 w=cv.remap(v,xy+dv,None,cv.INTER_LINEAR)
 np.save(o/(h['id']+'.npy'),w)
np.save(o/'before.npy',ref)
pd.DataFrame(rows,columns='id matches held median p90 local_med local_p90'.split()).to_csv(o/'qc.csv',index=False)

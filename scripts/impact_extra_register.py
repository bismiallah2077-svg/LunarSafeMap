from pathlib import Path
import pandas as pd,json,urllib.request as u,re,concurrent.futures as cf
root=Path('data/raw/impact/extra_v1')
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
N=3000
y,x=np.ogrid[-1500:1500,-1500:1500]
rad=np.hypot(x,y)
def project(v):
 A,l,h=geom(v)
 raw=np.memmap(file(v),dtype='<i2',mode='r',shape=(h-l,v['w']))
 T=np.array([[1,0,0],[0,1,-l],[0,0,1]])@A@np.array([[1,0,-1500],[0,-1,1500],[0,0,1]])
 im=cv.warpPerspective(np.maximum(raw,0),T,(N,N),flags=cv.WARP_INVERSE_MAP|cv.INTER_LINEAR)
 # Conservative deep shadow proxy, suppress invalid boundaries
 im[im<.15*np.median(im[im>0])]=0
 return im
def features(im):
 vals=im[::8,::8]
 a,b=np.percentile(vals[vals>0],[1,99])
 g=np.clip((im.astype('f')-a)*240/(b-a),0,255).astype('uint8')
 mask=cv.erode((im>0).astype('uint8'),np.ones((21,21),'uint8'))
 mask[rad<500]=0
 k,d=cv.SIFT_create(12000,contrastThreshold=.025).detectAndCompute(g,mask)
 return np.float32([i.pt for i in k]),d
dest=out
dest.mkdir(exist_ok=True)
def check(i):
 a,b=map(project,json.loads((out/f'{i}.json').read_text()))
 u1,d=features(a)
 u2,e=features(b)
 matches=[m for m,n in cv.FlannBasedMatcher(dict(algorithm=1,trees=5),dict(checks=64)).knnMatch(d,e,k=2) if m.distance<.72*n.distance]
 P=np.float32([u1[m.queryIdx] for m in matches])
 Q=np.float32([u2[m.trainIdx] for m in matches])
 train=((P[:,0]//400+P[:,1]//400)%2==0)
 M,inl=cv.findHomography(Q[train],P[train],cv.RANSAC,2)
 assert M is not None and inl.sum()>=20,'few training ties'
 Z=cv.perspectiveTransform(Q[:,None,:],M)[:,0,:]
 old=np.linalg.norm(Z-P,axis=1)
 # Smooth inverse displacement on 25 m nodes, robust training only
 idx=train & (old<12)
 g=np.clip(np.rint(P[idx]/25).astype(int),0,120)
 delta=Z[idx]-P[idx]
 weights=np.ones(len(g))
 for _ in range(4):
  bins=np.zeros((121,121,3),float)
  np.add.at(bins,(g[:,1],g[:,0]),np.c_[delta,weights*0+1]*weights[:,None])
  smooth=cv.GaussianBlur(bins,(0,0),9,borderType=cv.BORDER_CONSTANT)
  field=smooth[:,:,:2]/(smooth[:,:,2:]+1e-7)
  weights=1/np.maximum(1,np.linalg.norm(delta-field[g[:,1],g[:,0]],axis=1)/.7)
 field=field.astype('f')
 def warp(t):
  shift=cv.remap(field,t/25,None,cv.INTER_LINEAR).reshape(t.shape)
  return cv.perspectiveTransform((t+shift).reshape(-1,1,2),np.linalg.inv(M)).reshape(t.shape)
 # invert the smooth displacement for forward errors
 R=Z.copy()
 for _ in range(5):R=Z-cv.remap(field,R[:,None,:]/25,None,cv.INTER_LINEAR,borderMode=cv.BORDER_REPLICATE)[:,0]
 err=np.linalg.norm(R-P,axis=1)
 w=np.empty_like(b)
 for j in range(0,N,100):
  t=np.indices((100,N),dtype='f')[::-1].transpose(1,2,0).copy()
  t[:,:,1]+=j
  w[j:j+100]=cv.remap(b,warp(t),None,cv.INTER_LINEAR)
 good=cv.erode(((a>0)&(w>0)).astype('uint8'),np.ones((3,3),'uint8'))
 area,bg=[good[(rad>=lo)&(rad<hi)].mean() for lo,hi in [(20,400),(1100,1450)]]
 near=(~train)&(np.linalg.norm(P-1500,axis=1)<800)
 p=lambda z:np.quantile(z,.9) if len(z) else np.nan
 if p(err[~train])<=1 and area>=.95 and bg>=.5 and (~train).sum()>=20:
  np.savez(dest/f'pair{i}.npz',a=a,b=w,good=good)
 np.savez(dest/f'model{i}.npz',field=field,M=M,P=P,Q=Q,train=train,old=old,new=err)
 return dict(record=i,old=p(old[~train]),local=p(err[~train]),near_n=near.sum(),near_old=p(old[near]),near_new=p(err[near]),area=area,bg=bg,center_shift=np.linalg.norm(field[60,60]),passed=p(err[~train])<=1 and area>=.95 and bg>=.5 and (~train).sum()>=20)

import time
def work(i):
 try:
  cv.setRNGSeed(614)
  result=check(i)
 except Exception as exc:result=dict(record=i,passed=False,error=repr(exc))
 pd.DataFrame([result]).to_csv(out/f'qc{i}.csv',index=False)
 print(i,result['passed'],flush=True)
if __name__=='__main__':
 seen=set()
 with cf.ProcessPoolExecutor(2) as pool:
  for step in range(360):
   for i in ids:
    if i in seen or (out/f'qc{i}.csv').exists():continue
    vs=json.loads((out/f'{i}.json').read_text())
    if all(file(v).exists() and file(v).stat().st_size==(geom(v)[2]-geom(v)[1])*v['w']*2 for v in vs):
     pool.submit(work,i)
     seen.add(i)
   if all(i in seen or (out/f'qc{i}.csv').exists() for i in ids) or (out/'fetch.done').exists():break
   time.sleep(5)

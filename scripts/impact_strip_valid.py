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
 w=cv.warpPerspective(b,M,(N,N))
 good=cv.erode(((a>0)&(w>0)).astype('uint8'),np.ones((3,3),'uint8'))
 area,bg=[good[(rad>=lo)&(rad<hi)].mean() for lo,hi in [(20,400),(1100,1450)]]
 errs=np.linalg.norm(cv.perspectiveTransform(Q[:,None,:],M)[:,0,:]-P,axis=1)
 t=pd.DataFrame(dict(x=P[:,0],y=P[:,1],train=train,error=errs))
 t.to_csv(out/f'vties{i}.csv',index=False)
 v=t[~train]
 p90=v.error.quantile(.9)
 np.save(out/f'vH{i}.npy',M)
 return dict(record=i,fit=int(inl.sum()),test=len(v),p90=p90,area=area,bg=bg,prelim=len(v)>=20 and p90<=1 and area>=.95 and bg>=.5)
result=out/'vregistration.csv'
rows=pd.read_csv(result).to_dict('records') if result.exists() else []
for i in ids:
 if any(row["record"]==i for row in rows):continue
 if not all(file(v).exists() for v in json.loads((out/f'{i}.json').read_text())):continue
 try:
  cv.setRNGSeed(614)
  row=check(i)
  print(row,flush=True)
 except Exception as exc:row=dict(record=i,error=str(exc)[:130]);print(row,flush=True)
 rows.append(row)
 pd.DataFrame(rows).to_csv(out/'vregistration.csv',index=False)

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
dest=out.parent/'impact_06C_v1'
dest.mkdir(exist_ok=False)
src=out.parent/'impact_06B_local_v2'
rows=[]
tiles=[]
for i in pd.read_csv(src/'compare.csv').query('passed').record:
 a,b=map(project,json.loads((out/f'{i}.json').read_text()))
 z=np.load(src/f'model{i}.npz')
 M,field=z['M'],z['field']
 def warp(t):
  shift=cv.remap(field,t/25,None,cv.INTER_LINEAR).reshape(t.shape)
  return cv.perspectiveTransform((t+shift).reshape(-1,1,2),np.linalg.inv(M)).reshape(t.shape)
 w=np.empty_like(b)
 for j in range(0,N,100):
  t=np.indices((100,N),dtype='f')[::-1].transpose(1,2,0).copy()
  t[:,:,1]+=j
  w[j:j+100]=cv.remap(b,warp(t),None,cv.INTER_LINEAR)
 good=cv.erode(((a>0)&(w>0)).astype('uint8'),np.ones((3,3),'uint8'))
 np.savez(dest/f'pair{i}.npz',a=a,b=w,good=good)
 diff=np.log(np.maximum(w,1).astype('f')/np.maximum(a,1))
 diff-=np.median(diff[good>0])
 score=cv.blur(np.minimum(abs(diff),.6),(15,15))
 score[(rad>400)|(cv.erode(good,np.ones((25,25),'uint8'))==0)]=0
 strip=[]
 for k in range(4):
  y0,x0=np.unravel_index(score.argmax(),score.shape)
  rows.append(dict(record=i,rank=k+1,x=x0,y=y0,score=score[y0,x0]))
  box=np.s_[y0-50:y0+50,x0-50:x0+50]
  imgs=[]
  for v in [a[box],w[box]]:
   l,h=np.percentile(v,[1,99])
   imgs.append(np.clip((v.astype('f')-l)*255/(h-l+1),0,255))
  strip.append(np.hstack(imgs+[np.clip(128+diff[box]*400,0,255)]))
  score[y0-45:y0+46,x0-45:x0+46]=0
 tiles.append(np.hstack(strip))
 print(i,flush=True)
cv.imwrite(str(dest/'review.png'),np.vstack(tiles).astype('uint8'))
pd.DataFrame(rows).to_csv(dest/'peaks.csv',index=False)

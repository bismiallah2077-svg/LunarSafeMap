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
def stress():
 rows=[]
 for step,prefix in [(1,'pair'),(3,'fine')]:
  z=np.load(b/f'{prefix}{step}.npz')
  A,H,M=z['a'],z['h'],z['mask']
  preR=read(ids[0],step)
  postL=read(ids[3],step)
  single=cv.erode(np.uint8((preR>0)&(postL>0)),np.ones((int(180/step)+1,)*2,np.uint8))>0
  Y,X=np.mgrid[:len(A),:len(A)].astype('f')
  X=(X-len(A)//2)*step-40;Y=(Y-len(A)//2)*step-40
  rr=np.hypot(X,Y)/222
  ang=np.degrees(np.arctan2(X,-Y))%360
  base=cv.erode(np.uint8(M&(A>.008)&(H>.008)),np.ones((int(28/step)+1,)*2,np.uint8))>0
  if step==3:
   for q in [1,0]:
    d=pd.read_csv(b/'dense3.csv')
    f=d[d.train&(d.cc>=.45)];z1=d[(~d.train)&(d.cc>=.45)]
    from scipy.spatial import cKDTree
    dist=cKDTree(f[['x','y']]).query(z1[['x','y']],p=np.inf)[0]
    print('separated',sum(dist>84),z1.local[dist>84].quantile([.5,.9]).values)
    break
  for dx,dy in [(0,0),(3,0),(-3,0),(0,3),(0,-3)]:
   h=np.roll(H,(dy//step,dx//step),axis=(0,1))
   ratio=np.log(np.maximum(h,.001)/np.maximum(A,.001))
   v=cv.GaussianBlur(ratio,(0,0),5/step)-float(ref0)
   for high in ([6] if step==1 else [6,9]):
    for chip in [False,True]:
     m=base&(rr>=4)&(rr<high)
     if chip:m&=single
     row=[step,dx,dy,high,chip]
     for start in [60,210]:
      group=(rr>=4)&(rr<high)&(ang>=start)&(ang<start+30)
      vals=abs(v[m&group])
      row.extend([len(vals)/group.sum(),vals.mean() if len(vals) else np.nan])
     rows.append(row)
 out=pd.DataFrame(rows,columns='step dx dy high single east_fraction east sw_fraction sw'.split())
 out['ratio']=out.east/out.sw
 out.to_csv(b/'stress.csv',index=False)
 print(out.groupby(['step','high','single']).agg({'east_fraction':'min','sw_fraction':'min','ratio':['min','max']}).round(3).to_string())
ref0=pd.read_csv(b/'profiles.csv').query("setting=='fine_5_14'").reference.iloc[0]
stress()
A,C,E,H=[read(i,3) for i in ids]
Y,X=np.mgrid[-4200:4201:3,-4200:4201:3].astype('f')
R=np.hypot(X-40,Y-40)/222
az=np.degrees(np.arctan2(X-40,40-Y))%360
overlap=(A>.008)&(C>.008)
v=np.log(np.maximum(C,.001)/np.maximum(A,.001))
for lo,hi in [(4,9),(9,13),(13,18)]:
 keep=overlap&(R>=lo)&(R<hi)
 print('pre overlap',lo,keep.sum(),np.median(v[keep]))
bias=np.median(v[overlap&(R>=4)&(R<13)])
z=np.load(b/'fine3.npz');im=z['a'];post=z['h']
ok=cv.erode(np.uint8(z['mask']&(im>.008)&(post>.008)),np.ones((11,11),'uint8'))>0
chip=cv.remap(np.uint8(A>0),X/3+1400-8,Y/3+1400-15,cv.INTER_NEAREST)
ratio=cv.GaussianBlur(np.log(np.maximum(post,.001)/np.maximum(im,.001)),(0,0),5/3)
rows=[]
for lab,L in [('baseline',ratio),('overlap',ratio+(chip==0)*bias),('local',ratio.copy())]:
 B=ok&(R>=14)&(R<17)
 ref=np.median(L[B])
 if lab=='local':
  for i in [0,1]:
   m=B&(chip==i)&(H>0)
   print(i,m.sum(),np.median(ratio[m]))
   L[chip==i]-=np.median(ratio[m])-ref
 for k in [60,210]:
  sel=ok&(R>=4)&(R<9)&(az>=k)&(az<k+30)
  rows.append([lab,k,(chip[sel]==0).mean(),abs(L[sel]-ref).mean()])
t=pd.DataFrame(rows,columns='method azimuth pre_left_fraction amplitude'.split())
print(t.to_string(index=False))
t.to_csv(b/'gain.csv',index=False)

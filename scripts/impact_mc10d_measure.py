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
import sys
D=222
def grid(step,kind,sigma=5):
 z=np.load(b/f'{kind}{step}.npz')
 ix=np.rint(np.arange(-1,1.0001,1/(290 if step==1 else 800))*(1450 if step==1 else 4000)/step).astype(int)
 ix=np.arange(-290,291)*5 if step==1 else np.arange(-800,801)*5
 def get(a):
  return cv.remap(a,X/step+len(a)//2,Y/step+len(a)//2,cv.INTER_LINEAR)
 X,Y=np.meshgrid(ix.astype('f'),ix.astype('f'))
 wt=get(z['mask'].astype('f'))>.999
 A,H=[get(cv.GaussianBlur(z[k],(0,0),1.5/step)) for k in ['a','h']]
 wt&=(A>.008)&(H>.008)
 support=gf(wt.astype('f'),sigma/5)
 v=gf(np.log(np.maximum(H,.001)/np.maximum(A,.001))*wt,sigma/5)/np.maximum(support,.001)
 return X,Y,np.where(wt&(support>.99),v,np.nan)
def summarize(X,Y,v,cx,cy,ref,mode):
 r=np.hypot(X-cx,Y-cy)/D
 a=np.degrees(np.arctan2(X-cx,cy-Y))%360
 w=v-ref
 valid=np.isfinite(v)
 bins=np.minimum((a//10).astype(int),35)
 high=6 if len(v)<700 else 13
 ind=(r>=4)&(r<high)
 code=(np.floor(r[ind]).astype(int)-4)*36+bins[ind]
 total=np.bincount(code,minlength=(high-4)*36)
 counts=np.bincount(code,weights=valid[ind],minlength=len(total))
 common=np.all((counts/total).reshape(-1,36)>=.95,axis=0)
 for k in range(4,high):
  ring=(r>=k)&(r<k+1)
  for method in ['available','shared']:
   mask=valid&ring
   if method=='shared':mask&=common[bins]
   vals=w[mask]
   u=abs(vals)
   vec=(u*np.exp(1j*np.radians(a[mask]))).sum()/u.sum()
   rows.append([mode,method,k,mask.sum()/ring.sum(),common.sum(),ref,u.mean(),np.maximum(vals,0).mean(),np.maximum(-vals,0).mean(),abs(vec),np.angle(vec,deg=True)%360])
 return w,ind,common
rows=[]
for kind,sm in [('fine',5),('pair',5),('fine',10)]:
 X,Y,v=grid(3,kind,sm)
 r=np.hypot(X-40,Y-40)/D
 for lo,hi in [(14,17),(13,15),(15,18)]:
  ref=np.nanmedian(v[(r>=lo)&(r<hi)])
  name=f'{kind}_{sm}_{lo}'
  w,ind,common=summarize(X,Y,v,40,40,ref,name)
  if name=='fine_5_14':
   V=w.copy();ref0=ref;valid=np.isfinite(w)&ind
   print('bg',ref,np.nanpercentile(abs(w[(r>=lo)&(r<hi)]),99),'common',np.where(common)[0])
   for dx,dy in [(0,0),(35,40),(45,40),(40,35),(40,45)]:summarize(X,Y,v,dx,dy,ref,f'center_{dx}_{dy}')
   for sign in [1,-1]:
    print('area',sign,np.sum(valid&(sign*w>np.nanpercentile(abs(w[(r>=lo)&(r<hi)]),99)))*25)
x,y,z=grid(1,'pair')
sel=(np.hypot(x-40,y-40)>=4*D)&(np.hypot(x-40,y-40)<6*D)
offset=np.nanmedian(z[sel]-V[510:1091,510:1091][sel])
print('offset',offset)
summarize(x,y,z,40,40,offset,'core')
t=pd.DataFrame(rows,columns='setting support k fraction sectors reference absolute bright dark concentration angle'.split())
t.to_csv(b/'profiles.csv',index=False)
print(t.query("setting in ['core','fine_5_14'] and support=='available'").round(5).to_string(index=False))
summary=[]
for (m,n),p in t.groupby(['setting','support']):
 if len(p)!=9:continue
 a=p.absolute.to_numpy();c=a[:3].mean()-a[-3:].mean()
 summary.append([m,n,np.polyfit(np.log(p.k+.5),np.log(a),1)[0],c,a.mean(),p.bright.mean()/a.mean(),a[-1]/a[:3].mean()])
u=pd.DataFrame(summary,columns='setting support slope contrast mean bright_share last'.split())
u.to_csv(b/'summary.csv',index=False)
print(u[u.support=='shared'].round(4).to_string(index=False))
np.save(b/'change.npy',V)

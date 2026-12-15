"""Recheck optical changes without fitting any additional displacement."""
from pathlib import Path
import numpy as np,pandas as pd,cv2 as cv,sys
from scipy.ndimage import gaussian_filter as gf
cv.setNumThreads(1)
base=Path('outputs/geometry')
old=base/'impact_06C_v1'
extra=base/'impact_extra_v1'
dest=base/'impact_strengthen_v1'
dest.mkdir(exist_ok=True)
D=pd.read_csv(base/'impact_06A_v1/audit.csv').set_index('record').diam_m
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
R=np.hypot(X,Y)
zone=(R>=20)&(R<400)
def hp(im):
 t=np.log(np.maximum(im.astype('f'),1))
 return gf(t,1)-gf(t,5)
def peak(a,b):
 f=cv.matchTemplate(b,a,cv.TM_CCOEFF_NORMED)
 j,k=np.unravel_index(f.argmax(),f.shape)
 if min(j,k,10-j,10-k)==0:return 0,np.nan,np.nan
 def off(l,c,r):return .5*(l-r)/(l-2*c+r-1e-10)
 return f[j,k],k-5+off(*f[j,k-1:k+2]),j-5+off(*f[j-1:j+2,k])
def audit(i,x,y,source):
 z=np.load(source/f'pair{i}.npz')
 a,b=z['a'],z['b']
 mask=z['good']
 sa,sb=[hp(t[y-260:y+261,x-260:x+261]) for t in (a,b)]
 check=[]
 for dx in range(-216,217,36):
  for dy in range(-216,217,36):
   radius=np.hypot(dx,dy)
   if not 55<=radius<=220:continue
   j,k=260+dy,260+dx
   if not mask[y+dy-20:y+dy+21,x+dx-20:x+dx+21].all():continue
   win=np.s_[j-15:j+16,k-15:k+16]
   large=np.s_[j-20:j+21,k-20:k+21]
   f,u,v=peak(sa[win],sb[large])
   g,m,n=peak(sb[win],sa[large])
   ok=min(f,g)>=.7 and np.hypot(u+m,v+n)<=.5
   check.append([i,dx,dy,radius,min(f,g),ok,u,v,np.hypot(u,v)])
 cc=pd.DataFrame(check,columns='record dx dy r corr valid u v residual'.split())
 cc.to_csv(dest/f'windows{i}.csv',index=False)
 def sample(t):return cv.remap(t,(X+x).astype('f'),(Y+y).astype('f'),cv.INTER_NEAREST)
 A,B=[sample(cv.GaussianBlur(im.astype('f'),(9,9),1.5)) for im in (a,b)]
 valid=sample(cv.erode(mask,np.ones((9,9),'uint8')))>0
 weight=gf(valid.astype(float),1)
 ok=valid&(weight>.99)
 d=D[i]; roi=zone&ok
 entries=[]
 for ux,uy in [(0,0),(1,0),(0,1),(-1,0),(0,-1)]:
  if ux or uy:
   post=cv.remap(blur,(X+x+ux).astype('f'),(Y+y+uy).astype('f'),cv.INTER_NEAREST)
  else:
   post=B
   blur=cv.GaussianBlur(b.astype('f'),(9,9),1.5)
  w=gf(np.log(np.maximum(post,1)/np.maximum(A,1))*valid,1)/np.maximum(weight,.001)
  for low,high in [(1100,1450),(850,1200)]:
   ring=(R>=low)&(R<high)
   bg=ring&ok
   v=w-np.median(w[bg])
   t=np.percentile(abs(v[bg]),99)
   net=25*((abs(v[roi])>t).sum()-roi.sum()*(abs(v[bg])>t).mean())
   entries.append([i,d,ux,uy,low,roi.sum()/zone.sum(),bg.sum()/ring.sum(),abs(v[roi]).mean(),net,t])
   if low==1100 and not (ux or uy):
    np.savez(dest/f'surface{i}.npz',v=w,mask=ok)
 tab=pd.DataFrame(entries,columns='record D ux uy low area bg I A threshold'.split())
 tab.to_csv(dest/f'metrics{i}.csv',index=False)
 print(i,len(cc),cc.valid.sum(),cc[cc.valid].residual.quantile(.9),tab.I.iloc[0],flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:
  for t in pd.read_csv(old/'measure.csv').itertuples():audit(t.record,t.x,t.y,old)
 else:
  for t in pd.read_csv(sys.argv[1]).itertuples():audit(t.record,t.x,t.y,extra)

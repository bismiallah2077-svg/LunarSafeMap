from pathlib import Path
import requests,re,concurrent.futures as cf,json,sys,subprocess
b=Path('outputs/geometry/impact_05DE_v1')
raw=Path('data/raw/impact/05DE')
site='https://data.lroc.im-ldi.com'

keys=['NAC_DTM_SEPTIMPACT_E172S3396','NAC_PHO_E207N3357_M183689789L','NAC_PHO_E207N3357_M1129645568L']
import numpy as np
from scipy.ndimage import gaussian_filter as gf,uniform_filter,map_coordinates
import csv
def load(k):
 a=np.load(raw/(k+'.npz'))
 return a['data'],float(a['x']),float(a['y'])
def save(name,rows):
 with (b/name).open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
import cv2 as cv,rasterio as rio
from scipy.optimize import least_squares
native=np.load(b/'primary.npz')
pts=(np.array([[391,418],[399,389],[428,359],[461,351],[494,372],[516,405],[511,443],[489,468],[454,483],[420,476],[399,453]])-4)/8
A=native['h'][:,:2]
xy=(pts+np.round(native['xy'])-55+.5)*1.14/5-.5
xy=(xy-native['h'][:,2])@np.linalg.inv(A).T
x0,y0,r0=least_squares(lambda c:np.linalg.norm(xy-c[:2],axis=1)-c[2],[1346,452,2]).x
print('rim',x0,y0,r0*10)
save('march_rim.csv',[dict(col=x,row=y) for x,y in xy])
(P,xref,yref),(Q,_,_)=map(load,keys[1:])
a,c=P[0],Q[0]
valid=(a>0)&(c>0)&(a<1)&(c<1)
Y,X=np.indices(a.shape)
rr=5*np.hypot(X-xref,Y-yref)
img=np.log(np.where(valid,c,1)/np.where(valid,a,1))
ok=cv.erode(valid.astype('u1'),np.ones((11,11),'u1')).astype(bool)
score=uniform_filter((img-np.median(img[ok&(rr>850)&(rr<1450)]))**2,9)
score[(rr>1200)|~ok]=0
iy,ix=np.unravel_index(score.argmax(),score.shape)
print('peak',ix,iy,rr[iy,ix],score[iy,ix]**.5,'full radius',np.min((5*np.hypot(X-x0,Y-y0))[~valid]))
def hp(a):
 v=np.log(np.clip(a,.01,.1));return gf(v,.8)-gf(v,4)
u,v=hp(a),hp(c)
ties=[]
for i in range(150,780,60):
 for j in range(1040,1440,60):
  if rr[i,j]<450 or not valid[i-40:i+40,j-40:j+40].all():continue
  n=cv.matchTemplate(v[i-35:i+35,j-35:j+35],u[i-30:i+30,j-30:j+30],cv.TM_CCOEFF_NORMED)
  yy,xx=np.unravel_index(n.argmax(),n.shape)
  if min(xx,yy)<1 or max(xx,yy)>9:continue
  def off(a,b,c):return .5*(a-c)/(a+c-2*b)
  ties.append(dict(i=i,j=j,ncc=n.max(),dx=xx-5+off(*n[yy,xx-1:xx+2]),dy=yy-5+off(*n[yy-1:yy+2,xx])))
save('march_ties.csv',ties)
print('ties',len(ties),np.percentile([np.hypot(p['dx'],p['dy'])*5 for p in ties],[50,90]))
y,x=np.mgrid[-310:311,-310:311];r=5*np.hypot(x,y);az=np.degrees(np.arctan2(x,-y))%360
def crop(im,cx,cy,scale):
 return map_coordinates(im,[cy+y*scale,cx+x*scale],order=1,cval=np.nan)
B=crop(a,x0,y0,1);C=crop(c,x0,y0,1)
with rio.open(b.parent/'impact_midas_v1/aligned.tif') as ds:
 D,E=[crop(gf(im,1.5),1618.92273,1597.42934,5) for im in ds.read([1,2])]
good=(B>0)&(C>0)&(B<1)&(C<1)&np.isfinite(D+E)
support=cv.erode(good.astype('u1'),np.ones((17,17),'u1')).astype(bool)
print('support',r[~support].min())
assert support[r<400].all()
rows=[];profiles=[];directions=[];panel=[]
for label,M,N in [('March',B,C),('September',D,E)]:
 for sig,offx,offy in [(1,0,0),(1.5,0,0),(2,0,0),(1,.25,0),(1,-.25,0),(1,0,.25),(1,0,-.25)]:
  post=map_coordinates(N,[y+310+offy,x+310+offx],order=1)
  w=gf(np.log(np.clip(post,.001,.5)/np.clip(M,.001,.5)),sig)
  for low,high in [(1100,1450),(850,1200),(330,420)]:
   ref=support&(r>=low)&(r<high)
   z=w-np.median(w[ref])
   for qt in [99,98,99.5]:
    t=np.percentile(abs(z[ref]),qt)
    def metric(m):
     vals=z[m];assert np.isfinite(vals).all()
     return dict(n=len(vals),mean=np.abs(vals).mean(),p95=np.percentile(abs(vals),95),bright_m2=int((vals>t).sum())*25,dark_m2=int((vals< -t).sum())*25,excess_m2=25*((abs(vals)>t).sum()-len(vals)*(abs(z[ref])>t).mean()))
    q=dict(event=label,sigma=sig*5,shiftx=offx,shifty=offy,bg_inner=low,bg_outer=high,bg_n=ref.sum(),qt=qt,threshold=t,**metric((r>=20)&(r<400)))
    rows.append(q)
    if sig==1 and offx==offy==0 and low==1100 and qt==99:
     print(q)
     panel.append(z)
     for lo in range(0,400,25):profiles.append(dict(event=label,lo=lo,**metric((r>=max(lo,20))&(r<lo+25))))
     for k in range(0,360,45):directions.append(dict(event=label,az=k,**metric((r>=20)&(r<400)&(((az-k+22.5)%360)<45))))
 z0=[q['excess_m2'] for q in rows if q['event']==label and q['bg_inner']!=330]
 print('range',min(z0),max(z0),'az',[(q['az'],round(float(q['mean']),4)) for q in directions[-8:]])
save('compare.csv',rows);save('radial.csv',profiles);save('sectors.csv',directions)
np.savez(b/'panel.npz',changes=panel,pre=B,post=C,x0=x0,y0=y0,diameter=r0*10)

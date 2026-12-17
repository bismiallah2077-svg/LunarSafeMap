"""Frozen transfer and sensitivity checks for McGetchin. No causal attribution."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np, pandas as pd, rasterio as rio
from scipy.ndimage import map_coordinates
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
g=Path('outputs/geometry')
out=g/'impact_physics_validation_v1'
out.mkdir(exist_ok=True)
D=222.;gravity=1.62
with rio.open(g/'impact_mc10d_v1/height.tif') as ds:
 Z=ds.read(1).astype(float);step=ds.transform.a
 assert np.all(Z!=ds.nodata) and 236<step<238
 x0,y0=np.deg2rad([67.1765-180,1.3536])*1737400
 c,r=(~ds.transform)*(x0,y0)
 dx=step*np.cos(np.deg2rad(1.3536))
 xx,yy=np.meshgrid((np.arange(65)+.5-c)*dx-40,(r-.5-np.arange(65))*step+40)

az=np.arange(360)+.5
theta=np.deg2rad(az[:,None])
sector=np.arange(12)*30
west=(az>=270)&(az<300)
east=(az>=90)&(az<120)
def height(s):
 y=r-.5+(40-s*np.cos(theta))/step
 x=c-.5+(40+s*np.sin(theta))/dx
 assert min(x.min(),y.min())>=0 and max(x.max(),y.max())<64
 return map_coordinates(Z,[y,x],order=1)
speed=np.arange(15,75.001,.25)
def simulate(origin,phi,ds,flat=False):
 # Invert the clearance equation for minimum speed to clear each radial sample.
 # Running maximum enforces first contact even across intervening ridges.
 s=np.arange(0,4200+ds,ds,dtype=float)
 a=np.deg2rad(phi)
 dh=0 if flat else height(origin+s)-height(origin)
 clear=s*np.tan(a)-dh
 assert (clear[...,1:]>0).all()
 q=np.zeros_like(clear)
 q[...,1:]=np.sqrt(gravity*s[1:]**2/(2*np.cos(a)**2*clear[...,1:]))
 q=np.maximum.accumulate(q,axis=-1)
 assert np.min(q[...,-1])>speed.max()
 return np.array([np.interp(speed,row,origin+s) for row in np.atleast_2d(q)])


archive=np.load(g/'impact_physics_ballistics_v1/landing.npz')
radii=np.arange(4.5,9)
area=np.pi*2*D**2*radii
def beta(y):
 return -np.polyfit(np.log(radii),np.log(y),1)[0]
def deposition(R,mu,ang):
 # Integrate the differential mass law over velocity-bin edges.
 edges=np.r_[speed[0],(speed[1:]+speed[:-1])/2,speed[-1]]
 w=-np.diff((edges/15)**(-3*mu))
 weights=np.outer(ang/ang.sum(),w/w.sum())
 index=np.searchsorted(np.arange(4,10)*D,R,side='right')
 direction=np.broadcast_to((az//30).astype(int)[:,None],R.shape)
 h=np.bincount((index*12+direction).ravel(),weights=weights.ravel(),minlength=84).reshape(7,12)
 m=h[1:6]
 sigma=m*12/area[:,None]
 assert abs(h.sum()-1)<1e-10 and abs((sigma*area[:,None]/12).sum()-m.sum())<1e-12
 return h,sigma
def recover_inputs():
 from pathlib import Path
 import json,numpy as np,cv2 as cv
 g=Path('outputs/geometry')
 o=g/'impact_mc10g_v1';o.mkdir(exist_ok=True)
 r=Path('data/raw/impact/mc10g');r.mkdir(parents=True,exist_ok=True)
 a=json.loads((g/'impact_mc10b_v1/candidates.json').read_text())
 ids=['M1113730318LC','M1542395927RC','M1529539464RC']
 sel=[next(h for h in a if h['id']==i) for i in ids]
 import pandas as pd
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 from PIL import Image
 cv.setNumThreads(2)
 Y,X=np.mgrid[-2700:2701:5,-2700:2701:5].astype('f')
 R=np.hypot(X,Y)/222
 az=np.degrees(np.arctan2(X,-Y))%360
 
 def read(n):
  v=np.load(o/(n+'.npy'))
  v=cv.GaussianBlur(v,(0,0),.75)
  return cv.remap(v,X/2+1591,Y/2+1644,cv.INTER_LINEAR)
 pre=read('before')
 def west(i):
  right=read(i+'RC');left=read(i+'LC')
  same=(right>.12)&(left>.12)&(R>=4)&(R<11)
  print(i,'overlap',same.sum())
  assert same.sum()>200
  logdiff=np.log(right[same]/left[same])
  print('logdiff',np.percentile(logdiff,[25,50,75]))
  v=np.where(right>.12,right,left*np.exp(np.median(logdiff)))
  z=np.log(np.maximum(v,.01)/np.maximum(pre,.01))
  good=cv.erode(np.uint8((pre>.12)&(v>.12)),np.ones((7,7),'uint8'))>0
  seam=cv.morphologyEx(np.uint8(right>.12),cv.MORPH_GRADIENT,np.ones((7,7),'uint8'))>0
  return v,np.where(good&~seam,cv.GaussianBlur(z,(0,0),1),np.nan),right>.12
 ha,A,ca=west('M1542395927')
 hm,M,cm=west('M1529539464')
 
 area=(R>=4)&(R<9)
 
 import rasterio as rio
 from scipy.ndimage import gaussian_filter,map_coordinates
 out=g/'impact_physics_inversion_v1'
 
 
 E=np.load(g/'impact_mc10d_v1/change.npy')[268:1349,268:1349]
 days=['Dec 2025','Mar 2026','Aug 2026']
 common=np.isfinite(E+M+A)
 bg=common&(R>=9)&(R<11)
 maps=[np.where(common,z-np.median(z[bg]),np.nan) for z in [E,M,A,A-M]]
 days+=['Aug vs Mar']
 pair=np.load(g/'impact_mc10d_v1/fine3.npz')
 pe=cv.remap(cv.GaussianBlur(pair['a'],(0,0),.5),(X+40)/3+1400,(Y+40)/3+1400,cv.INTER_LINEAR)
 
 import re
 with rio.open(g/'impact_mc10d_v1/height.tif') as ds:
  Z=ds.read(1).astype(float);step=ds.transform.a
  assert np.all(Z!=ds.nodata) and 236<step<238
  x0,y0=np.deg2rad([67.1765-180,1.3536])*1737400
  c,r=(~ds.transform)*(x0,y0)
  dx=step*np.cos(np.deg2rad(1.3536))
 
 dr,dc=np.gradient(Z,step,dx)
 cgeom=[]
 for prefix in ['M1243223980','M1521345601','M1113730318','M1529539464','M1542395927']:
  group=[]
  for chip in ('L' if prefix=='M1113730318' else 'LR'):
   name=prefix+chip+'C'
   rec=next(q for q in a if q['id']==name)
   html=(Path('data/raw/impact/mc10b')/(name+'.html')).read_text()
   phase=float(re.search(r'Phase angle</th>\s*<td>([\d.]+)',html)[1])
   group.append((name,rec['az'],rec['inc'],rec['em'],phase))
  cgeom.append(group)
 
 inputs={};prior=[pe,pre,pre,hm]
 mc=pd.read_csv(g/'impact_physics_annulus_v1/sectors.csv').query("mask=='full'")
 models=['Raw','Lambert','LS','Minnaert']
 def calc_grad(site,ok):
  if site=='McGetchin':
   coords=[r-.5+(Y[ok]+40)/step,c-.5+(X[ok]+40)/dx]
   return [map_coordinates(v,coords,order=1) for v in [dc,-dr]]
 def disk(mu0,mu,model):
  if model=='Lambert':return mu0
  if model=='LS':return 2*mu0/(mu0+mu)
  if model=='Minnaert':return mu0**.7*mu**(-.3)
  return np.ones_like(mu0)
 he=cv.remap(cv.GaussianBlur(pair['h'],(0,0),.5),(X+40)/3+1400,(Y+40)/3+1400,cv.INTER_LINEAR)
 qc=pd.read_csv(g/'impact_mc10g_v1/qc.csv').set_index('id')
 stress=[];lam=[]
 for t,(z,post,ch,front,back) in enumerate(zip([E,M,A],[he,hm,ha],[None,cm,ca],[0,2,2],[1,3,4])):
  # Each date uses its own support. Only the outer reference ring is used for photometric offsets.
  valid=np.isfinite(z)&(R>=4)&(R<11)
  region=R[valid]<9
  idx=((np.floor(R[valid][region])-4)*12+az[valid][region]//30).astype(int)
  sizes=np.bincount(idx)
  def avg(v):return np.bincount(idx,weights=v[region])/sizes
  def summarize(v):return avg(v)-np.median(v[~region])
  Y0=summarize(z[valid])
  assert len(Y0)==60
  for smooth in [0,1]:
   dr,dc=np.gradient(gaussian_filter(Z,smooth),step,dx)
   H,V=calc_grad('McGetchin',valid)
   norm=np.sqrt(1+H*H+V*V)
   def cosine(zen,azim):return (np.cos(zen)-np.sin(zen)*(H*np.sin(azim)+V*np.cos(azim)))/norm
   for model in models:
    for branch in ([0] if model in ['Raw','Lambert'] else [-1,1]):
     kernels=[]
     for j0 in [front,back]:
      fs=[]
      for sc,sa,ii,ee,pp in cgeom[j0]:
       aa0,i0,e0,p0=np.deg2rad([sa,ii,ee,pp])
       delta=np.arccos(np.clip((np.cos(p0)-np.cos(i0)*np.cos(e0))/(np.sin(i0)*np.sin(e0)),-1,1))
       m0=cosine(i0,aa0);me=cosine(e0,aa0+branch*delta)
       assert min(m0.min(),me.min())>.05
       fs.append(np.log(disk(m0,me,model)/disk(np.cos(i0),np.cos(e0),model)))
      kernels.append(np.where(ch[valid],fs[1],fs[0]) if j0 in [3,4] else np.mean(fs,axis=0))
     b0=prior[t][valid]*np.exp(-kernels[0])
     B=avg(b0)/np.median(b0[~region])
     pm=kernels[1]-kernels[0]
     offset=Y0-summarize(z[valid]-pm)
     if not smooth:inputs.setdefault((model,branch),[]).append((B,offset,Y0))
     if model=='Lambert':lam.append((t,smooth,B,offset))
  # Registration: translate post brightness using held-out P90 separately by detector.
  xx,yy=np.meshgrid(np.arange(z.shape[1],dtype='f'),np.arange(z.shape[0],dtype='f'))
  prefix=['','M1529539464','M1542395927'][t]
  dist=1.36 if not t else np.where(ch,qc.loc[prefix+'RC','local_p90'],qc.loc[prefix+'LC','local_p90']).astype('f')
  lv=np.log(np.maximum(post,.00001)).astype('f')
  safe=cv.erode((np.isfinite(lv)&(post>.0001)).astype('uint8'),np.ones((11,11),'uint8'))>0
  for j,(u,v) in enumerate([(1,0),(-1,0),(0,1),(0,-1)]):
   change=cv.GaussianBlur(cv.remap(lv,xx+dist*u/5,yy+dist*v/5,cv.INTER_LINEAR)-lv,(0,0),1)
   stress.append((t,'Shift'+str(j),summarize((z+np.where(safe,change,0))[valid])))
   rad=np.hypot(X-u*5,Y-v*5)/222
   ang=np.degrees(np.arctan2(X-u*5,-Y+v*5))%360
   keep=np.isfinite(z)&(rad>=4)&(rad<9)
   id1=((np.floor(rad[keep])-4)*12+ang[keep]//30).astype(int)
   stress.append((t,'Center'+str(j),np.bincount(id1,weights=z[keep])/np.bincount(id1)-np.nanmedian(z[(rad>=9)&(rad<11)])))
  for lo in [9,10]:
   stress.append((t,'BG'+str(lo),avg(z[valid])-np.nanmedian(z[(R>=lo)&(R<lo+1)])))
  if t:
   split=z.copy()
   for side in [ch,~ch]:
    split[side]-=np.nanmedian(z[valid&side&(R>=9)])
   stress.append((t,'Camera BG',avg(split[valid])))
   left,right=[read(prefix+chip+'C') for chip in ['L','R']]
   overlap=valid&(right>.12)&(left>.12)
   ratio=np.log(right[overlap]/left[overlap])
   for k in [25,75]:
    gain=np.percentile(ratio,k)-np.median(ratio)
    stress.append((t,'Camera Q'+str(k),summarize((z+gain*(~ch))[valid])))
 return inputs,stress,lam

from itertools import product
from math import comb
from scipy.ndimage import gaussian_filter
rng=np.random.default_rng(20261216)
def shares(dims,w,values,project=None):
 # Exact conditional Shapley effects including dependence; use grouped moments, not marginal permutations.
 n=len(dims);w=np.array(w,dtype=float).reshape(dims);w/=w.sum()
 y=np.asarray(values).reshape(w.size,-1)
 z=((y-np.average(y,weights=w.ravel(),axis=0))*w.reshape(-1,1)).reshape(*dims,-1)
 parts=[]
 for mask in range(1<<n):
  ax=tuple(j for j in range(n) if not (mask>>j)&1)
  den=w.sum(axis=ax).reshape(-1,1)
  val=z.sum(axis=ax).reshape(len(den),-1)/np.sqrt(np.maximum(den,1e-300))
  if project is None:parts.append((val**2).sum(0))
  else:parts.append(np.sum((project@(val.T@val))*project,1))
 v=np.array(parts)
 assert (v[-1]>1e-20).all()
 v/=v[-1]
 a=np.zeros((n,v.shape[1]))
 for j in range(n):
  for m in range(1<<n):
   if not (m>>j)&1:a[j]+=(v[m|1<<j]-v[m])/(n*comb(n-1,m.bit_count()))
 assert a.min()>-1e-6 and np.allclose(a.sum(0),1)
 return 100*a
# Flight. Equal speed, log speed, and differential mass weights from the ejection law.
z0=Z.copy();c0,r0=c,r
ranges=[];phys=[]
for variant,sm,dc0,dr0 in [('Native',0,0,0),('Blur',1,0,0),('East',0,5,0),('West',0,-5,0),('North',0,0,-5),('South',0,0,5),('Quant',0,0,0)]:
 Z=gaussian_filter(z0,sm)
 if variant=='Quant':Z=Z+rng.uniform(-.25,.25,Z.shape)
 c=c0+dc0/dx;r=r0+dr0/step
 arr=[]
 for origin,phi in product([0,55.5,111],[30,45,60]):
  real=simulate(origin,phi,2)
  flat=np.broadcast_to(origin+speed**2*np.sin(2*np.deg2rad(phi))/gravity,real.shape)
  if variant=='Native':
   ranges.extend([flat,real])
   if origin==55.5 and phi==45:assert np.allclose(real,archive['range_m'],rtol=0,atol=1e-8)
  arr.extend([np.zeros_like(speed),real[west].mean(0)-real[east].mean(0)])
 for tag,power in [('Uniform',0),('Log',1),('Sand',2.23),('Rock',2.65)]:
  weights=np.tile(speed**(-power),(18,1))
  sh=shares([3,3,2,len(speed)],weights,np.array(arr))[:,0]
  phys.append([variant,tag,*sh])
 Z=z0;c=c0;r=r0
flight=pd.DataFrame(phys,columns='DEM prior Origin Angle Ground Speed'.split())
assert abs(flight.Ground.iloc[0]-47.7)<.1
flight.to_csv(out/'flight.csv',index=False)
print(flight.head(),flight.groupby('prior').Ground.agg(['min','max']))
inputs,stress,lam=recover_inputs()
keys=list(inputs)
B,O,Y=map(np.array,zip(*[list(zip(*data)) for data in inputs.values()]))
Y=Y[0]
# Freeze west-like sector by maximum first-ring signed change in December alone.
direction=int(np.argmax(Y[0,:12]))*30+15
print('Dec peak',direction,Y[0,:12])
patterns=[np.ones(360)]+[1+.5*np.cos(np.deg2rad(j*(az-direction))) for j in (1,2)]
grid=[(a,b,u,m,p) for a,b,u,m,p in product([0,55.5,111],[30,45,60],[0,1],[.41,.55],range(3))]
S=[]
for i,R0 in enumerate(ranges):
 for mu,pattern in product([.41,.55],patterns):
  h,s=deposition(R0,mu,pattern)
  S.append(s.ravel()/s[0].mean())
S=np.array(S)
# Transfer the learned dimensionless field in D units, never estimate MIDAS parameters.
midx=pd.read_csv(g/'impact_physics_mixing_v1/cells.csv').query("site=='MIDAS' and pair=='Main'").sort_values(['ring','start'])
mid=pd.read_csv(g/'impact_physics_photometry_v1/cells.csv').query("site=='MIDAS' and pair=='Main'")
assert len(midx)==60
y=np.vstack([Y,midx.observed.to_numpy()])
# Primary event transfer has only pre-image B (no MIDAS post-impact terrain or brightness calibration).
B=np.concatenate([B,np.tile(midx.base.to_numpy(),(len(keys),1,1))],axis=1)
O=np.concatenate([O,np.zeros((len(keys),1,60))],axis=1)
dates=['Dec','Mar','Aug','MIDAS']
tags=['Origin','Angle','Ground','Mu','Pattern','Photo','Brightness','Coverage']
q=np.array([.7,.9,1,1.15,1.25,1.4,1.6,2,3])
tau=np.array([.002,.02,.075,.108,.155,.32,1,3,12])
dims=[3,3,2,2,3,6,len(q),len(tau)]
idx=np.indices(dims).reshape(8,-1)
si,ph,iq,it=np.indices((108,6,len(q),len(tau))).reshape(4,-1)
def nonlinear(day):
 f=-np.expm1(-tau[it,None]*S[si])
 return np.log1p(f*(q[iq,None]/B[ph,day]-1))+O[ph,day]
P=nonlinear(0)
loss=abs(P-y[0]).mean(1)
stats=[];frozen={};param=[]
def register(label,pred,desc):
 frozen[label]=pred
 param.append([label,*desc])
a,b,gr,mu,pat=np.array(grid).T
# Fixed diameter-normalized radial baseline. Signed fit, same 60 training cells.
register('Zero',np.zeros_like(y),['Zero'])
powers=np.arange(0,4.001,.025)
curves=np.repeat((radii[None,:]/4.5)**(-powers[:,None]),12,axis=1)
def lad(s,target):
 ix=np.argsort(target/s)
 return (target/s)[ix[np.searchsorted(s[ix].cumsum(),s.sum()/2)]]
gains=np.array([lad(v,y[0]) for v in curves])
fits=curves*gains[:,None]
h=np.argmin(abs(fits-y[0]).mean(1))
register('M0',np.tile(fits[h],(4,1)),['Power',powers[h],gains[h]])
register('Ring',np.tile(np.repeat(np.median(y[0].reshape(5,12),1),12),(4,1)),['Ring median'])
for label,mask in [('M1',(gr==0)&(pat==0)&(mu==.41)),('M2',(gr==1)&(pat==0)&(mu==.41)),('M3',(gr==1)&(mu==.41)),('M4',gr==1),('No coverage',gr==1)]:
 ids=np.where(mask)[0]
 # LAD fit through zero (weighted median of y/S), with optional disk correction.
 best=np.inf
 for k in (range(6) if label=='No coverage' else [0]):
  for j in ids:
   ratio=(y[0]-O[k,0])/S[j];order=np.argsort(ratio)
   gain=ratio[order[np.searchsorted(S[j,order].cumsum(),S[j].sum()/2)]]
   pred=gain*S[j]+O[k]
   val=abs(pred[0]-y[0]).mean()
   if val<best:best=val;register(label,pred,[*grid[j],str(keys[k]),gain])
 param=param[:len(frozen)-1]+[param[-1]]
for label,mask in [('M5',gr[si]==1),('No DEM',gr[si]==0),('Uniform',(gr[si]==1)&(pat[si]==0)),('Fixed mu',(gr[si]==1)&(mu[si]==.41)),('Raw',(gr[si]==1)&(ph==0))]:
 k=np.argmin(np.where(mask,loss,np.inf))
 j,l=si[k],ph[k]
 f=-np.expm1(-tau[it[k]]*S[j])
 pred=np.log1p(f*(q[iq[k]]/B[l]-1))+O[l]
 assert np.allclose(pred[0],P[k])
 register(label,pred,[*grid[j],str(keys[l]),q[iq[k]],tau[it[k]]])
# Same response model, linear coverage fraction, require physically admissible coverage.
flinear=tau[it,None]*S[si]
ok=(flinear.max(1)<=1)&(gr[si]==1)
cand=np.where(ok)[0]
k=cand[np.argmin(abs(np.log1p(flinear[ok]*(q[iq[ok],None]/B[ph[ok],0]-1))+O[ph[ok],0]-y[0]).mean(1))]
l=ph[k]
register('No saturation',np.log1p(flinear[k]*(q[iq[k]]/B[l]-1))+O[l],[*grid[si[k]],str(keys[l]),q[iq[k]],tau[it[k]]])
# Lighting error: change only the disk terms at fixed optimum, including the pre-impact B.
m5=next(z for z in param if z[0]=='M5')
assert 'Lambert' in m5[6]
sf=S[grid.index(tuple(m5[1:6]))]
ff=-np.expm1(-m5[8]*sf)
for t,smooth,base,off in lam:
 pp=np.log1p(ff*(m5[7]/base-1))+off
 if not smooth:assert np.allclose(pp,frozen['M5'][t])
 else:stress.append((t,'Sun smooth',y[t]-(pp-frozen['M5'][t])))
 raw=np.log1p(ff*(m5[7]/B[0,t]-1))
 if not smooth:stress.append((t,'Sun off',y[t]-(raw-frozen['M5'][t])))
pd.DataFrame(param,columns=['name','Origin_or_method','Angle_or_beta','Ground_or_gain','Mu','Pattern','Photo','q_or_linear_gain','Coverage']).to_csv(out/'parameters.csv',index=False)
print(param)

# Paired circular block bootstrap; all rings in a direction travel together.
def blocks(length):
 start=rng.integers(0,12,(2000,12//length))
 draws=(start[:,:,None]+np.arange(length))%12
 return np.array([np.bincount(t.ravel(),minlength=12)/12 for t in draws])
boot={b:blocks(b) for b in (2,3,4)}
for label,pred in frozen.items():
 for t,day in enumerate(dates):
  ae=abs(pred[t]-y[t]); diff=(ae-abs(frozen['M5'][t]-y[t])).reshape(5,12).mean(0)
  for width,w in boot.items():
   low,high=np.quantile(w@diff,[.025,.975])
   stats.append([label,day,width,ae.mean(),diff.mean(),low,high])
scores=pd.DataFrame(stats,columns='model date block_width mae delta lo hi'.split())
scores.to_csv(out/'validation.csv',index=False)
print(scores.query('block_width==3').pivot(index='model',columns='date',values='mae'))
pd.DataFrame([[d,i//12+4,(i%12)*30,y[t,i],*[v[t,i] for v in frozen.values()]] for t,d in enumerate(dates) for i in range(60)],columns=['date','ring','az','obs',*frozen]).to_csv(out/'predictions.csv',index=False)
# Propagate observed image changes to frozen model error. Sun tests change the target relative to the nominal predictor; report as a preprocessing test only.
checks=[]
for t,key,v in stress+[(t,'Native',y[t]) for t in range(3)]:
 for label,pred in frozen.items():
  if key.startswith('Sun') and label!='M5':continue
  mae=abs(pred[t]-v).mean()
  checks.append([dates[t],key,label,mae,mae-abs(pred[t]-y[t]).mean(),mae-abs(frozen['M5'][t]-v).mean(),abs(v-y[t]).mean()])
check=pd.DataFrame(checks,columns='date change model mae shift_mae delta mean_input_change'.split())
assert np.isfinite(check.iloc[:,3:]).all().all()
check.to_csv(out/'stress.csv',index=False)
# Piecewise quadrature weights over fixed support (linear or logarithmic coordinate).
def weights(x,log=False):
 u=np.log(x) if log else x
 h=np.diff(u);return (np.r_[0,h]+np.r_[h,0])/(2*h.sum())
lin=weights(q)[iq]*weights(tau)[it]
log=weights(q,True)[iq]*weights(tau,True)[it]
prior=log*(idx[1]==1) # 45 degree literature reference, both material endpoints
scale=np.mean(abs(y[0]-np.median(y[0])))
joint=log*np.exp(-6*(loss-loss.min())/scale)
profiles={'Linear':lin,'Log':log,'Reference':prior,'Dec joint':joint}
for temp in [3,12]:profiles['Dec x'+str(temp)]=log*np.exp(-temp*(loss-loss.min())/scale)
outrows=[];intervals=[]
x=np.log(radii);x=-(x-x.mean())/((x-x.mean())**2).sum()
for t in range(1,3):
 pred=nonlinear(t)
 dr=abs(pred).reshape(-1,5,12).mean(2)
 assert dr.min()>0
 metrics=np.column_stack([dr.mean(1),pred[:,9]-pred[:,:12].mean(1),np.log(dr)@x,abs(pred-y[t]).mean(1)])
 for name,w in profiles.items():
  eff=shares(dims,w,metrics)
  for i,key in enumerate(['Strength','West contrast','Optical beta','MAE']):
   for j,tag in enumerate(tags):outrows.append([dates[t],name,key,tag,eff[j,i],w.sum()**2/(w@w)])
 # Exact conditional variance for every spatial reweighting via block cross-products.
 e=abs(pred-y[t]).reshape(-1,5,12).mean(1)
 proj=np.vstack([np.ones(12)/12,*boot.values()])
 vals=shares(dims,joint,e,proj)
 assert np.allclose(vals[:,0],shares(dims,joint,e.mean(1))[:,0])
 for h,width in enumerate(boot):
  for k,key in enumerate(tags):
   lo,hi=np.quantile(vals[k,1+h*2000:1+(h+1)*2000],[.025,.975])
   intervals.append([dates[t],width,key,vals[k,0],lo,hi])
 # Recompute MAE shares under each measured or sensitivity perturbation with the same frozen prior.
 pert=[(key,v) for k,key,v in stress if k==t and not key.startswith('Sun')]
 sc=shares(dims,joint,np.column_stack([abs(pred-v).mean(1) for key,v in pert]))
 for j,(key,v) in enumerate(pert):
  for k,factor in enumerate(tags):outrows.append([dates[t],key,'Stress MAE',factor,sc[k,j],joint.sum()**2/(joint@joint)])
res=pd.DataFrame(outrows,columns='date prior metric factor share effective_grid_size'.split())
res.to_csv(out/'shares.csv',index=False)
ci=pd.DataFrame(intervals,columns='date width factor estimate lo hi'.split())
ci.to_csv(out/'intervals.csv',index=False)
print(ci.query('width==3').round(2))

def draw(out):
 scores=pd.read_csv(out/'validation.csv')
 res=pd.read_csv(out/'shares.csv')
 ci=pd.read_csv(out/'intervals.csv')
 flight=pd.read_csv(out/'flight.csv')
 fig,axs=plt.subplots(2,2,figsize=(12,7.8),layout='constrained')
 ca=['#08786d','#c45a2b','#345a91']
 a,b,d,e=axs.ravel()
 items=['Zero','M0','Ring','M1','M2','M3','M4','M5']
 for i,day in enumerate(['Mar','Aug','MIDAS']):
  data=scores.query('date==@day and block_width==3').set_index('model')
  a.plot(items,1000*data.loc[items,'mae'],'o-',ms=5,color=ca[i],label=day)
  u=data.loc[['No DEM','Uniform','Fixed mu','Raw','No saturation']]
  y0=np.arange(5)+(i-1)*.20
  b.hlines(y0,u.lo*1000,u.hi*1000,color=ca[i],lw=1.8)
  b.scatter(u.delta*1000,y0,s=25,color=ca[i],zorder=4)
 a.legend(ncol=3,frameon=False,fontsize=9)
 a.set(ylabel='MAE × 1,000',title='A    Frozen December fits on held-out images')
 b.set(yticks=range(5),yticklabels=['Flat terrain','Uniform launch','Fixed μ','No disk correction','Linear coverage'],xlabel='MAE difference vs M5 × 1,000',title='B    Removal tests   /   90° blocks, central 95%')
 b.invert_yaxis();b.axvline(0,c='#526474',lw=1)
 order=['Brightness','Coverage','Photo','Pattern','Mu','Origin','Angle','Ground']
 labels=['q','τ','Optics','Pattern','μ','Origin','Angle','Terrain']
 for i,day in enumerate(['Mar','Aug']):
  dat=ci.query('date==@day and width==3').set_index('factor').loc[order]
  yy=np.arange(len(labels))+(i-.5)*.26
  d.hlines(yy,dat.lo,dat.hi,color=ca[i],lw=2)
  d.scatter(dat.estimate,yy,color=ca[i],s=25,label=day)
 d.set(yticks=range(len(labels)),yticklabels=labels,xlabel='Share of MAE variance (%)',title='C    December-weighted inputs   /   spatial sensitivity')
 d.legend(frameon=False);d.invert_yaxis()
 sub=res.query("metric=='MAE' and prior in ['Linear','Log','Reference','Dec joint']")
 table=sub.pivot(index=['date','prior'],columns='factor',values='share').reindex([(day,k) for day in ['Mar','Aug'] for k in ['Linear','Log','Reference','Dec joint']])[order]
 e.imshow(table,aspect='auto',cmap='GnBu',vmin=0,vmax=70)
 for (i,j),v in np.ndenumerate(table.values):
  e.text(j,i,'<0.1' if v<.05 else f'{v:.1f}',ha='center',va='center',fontsize=8.3,color='white' if v>49 else '#173852')
 e.set(xticks=range(8),xticklabels=labels,yticks=range(8),yticklabels=[t+' • '+k for t,k in table.index],title='D    Sensitivity to input weights   /   MAE variance (%)')
 e.tick_params(axis='x',labelsize=8.5)
 e.axhline(3.5,c='white',lw=3)
 for ax in axs.ravel():
  ax.spines[['top','right']].set_visible(False)
  ax.title.set_weight('bold')
  if ax!=e:ax.grid(alpha=.2);ax.set_axisbelow(True)
 for ext in ['png','pdf']:fig.savefig(out/('validation.'+ext),dpi=240)
 im=Image.open(out/'validation.png');im.thumbnail((1170,800));im.save(out/'preview.png')
draw(out)

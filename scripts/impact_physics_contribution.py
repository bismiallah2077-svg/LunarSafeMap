"""Balanced factorial sensitivity for McGetchin. No causal attribution."""
from pathlib import Path
import numpy as np, pandas as pd, rasterio as rio
from scipy.ndimage import map_coordinates
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
g=Path('outputs/geometry')
out=g/'impact_physics_contribution_v1'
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
models={'Flat':np.ones(360),'Terrain':np.ones(360),
        'West':1+.5*np.cos(np.deg2rad(az-285)),
        'Axis':1+.5*np.cos(np.deg2rad(2*(az-285)))}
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
 for site,names,table,rad,ang,valid,images,changes,metadata,ids in [
  ('McGetchin',days,mc,R,az,common,prior,maps,cgeom,[(0,1),(2,3),(2,4),(3,4)]),
 ]:
  ok=valid&(rad>=4)&(rad<11)
  region=rad[ok]<9
  idx=(np.floor(rad[ok][region]).astype(int)-4)*12+np.minimum(11,(ang[ok][region]//30).astype(int))
  size=np.bincount(idx)
  def avg(v):return np.bincount(idx,weights=v[region])/size
  H,V=calc_grad(site,ok)
  norm=np.sqrt(1+H*H+V*V)
  def cosine(zen,azim):
   return (np.cos(zen)-np.sin(zen)*(H*np.sin(azim)+V*np.cos(azim)))/norm
  for model in models:
   for branch in ([0] if model in ['Raw','Lambert'] else [-1,1]):
    kernels=[]
    for j0,group in enumerate(metadata):
     fs=[]
     for sc,sa,ii,ee,pp in group:
      aa0,i0,e0,p0=np.deg2rad([sa,ii,ee,pp])
      q0=(np.cos(p0)-np.cos(i0)*np.cos(e0))/(np.sin(i0)*np.sin(e0))
      delta=np.arccos(np.clip(q0,-1,1))
      m0=cosine(i0,aa0);me=cosine(e0,aa0+branch*delta)
 
      assert min(m0.min(),me.min())>.05,(site,sc,m0.min(),me.min())
      fs.append(np.log(disk(m0,me,model)/disk(np.cos(i0),np.cos(e0),model)))
     if site=='McGetchin' and j0 in [3,4]:
      kernels.append(np.where((cm if j0==3 else ca)[ok],fs[1],fs[0]))
     else:kernels.append(np.mean(fs,axis=0))
    for name,base,z,(ii,jj) in zip(names,images,changes,ids):
     h=table[table.pair==name].sort_values(['ring','start'])
     y0=avg(z[ok])
     assert np.allclose(y0,(h.bright-h.dark).to_numpy(),atol=1e-6)
     b0=base[ok]*np.exp(-kernels[ii])
     B=avg(b0)/np.median(b0[~region])
 
     pm=kernels[jj]-kernels[ii]
     offset=avg(pm)+np.median(z[ok][~region]-pm[~region])
     inputs.setdefault((model,branch),[]).append((B,offset,y0))
 
 return inputs

from itertools import product
rows=[];terms=[];means=[]
def analyze(name,grid,y):
 # Orthogonal decomposition on a uniform Cartesian product. Split interaction variance equally.
 keys=list(grid)
 y=np.asarray(y,dtype=float).reshape(tuple(map(len,grid.values())))
 assert np.isfinite(y).all() and y.var()>0
 v=y.var(); z=y-y.mean()
 parts={}
 for mask in range(1,1<<len(keys)):
  axes=tuple(j for j in range(len(keys)) if not (mask>>j)&1)
  sub=(mask-1)&mask
  a=z.mean(axis=axes).var()/v
  while sub:
   a-=parts[sub];sub=(sub-1)&mask
  assert a>-1e-8
  parts[mask]=max(0,a)
  if a>1e-9: terms.append([name,' + '.join(k for j,k in enumerate(keys) if mask>>j&1),100*a])
 assert abs(sum(parts.values())-1)<1e-7
 for j,k in enumerate(keys):
  main=parts[1<<j]
  total=sum(a for m,a in parts.items() if m>>j&1)
  fair=sum(a/m.bit_count() for m,a in parts.items() if m>>j&1)
  assert abs(total-z.var(axis=j).mean()/v)<1e-7
  rows.append([name,k,100*main,100*total,100*fair,100*(1-sum(parts[1<<i] for i in range(len(keys)))),y.size,y.mean(),y.std()])
  for val,avg in zip(grid[k],y.mean(axis=tuple(i for i in range(len(keys)) if i!=j))):
   means.append([name,k,val,avg])
geo=dict(Origin=[0,55.5,111],Angle=[30,45,60],Ground=['Flat','DEM'])
depgrid=dict(**geo,Mu=[.41,.55],Pattern=['Uniform','West','Axis'])
dep=pd.read_csv(g/'impact_physics_deposition_v1/cells.csv')
land=[];sigs=[];ids=[]
for src,ang,ground in product(*geo.values()):
 R=simulate(src,ang,2) if ground=='DEM' else np.broadcast_to(src+speed**2*np.sin(2*np.deg2rad(ang))/gravity,(360,len(speed)))
 if src==55.5 and ang==45 and ground=='DEM':assert np.allclose(R,archive['range_m'],atol=1e-8,rtol=0)
 land.append(R.reshape(12,30,-1).mean(1))
 for mu,pat in product(depgrid['Mu'],depgrid['Pattern']):
  tag='Terrain' if pat=='Uniform' else pat
  h,s=deposition(R,mu,models[tag])
  if ground=='DEM' or pat=='Uniform':
   old=tag if ground=='DEM' else 'Flat'
   ref=dep.query('source_m==@src and phi==@ang and mu==@mu and model==@old').sort_values(['ring','start'])
   assert np.allclose(ref.density_per_m2,s.ravel(),rtol=1e-8,atol=1e-15)
   ids.append(len(sigs))
  sigs.append(s)
assert len(ids)==72
land=np.asarray(land)
for name,select in [('Range',(speed>=15)),('Range local',(speed>=37)&(speed<=43))]:
 analyze(name,dict(**geo,Azimuth=sector,Speed=speed[select]),land[:,:,select])
analyze('West shift',dict(**geo,Speed=speed),land[:,9]-land[:,3])
sig=np.stack(sigs)
ring=sig.mean(2)
analyze('Mass fraction',depgrid,ring@area)
analyze('Density beta',depgrid,beta(ring.T))
analyze('West density',depgrid,sig[:,0,9]/ring[:,0])
S=sig.reshape(-1,60)/ring[:,0,None]
inputs=recover_inputs()
qvals=np.unique(np.r_[.2,.5,.7,np.arange(.8,1.401,.025),1.6,2,2.5,3])
taus=np.r_[0,np.geomspace(.002,12,25)]
days=['Dec','Mar','Aug']
x=np.log(radii);x=-(x-x.mean())/((x-x.mean())**2).sum()
ref=pd.read_csv(g/'impact_physics_inversion_v1/profile.csv')
preds=[]
for (mod,br),data in inputs.items():
 B,off,Y=[np.stack(t) for t in zip(*data[:3])]
 block=[]
 for s in S:
  f=-np.expm1(-taus[None,:,None,None]*s)
  pred=np.log1p(f*(qvals[:,None,None,None]/B-1))+off
  ab=abs(pred).reshape(len(qvals),len(taus),3,5,12).mean(-1)
  assert ab[:,1:].min()>0
  block.append(np.stack([ab.mean(-1),pred[...,9]-pred[...,:12].mean(-1),np.log(np.maximum(ab,1e-15))@x,abs(pred-Y).mean(-1)],axis=-1))
 preds.append(block)
P=np.array(preds)
loss=P[:,ids,:,:,:,3].mean(-1)
assert loss.size==359424 and (loss<=loss.min()*1.01).sum()==145
assert np.allclose(np.sort(loss.min((2,3)).ravel()),np.sort(ref.mae),atol=1e-7,rtol=0)
print('verified',loss.min(),flush=True)
for scope in ['Broad','Local','Uniform']:
 qi=np.where((qvals>=1.1749)&(qvals<=1.4001))[0] if scope!='Broad' else np.arange(len(qvals))
 ti=np.where((taus>=.074)&(taus<=.156))[0] if scope!='Broad' else np.arange(1,len(taus))
 grid=dict(Photo=[m+str(b) for m,b in inputs],**depgrid,Brightness=qvals[qi],Coverage=taus[ti],Date=days)
 V=P.take(qi,2).take(ti,3).reshape(*map(len,grid.values()),4)
 if scope=='Uniform':
  V=V[:,:,:,:,:,0:1];grid['Pattern']=['Uniform']
 for i,label in enumerate(['Strength','West contrast','Optical beta','MAE']):
  analyze(scope+' '+label,grid,V[...,i])
  if scope=='Local':
   for k,day in enumerate(days):
    analyze(day+' '+label,{a:b for a,b in grid.items() if a!='Date'},V[...,k,i])
A=pd.DataFrame(rows,columns='metric factor main total share interactions n mean sd'.split())
assert np.allclose(A.groupby('metric').share.sum(),100)
A.to_csv(out/'effects.csv',index=False)
pd.DataFrame(terms,columns=['metric','term','percent']).sort_values('percent',ascending=False).to_csv(out/'terms.csv',index=False)
pd.DataFrame(means,columns=['metric','factor','level','average']).to_csv(out/'means.csv',index=False)
print(A.pivot(index='metric',columns='factor',values='share').fillna(0).round(1).to_string())

from matplotlib.colors import LinearSegmentedColormap
cols=['Speed','Angle','Origin','Ground','Azimuth','Mu','Pattern','Brightness','Coverage','Photo','Date']
labels=['Speed','Angle','Origin','Terrain','Bearing','μ','Pattern','q','τ','Optics','Date']
names=['Range','Range local','West shift','Mass fraction','Density beta','West density']+[a+' '+b for a in ['Local','Broad','Uniform'] for b in ['Strength','West contrast','Optical beta','MAE']]
labs=['Range, 15–75 m/s','Range, 37–43 m/s','West minus east','Mass in 4–9 D','Density exponent','West density']+['Mean |log change|','West contrast','Optical exponent','Fit error']*3
fig,ax=plt.subplots(figsize=(11.8,7.65))
fig.subplots_adjust(left=.23,right=.989,top=.86,bottom=.06)
matrix=A.pivot(index='metric',columns='factor',values='share').reindex(index=names,columns=cols)
matrix.loc[matrix.index.str.startswith('Uniform'),'Pattern']=np.nan
cm=LinearSegmentedColormap.from_list('teal',['#edf4f5','#8bcac1','#257c80','#00394f'])
cm.set_bad('#fafafa')
ax.imshow(matrix,aspect='auto',vmin=0,vmax=90,cmap=cm)
for (i,j),u in np.ndenumerate(matrix.to_numpy()):
 if np.isfinite(u):
  ax.text(j,i,'<0.1' if u<.05 else f'{u:.1f}',ha='center',va='center',color='white' if u>=54 else '#103742',fontsize=9.3,weight='bold' if u>=20 else 'normal')
for k in [2.5,5.5,9.5,13.5]:ax.axhline(k,color='white',lw=4)
for y0,label in zip([1,4,7.5,11.5,15.5],['Flight','Deposit','Local','Broad','Uniform']):
 ax.text(-3.51,y0,label,ha='center',va='center',rotation=90,color='#b55126',weight='bold')
ax.set(xticks=range(len(cols)),xticklabels=labels,yticks=range(len(labs)),yticklabels=labs)
ax.xaxis.tick_top();ax.tick_params(length=0,pad=6)
for spine in ax.spines.values():spine.set_visible(False)
fig.text(.035,.95,'McGetchin    /    Which inputs drive model variation?',weight='bold',fontsize=17,color='#13384b')
fig.text(.035,.91,'Share of variance (%)   •   Interactions split equally among participating factors   •   Blank cells indicate excluded inputs',fontsize=11)
fig.text(.035,.019,'Local: restricted q and τ     |     Broad: all q and positive τ     |     Uniform: local with no directional weighting     |     Each row sums to 100% before rounding.',fontsize=9)
for ext in ['png','pdf']:fig.savefig(out/('contribution.'+ext),dpi=240)
im=Image.open(out/'contribution.png');im.thumbnail((1100,780));im.save(out/'preview.png')

# Compare conditional means to the signed observations on exactly the same support.
def compare(out,g):
 obs=pd.read_csv(g/'impact_physics_inversion_v1/predictions.csv').query("split=='Time' and ring==4")
 avg=pd.read_csv(out/'means.csv')
 a=pd.read_csv(out/'effects.csv')
 comparison=[]
 dates=['Dec','Mar','Aug']
 pats=['Uniform','West','Axis']
 for day in dates:
  t=obs[obs.date.str.startswith(day)]
  assert len(t)==12
  k=day+' West contrast'
  sub=avg[(avg.metric==k)&(avg.factor=='Pattern')].set_index('level')
  comparison.append([day,t[t.start==270].observed.item()-t.observed.mean(),*sub.loc[pats,'average']])
 frame=pd.DataFrame(comparison,columns=['Date','Observed']+pats)
 frame.to_csv(out/'contrast.csv',index=False)
 fig,(ax,bx)=plt.subplots(1,2,figsize=(10.8,3.5),layout='constrained')
 colors=['#b55026','#05807e','#255580','#854773']
 for j,k in enumerate(['Observed']+pats):
  ax.bar(np.arange(3)+(j-1.5)*.2,1000*frame[k],.185,color=colors[j],label=k)
 ax.axhline(0,color='#394657',lw=.8)
 ax.set(xticks=range(3),xticklabels=['Dec 2025','Mar 2026','Aug 2026'],ylabel='West minus ring mean (log units × 1000)',ylim=(-24,71))
 ax.legend(ncol=4,fontsize=8,frameon=False,loc='upper center')
 ax.set_title('A    Observed and scenario means, 4–5 D',loc='left',weight='bold')
 for j,k in enumerate(['Pattern','Photo','Brightness','Coverage']):
  z=[a[(a.metric==d+' West contrast')&(a.factor==k)].share.item() for d in dates]
  bx.bar(np.arange(3)+(j-1.5)*.2,z,.185,color=colors[(j+1)%4],label=['Pattern','Optics','q','τ'][j])
 bx.set(xticks=range(3),xticklabels=['Dec 2025','Mar 2026','Aug 2026'],ylabel='Share of modeled variance (%)',ylim=(0,84))
 bx.legend(ncol=4,fontsize=8,frameon=False,loc='upper center')
 bx.set_title('B    Within-date sensitivity, local grid',loc='left',weight='bold')
 for p in [ax,bx]:
  p.spines[['right','top']].set_visible(False);p.grid(axis='y',alpha=.16);p.set_axisbelow(True)
 for ext in ['png','pdf']:fig.savefig(out/('contrast.'+ext),dpi=210)
compare(out,g)

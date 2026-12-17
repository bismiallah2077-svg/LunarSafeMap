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
out=g/'impact_physics_photometry_v1'
out.mkdir(exist_ok=True)

E=np.load(g/'impact_mc10d_v1/change.npy')[268:1349,268:1349]
days=['Dec 2025','Mar 2026','Aug 2026']
common=np.isfinite(E+M+A)
bg=common&(R>=9)&(R<11)
maps=[np.where(common,z-np.median(z[bg]),np.nan) for z in [E,M,A,A-M]]
days+=['Aug vs Mar']
pair=np.load(g/'impact_mc10d_v1/fine3.npz')
pe=cv.remap(cv.GaussianBlur(pair['a'],(0,0),.5),(X+40)/3+1400,(Y+40)/3+1400,cv.INTER_LINEAR)
with rio.open(g/'impact_midas_05C_v1/run01/stack.tif') as ds:
 stack=ds.read()
 assert ds.descriptions==('2010','2013','2014','2022')
yy0,xx0=np.indices(stack.shape[1:],dtype=float)
xx0-=799.92273;yy0-=800.42934
rr=np.hypot(xx0,yy0)/34
aa=np.degrees(np.arctan2(xx0,-yy0))%360
logs=[gaussian_filter(np.log(np.clip(np.nan_to_num(v,nan=.06),.001,1)),3) for v in stack]
mnames=['Before','Main','Alt','After','Alt A','Alt B']
mv=[]
for ii,jj in [(0,1),(1,2),(0,3),(2,3),(0,2),(1,3)]:
 v=logs[jj]-logs[ii]
 mv.append(v-np.median(v[(rr>=9)&(rr<11)]))

from scipy.optimize import least_squares
src=g/'impact_physics_annulus_v1'
mc=pd.read_csv(src/'sectors.csv').query("mask=='full'").copy()
mi=pd.read_csv(src/'midas.csv')
dep=pd.read_csv(g/'impact_physics_deposition_v1/cells.csv').query("source_m==55.5 and phi==45 and mu==0.41 and model=='Terrain'")
sigma=dep.sort_values(['ring','start']).density_per_m2.to_numpy()
sigma=sigma/sigma[:12].mean()
prior=[pe,pre,pre,hm]
pairs=[(0,1),(1,2),(0,3),(2,3),(0,2),(1,3)]
def means(v,rad,angles,valid):
 u=valid&(rad>=4)&(rad<9)
 ids=(np.floor(rad[u]).astype(int)-4)*12+np.minimum(11,(angles[u]//30).astype(int))
 return np.bincount(ids,weights=v[u])/np.bincount(ids)
def estimate(x,B,s):
 q,tau=x
 return np.log1p((-np.expm1(-tau*s))*(q/B-1))
def solve(B,s,y):
 return min([least_squares(lambda x:estimate(x,B,s)-y,[1,h],bounds=([.2,0],[3,12])) for h in [.1,2]],key=lambda fit:fit.cost).x

import re
with rio.open(g/'impact_mc10d_v1/height.tif') as ds:
 Z=ds.read(1).astype(float);step=ds.transform.a
 assert np.all(Z!=ds.nodata) and 236<step<238
 x0,y0=np.deg2rad([67.1765-180,1.3536])*1737400
 c,r=(~ds.transform)*(x0,y0)
 dx=step*np.cos(np.deg2rad(1.3536))

dr,dc=np.gradient(Z,step,dx)
def sun(lat,lon):
 phi,d,h=np.deg2rad([-17.167,lat,lon-339.599])
 e=np.cos(d)*np.sin(h);n=np.sin(d)*np.cos(phi)-np.cos(d)*np.sin(phi)*np.cos(h)
 return np.degrees(np.arctan2(e,n))%360
inv=pd.read_csv(g/'impact_midas_05C_v1/run01/inventory.csv')
mgeom=[]
for id0,saz in zip(['M124707982RC','M1119014742LC','M1149637354LC','M1417641871LC'],[sun(1.53,341.79),41.99697,40.6341,sun(1.26,336.54)]):
 rec=inv.loc[inv.LabelFileName==id0+'.xml'].iloc[0]
 mgeom.append([(id0,saz,rec.Incidence_angle,rec.Emission_angle,rec.Phase_angle)])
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
dt=np.load('data/raw/impact/05DE/NAC_DTM_SEPTIMPACT_E172S3396.npz')
dz=gaussian_filter(dt['data'][0][200:700,1170:1690],1)
mr,mcx=np.gradient(dz,5)
geometry=[];scores=[];cells=[]
old=pd.read_csv(g/'impact_physics_mixing_v1/validation.csv')
models=['Raw','Lambert','LS','Minnaert']
def calc_grad(site,ok):
 if site=='McGetchin':
  coords=[r-.5+(Y[ok]+40)/step,c-.5+(X[ok]+40)/dx]
  return [map_coordinates(v,coords,order=1) for v in [dc,-dr]]
 coords=[float(dt['y'])-200+(yy0[ok]-52.57)/5,float(dt['x'])-1170+(xx0[ok]-31.08)/5]
 return [map_coordinates(v,coords,order=1) for v in [mcx,-mr]]
def disk(mu0,mu,model):
 if model=='Lambert':return mu0
 if model=='LS':return 2*mu0/(mu0+mu)
 if model=='Minnaert':return mu0**.7*mu**(-.3)
 return np.ones_like(mu0)
for site,names,table,rad,ang,valid,images,changes,metadata,ids in [
 ('McGetchin',days,mc,R,az,common,prior,maps,cgeom,[(0,1),(2,3),(2,4),(3,4)]),
 ('MIDAS',mnames,mi,rr,aa,rr<12,[np.exp(logs[i]) for i,j in pairs],mv,mgeom,pairs)]:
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
     if model=='LS':geometry.append([site,sc,sa,ii,ee,pp,q0,branch,(sa+branch*np.rad2deg(delta))%360,m0.min(),me.min()])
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
    corrected=z[ok]-kernels[jj]+kernels[ii]
    corrected-=np.median(corrected[~region])
    y=avg(corrected)
    change=y0-y
    s=sigma if site=='McGetchin' else ((h.ring.to_numpy()+.5)/4.5)**(-2.615)
    ring=h.ring.to_numpy();v=h.start.to_numpy()
    pred=np.zeros((60,2))
    for j in range(0,360,30):
     test=v==j;train=np.abs((v-j+180)%360-180)>30
     pred[test,0]=[np.mean(y[train&(ring==k)]) for k in ring[test]]
     pred[test,1]=estimate(solve(B[train],s[train],y[train]),B[test],s[test])
    pred+=change[:,None]
    err=abs(pred-y0[:,None]).mean(0)
    mask=h.uphill.to_numpy()&(ring==4)
    orig=old[(old.site==site)&(old.pair==name)].iloc[0]
    if model=='Raw':assert abs(orig.mixing-err[1])<1e-5,(name,orig.mixing,err[1])
    scores.append([site,name,model,branch,*err,y0[mask].mean(),y[mask].mean(),pred[mask,1].mean(),np.mean(abs(corrected[region]))])
    for k in range(60):cells.append([site,name,model,branch,ring[k],v[k],y0[k],y[k],*pred[k]])
T=pd.DataFrame(scores,columns='site pair model branch ring_mae mix_mae observed corrected predicted abs_change'.split())
C=pd.DataFrame(cells,columns='site pair model branch ring start observed corrected ring_pred mix_pred'.split())
G=pd.DataFrame(geometry,columns='site product sun_az inc emission phase cos_delta branch view_az min_mu0 min_mu'.split())
assert len(C)==3600 and np.isfinite(C.mix_pred).all()
for t,key in [(T,'validation'),(C,'cells'),(G,'geometry')]:t.to_csv(out/(key+'.csv'),index=False)
print(G[['cos_delta','min_mu0','min_mu']].agg(['min','max']))
print((T.pivot(index='pair',columns=['model','branch'],values='mix_mae')*1000).round(3).to_string())
print(T[T.site=='McGetchin'].query('branch>=0').round(4).to_string(index=False))

print('geometry',G[['cos_delta','min_mu0','min_mu','phase']].agg(['min','max']))
avg=T.groupby(['site','pair','model'],sort=False)[['mix_mae','ring_mae','observed','corrected','predicted']].mean().reset_index()
avg.to_csv(out/'summary.csv',index=False)
print((avg.pivot(index='pair',columns='model',values='mix_mae')*1000).round(3).to_string())
print('control',T.query("pair=='Before'")[['model','branch','abs_change']])
print('LS',T.query("model=='LS' and pair=='Aug 2026'")[['branch','predicted','corrected']])
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9baab9','text.color':'#142e46','pdf.fonttype':42})
fig,axs=plt.subplots(2,2,figsize=(11.1,6.5),layout='constrained')
colors=['#848c99','#b75424','#007b75','#6452a0']
labs=['Uncorrected','Lambert','Lommel–Seeliger','Minnaert']
tags=[['Dec 2025','Mar 2026','Aug 2026','Aug–Mar'],['Pre–pre','13–14','10–22','Post–post','10–14','13–22']]
for j,(site,nms) in enumerate([('McGetchin',days),('MIDAS',mnames)]):
 ax,bx=axs[:,j]
 x=np.arange(len(nms))
 for ii,(model,lab,col) in enumerate(zip(models,labs,colors)):
  t=avg[(avg.site==site)&(avg.model==model)].set_index('pair').loc[nms]
  xx=x+(ii-1.5)*.19
  lim=T[(T.site==site)&(T.model==model)].groupby('pair').mix_mae.agg(['min','max']).loc[nms]
  ax.bar(xx,t.mix_mae*1000,color=col,label=lab,width=.18)
  ax.vlines(xx,lim['min']*1000,lim['max']*1000,color='black',lw=1)
  bx.scatter(xx,t.predicted*1000,c=col,s=29,zorder=4)
 bx.hlines(t.observed*1000,x-.4,x+.4,color='#112737',lw=2.5,label='Observed')
 bx.axhline(0,c='#8796a3',lw=.7)
 for ax1 in [ax,bx]:
  ax1.set_xticks(x,tags[j]);ax1.set_axisbelow(True);ax1.grid(axis='y',alpha=.2)
 ax.set_title('AB'[j]+'   '+site+'   |   All directions, 4–9 D',weight='bold',loc='left')
 bx.set_title('CD'[j]+'   '+site+'   |   Uphill, 4–5 D',weight='bold',loc='left')
 ax.set_ylabel('Held-out MAE (× 1000)')
 bx.set_ylabel('Signed change (× 1000)')
 bx.legend(loc='upper right',frameon=False)
fig.legend(*axs[0,0].get_legend_handles_labels(),loc='outside lower center',ncol=4,frameon=False)
for ext in ['png','pdf']:fig.savefig(out/('photometry.'+ext),dpi=320)
pic=Image.open(out/'photometry.png');pic.thumbnail((1040,640));pic.save(out/'preview.png')

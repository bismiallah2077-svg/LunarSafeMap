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
out.mkdir(exist_ok=True)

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
def read_table(module,table):
 return pd.read_csv(g/('impact_physics_'+module+'_v1')/(table+'.csv'))
phot=read_table('photometry','cells').query("site=='McGetchin'")
dep=read_table('deposition','cells')
keys=['source_m','phi','mu','model']
cases=[];ss=[]
for key,grp in dep.groupby(keys):
 shape=grp.sort_values(['ring','start']).density_per_m2.to_numpy()
 ss.append(shape/shape[:12].mean());cases.append(key)
S=np.stack(ss)
assert S.shape==(72,60)
Y=np.stack([row[2] for row in inputs['Raw',0]])
for (model,branch),data in inputs.items():
 for name,(B,off,y) in zip(days,data):
  t=phot[(phot.pair==name)&(phot.model==model)&(phot.branch==branch)]
  assert np.allclose(y-off,t.corrected,atol=1e-6)
# All predictions are in the original background-referenced log units.
ring=np.arange(60)//12+4
az=np.arange(60)%12*30
qvals=np.unique(np.r_[.2,.5,.7,np.arange(.8,1.401,.025),1.6,2,2.5,3])
taus=np.r_[0,np.geomspace(.002,12,25)]
Q,Tau=np.meshgrid(qvals,taus,indexing='ij')
q=Q.ravel();tau=Tau.ravel()
pars=[];loss=[];grids=[];refs=[]
for (mod,br),data in inputs.items():
  B,offset,_=[np.stack(x) for x in zip(*data[:3])]
  for j,params in enumerate(cases):
    f=-np.expm1(-tau[:,None]*S[j])
    pred=np.log1p(f[:,None,:]*(q[:,None,None]/B-1))+offset
    loss.append(abs(pred-Y[:3]).astype('f').reshape(len(q),3,5,12).mean(2))
    pars.append(pd.DataFrame(dict(photo=mod,branch=br,case=j,q=q,tau=tau)))
    for index,k in enumerate(keys):pars[-1][k]=params[index]
P=pd.concat(pars,ignore_index=True)
L=np.concatenate(loss);del loss
P['mae']=L.mean((1,2))
basic=P.model.isin(['Flat','Terrain']).to_numpy()
def choose(err,mask):
 return int(np.argmin(np.where(mask,err,np.inf)))
def predict(i):
 row=P.iloc[i]
 outrows=[]
 for B,off,y in inputs[row.photo,row.branch][:3]:
  outrows.append(np.log1p((-np.expm1(-row.tau*S[row.case]))*(row.q/B-1))+off)
 return np.stack(outrows)
def params(i):
 return P.loc[i,['photo','branch','model','source_m','phi','mu','q','tau']].tolist()
i=int(P.mae.idxmin())
full=predict(i)
assert abs(abs(full-Y[:3]).mean()-P.mae.min())<1e-7
print('rank',len(P),P.iloc[i].to_dict())
profile=P.loc[P.groupby(['photo','branch','case']).mae.idxmin()].sort_values('mae')
profile.to_csv(out/'profile.csv',index=False)
near=P[P.mae<=1.01*P.mae.min()]
print('within1',len(near),near[['source_m','phi','mu','model','photo','q','tau']].nunique().to_dict(),near[['q','tau']].agg(['min','max']))
near.to_csv(out/'near.csv',index=False)
records=[];cells=[]
for k,day in enumerate(days[:3]):
 train=np.arange(3)!=k
 lt=L[:,train].mean(1)
 avg=Y[:3][train].mean(0)
 for mode in ['Time','Time + direction']:
  joint=np.zeros(60);blind=joint.copy();baseline=joint.copy()
  for angle in ([-1] if mode=='Time' else range(0,360,30)):
   sep=abs((np.arange(12)*30-angle+180)%360-180)
   keep=np.ones(12,bool) if angle<0 else sep>30
   test=np.ones(60,bool) if angle<0 else az==angle
   tr=keep[az//30]
   assert angle<0 or (tr.sum()==45 and not (tr&test).any())
   err=lt[:,keep].mean(1)
   a1=choose(err,True);a2=choose(err,basic)
   joint[test]=predict(a1)[k,test];blind[test]=predict(a2)[k,test]
   baseline[test]=avg[test] if angle<0 else np.array([np.median(avg[tr&(ring==r0)]) for r0 in ring[test]])
   for cat,id0,arr in [('joint',a1,joint),('undirected',a2,blind)]:
    records.append([day,mode,angle,cat,err[id0],abs(arr[test]-Y[k,test]).mean(),*params(id0)])
  for j in range(60):
   cells.append([day,mode,ring[j],az[j],Y[k,j],joint[j],blind[j],baseline[j],full[k,j]])
F=pd.DataFrame(records,columns='date split start family train_mae test_mae photo branch model source_m phi mu q tau'.split())
C=pd.DataFrame(cells,columns='date split ring start observed joint undirected baseline fitted'.split())
assert len(F)==78 and len(C)==360
Q=C.copy()
for col in ['joint','undirected','baseline','fitted']:Q[col]=abs(C[col]-C.observed)
A=Q.groupby(['split','date'],sort=False)[['joint','undirected','baseline','fitted']].mean().reset_index()
for key,z in [('folds',F),('predictions',C),('scores',A)]:z.to_csv(out/(key+'.csv'),index=False)
print((A.set_index(['split','date'])*1000).round(3))
print(F.query("split=='Time' and family=='joint'").round(4).to_string(index=False))
print(C.query("split=='Time + direction' and ring==4 and start>=240").groupby('date')[['observed','joint','baseline']].mean().round(4))
print('photo range',profile.groupby('photo').mae.min())

# Equal optical responses from different mass normalizations.
best=P.iloc[i]
Dtab=dep.groupby(keys,sort=True).get_group(cases[int(best.case)]).sort_values(['ring','start'])
density=Dtab.density_per_m2.to_numpy()
assert np.allclose(density/density[:12].mean(),S[int(best.case)])
mu=best.mu
speed=np.arange(15,75.001,.25)
edges=np.r_[15,(speed[1:]+speed[:-1])/2,75]
w=-np.diff((edges/15)**(-3*mu));w/=w.sum()
specific=.5*np.sum(w*speed**2)
scale=read_table('scaling','baseline')
energy=[]
for mass in [1e6,1e7,1e8]:
 kappa=best.tau/(mass*density[:12].mean())
 cov=-np.expm1(-kappa*mass*density)
 assert np.allclose(cov,-np.expm1(-best.tau*S[int(best.case)]),atol=1e-12)
 for name,E0 in list(zip(scale.model,scale.energy_TJ))+[('Published',65.)]:
  energy.append([name,E0,mass,kappa,specific*mass,specific*mass/(E0*1e12),cov.mean()])
pd.DataFrame(energy,columns='scenario impact_TJ band_mass_kg response_m2_kg band_J energy_ratio mean_cover'.split()).to_csv(out/'energy.csv',index=False)
print('energy',specific,energy[4],energy[-1])
print('tolerance')
for frac in [.01,.02,.05]:
 subset=P[P.mae<=P.mae.min()*(1+frac)]
 print(frac,len(subset),subset.model.unique(),subset.photo.unique(),subset.branch.unique())
print('mean',A.groupby('split')[['joint','undirected','baseline']].mean())
print('case',near.groupby(['source_m','phi']).size())
print('raw min gap',P[P.model!='Axis'].mae.min())
# Compare robust median of the training cells at the same radius
bench=[]
for idx,h in C[C.split=='Time + direction'].iterrows():
 tr=(abs((az-h.start+180)%360-180)>30)&(ring==h.ring)
 ytr=Y[:3][np.arange(3)!=days.index(h.date)][:,tr]
 bench.append([h.date,h.ring,h.start,h.observed,h.joint,np.median(ytr)])
W=pd.DataFrame(bench,columns='date ring start observed joint median'.split())
W['ae']=abs(W.observed-W['median'])
W.to_csv(out/'median_check.csv',index=False)
print(W.groupby('date').ae.mean())
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8d9dad','text.color':'#142e46','pdf.fonttype':42})
fig=plt.figure(figsize=(11.4,6.9),layout='constrained')
gs=fig.add_gridspec(2,6,height_ratios=[1,1.18])
axes=[fig.add_subplot(gs[0,2*j:2*j+2]) for j in range(3)]
joint=C[C.split=='Time + direction'].joint.to_numpy().reshape(3,60)
for j,(title,field) in enumerate([('A   Observed',Y[:3]),('B   Joint prediction',joint),('C   Prediction minus observation',joint-Y[:3])]):
 ax=axes[j]
 mat=field.reshape(3,5,12)[:,0,:]
 im=ax.imshow(mat*1000,vmin=-90,vmax=90,cmap='RdBu_r',aspect=1.75)
 ax.set(xticks=np.arange(0,12,2),xticklabels=az[:12:2]+15,yticks=[0,1,2],yticklabels=['Dec','Mar','Aug'],xlabel='Azimuth (°)')
 ax.set_title(title,loc='left',weight='bold',fontsize=10)
 ax.add_patch(plt.Rectangle((7.5,-.48),3.96,2.96,fill=False,lw=1.35,ec='#272d35'))
fig.colorbar(im,ax=axes,shrink=.72,label='Log change × 1000',pad=.01)
a1=fig.add_subplot(gs[1,:3]);a2=fig.add_subplot(gs[1,3:])
v=A.sort_values('split',kind='stable')
for j,(key,label,col) in enumerate([('baseline','Simple baseline','#89969e'),('undirected','Uniform launch','#bd612c'),('joint','Joint search','#00796e')]):
 a1.bar(np.arange(6)+(j-1)*.24,v[key]*1000,.23,label=label,color=col)
a1.axvline(2.5,c='#909090',ls=':',lw=1)
a1.set(xticks=range(6),xticklabels=['Dec','Mar','Aug']*2,ylim=(0,43),ylabel='Held-out MAE × 1000',xlabel='Time only                        Time and direction')
a1.legend(ncol=3,loc='upper center',frameon=False,fontsize=8,columnspacing=1)
a1.set_title('D   Prediction on unseen data, 4–9 D',loc='left',weight='bold')
a1.grid(axis='y',alpha=.18);a1.set_axisbelow(True)
for j,(label,col) in enumerate(zip(['Flat','Terrain','West','Axis'],['#7a8797','#23558e','#bd612c','#00796e'])):
 t=profile[profile.model==label]
 for x,phi in enumerate([30,45,60]):
  sub=t[t.phi==phi].mae*1000
  mid=x+(j-1.5)*.17
  a2.vlines(mid,sub.min(),sub.max(),color=col,lw=2)
  a2.scatter(mid,sub.min(),s=25,color=col,label=label if not x else None)
a2.legend(ncol=4,frameon=False,loc='upper center',columnspacing=.65)
a2.set(xticks=range(3),xticklabels=['30','45','60'],xlabel='Ejection elevation (°)',ylabel='Full-data MAE × 1000',ylim=(18,profile.mae.max()*1000+1.7))
a2.grid(axis='y',alpha=.2)
a2.set_title('E   Fit ranges across physical scenarios',loc='left',weight='bold')
for ext in ['png','pdf']:fig.savefig(out/('inversion.'+ext),dpi=310)
pic=Image.open(out/'inversion.png');pic.thumbnail((1050,660));pic.save(out/'preview.png')

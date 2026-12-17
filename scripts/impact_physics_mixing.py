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
out=g/'impact_physics_mixing_v1'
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
scores=[];cells=[]
for site,names,table,rad,ang,valid,images,changes in [
 ('McGetchin',days,mc,R,az,common,prior,maps),
 ('MIDAS',mnames,mi,rr,aa,rr<12,[np.exp(logs[i]) for i,j in pairs],mv)]:
 ref=valid&(rad>=9)&(rad<11)
 for name,base,z in zip(names,images,changes):
  h=table[table.pair==name].sort_values(['ring','start'])
  y=(h.bright-h.dark).to_numpy()
  assert len(h)==60 and np.allclose(means(z,rad,ang,valid),y,atol=1e-6)
  B=means(base,rad,ang,valid)/np.median(base[ref])
  assert B.min()>0
  s=sigma if site=='McGetchin' else ((h.ring.to_numpy()+.5)/4.5)**(-2.615)
  fit=solve(B,s,y)
  full=estimate(fit,B,s)
  ring=h.ring.to_numpy()
  v=h.start.to_numpy()
  pred=np.zeros((60,3))
  for j in range(0,360,30):
   test=v==j;train=np.abs((v-j+180)%360-180)>30
   assert test.sum()==5 and train.sum()==45 and not (train&test).any()
   pred[test,0]=np.mean(y[train])
   pred[test,1]=[np.mean(y[train&(ring==k)]) for k in ring[test]]
   pred[test,2]=estimate(solve(B[train],s[train],y[train]),B[test],s[test])
  mask=h.uphill.to_numpy()&(ring==4)
  mae=abs(pred-y[:,None]).mean(0)
  scores.append([site,name,*fit,y[mask].mean(),pred[mask,2].mean(),*mae,(np.sign(pred[:,2])==np.sign(y)).mean(),(np.sign(pred[:,1])==np.sign(y)).mean()])
  for j in range(60):cells.append([site,name,ring[j],v[j],B[j],s[j],y[j],*pred[j],full[j]])
T=pd.DataFrame(scores,columns='site pair endmember tau uphill_obs uphill_pred constant ring_mean mixing sign_mix sign_ring'.split())
C=pd.DataFrame(cells,columns='site pair ring start base relative_density observed constant ring_mean mixing fitted'.split())
assert len(C)==600 and np.isfinite(C.mixing).all()
T.to_csv(out/'validation.csv',index=False);C.to_csv(out/'cells.csv',index=False)
print(T.round(5).to_string(index=False))

plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#91a2af','text.color':'#142e46','pdf.fonttype':42})
fig,axs=plt.subplots(2,2,figsize=(10.8,6.2),layout='constrained')
labels=['Dec 2025','Mar 2026','Aug 2026','Aug vs Mar','Pre vs pre','2013–14','2010–22','Post vs post','2010–14','2013–22']
for col,(site,title) in enumerate([('McGetchin','McGetchin'),('MIDAS','MIDAS')]):
 a,b=axs[:,col]
 t=T[T.site==site];x=np.arange(len(t))
 for offset,k,lab,color in [(-.18,'uphill_obs','Observed','#126b78'),(.18,'uphill_pred','Held-out prediction','#ca612b')]:
  a.bar(x+offset,t[k]*1000,width=.34,label=lab,color=color)
 a.axhline(0,lw=.8,color='#4e6472')
 for offset,k,lab,color in [(-.24,'constant','Constant','#8a95a0'),(0,'ring_mean','Ring mean','#126b78'),(.24,'mixing','Mixing','#ca612b')]:
  b.bar(x+offset,t[k]*1000,width=.23,label=lab,color=color)
 for ax in [a,b]:
  ax.set_xticks(x,[labels[i] for i in t.index],rotation=20,ha='right')
  ax.set_axisbelow(True);ax.grid(axis='y',alpha=.2)
  ax.legend(ncol=3,loc='upper center',frameon=False,fontsize=8)
 a.set_title('AB'[col]+'   '+title+' uphill, 4–5 D',loc='left',weight='bold')
 b.set_title('CD'[col]+'   '+title+' all sectors, 4–9 D',loc='left',weight='bold')
 a.set_ylabel('Signed log change (× 1000)');b.set_ylabel('Held-out MAE (× 1000)')
 a.set_ylim(top=a.get_ylim()[1]+.29*np.ptp(a.get_ylim()))
 b.set_ylim(top=b.get_ylim()[1]*1.23)
for ext in ['png','pdf']:fig.savefig(out/('mixing.'+ext),dpi=310)
pic=Image.open(out/'mixing.png');pic.thumbnail((980,640));pic.save(out/'preview.png')

"""Conditional lunar ejecta deposition. Normalized to the modeled speed interval."""
from pathlib import Path
import numpy as np, pandas as pd, rasterio as rio
from scipy.ndimage import map_coordinates
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
g=Path('outputs/geometry')
out=g/'impact_physics_deposition_v1'
out.mkdir(exist_ok=True)
D=222.;gravity=1.62
with rio.open(g/'impact_mc10d_v1/height.tif') as ds:
 Z=ds.read(1).astype(float);step=ds.transform.a
 assert np.all(Z!=ds.nodata) and 236<step<238
 x0,y0=np.deg2rad([67.1765-180,1.3536])*1737400
 c,r=(~ds.transform)*(x0,y0)
 dx=step*np.cos(np.deg2rad(1.3536))
 xx,yy=np.meshgrid((np.arange(65)+.5-c)*dx-40,(r-.5-np.arange(65))*step+40)

obs=pd.read_csv(g/'impact_physics_annulus_v1/sectors.csv')
days=['Dec 2025','Mar 2026','Aug 2026','Aug vs Mar']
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
def normalize(a):return a/a.mean(axis=1,keepdims=True)
def optical(day,key,mask):
 t=obs[(obs.pair==day)&(obs['mask']==mask)].pivot(index='ring',columns='start',values=key)
 assert np.array_equal(t.columns,sector) and t.shape==(5,12)
 return normalize(t.to_numpy())
opt={(day,key,mask):optical(day,key,mask) for day in days for key in ['bright','magnitude'] for mask in ['full','screened']}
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

from scipy.optimize import nnls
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
cases=[];cells=[];scores=[];fits=[];rad=[];pool={}
for source in [0,55.5,111]:
 for phi in [30,45,60]:
  real=simulate(source,phi,2)
  if source==55.5 and phi==45:
   assert np.allclose(real,archive['range_m'],rtol=0,atol=1e-8)
  for mu in [.41,.55]:
   for model,ang in models.items():
    R=real if model!='Flat' else np.broadcast_to(source+speed**2*np.sin(2*np.deg2rad(phi))/gravity,real.shape)
    h,S=deposition(R,mu,ang)
    y=S.mean(axis=1)
    tag=[source,phi,mu,model]
    cases.append(tag+[h[0].sum(),h[1:6].sum(),h[-1].sum(),abs(1-h.sum()),beta(y),y[-1]/y[0],normalize(S)[0,9]])
    pool[source,phi,mu,model]=S
    for k,j in np.ndindex(S.shape):
     cells.append(tag+[k+4,j*30,h[k+1,j],S[k,j],normalize(S)[k,j]])
    for (day,key,mask),a in opt.items():
     scores.append(tag+[day,key,mask,np.mean(abs(normalize(S)-a)),np.mean(abs(normalize(S)[1:]-a[1:]))])
config='source_m phi mu model '.split()
T=pd.DataFrame(cases,columns=config+'inside target outside closure exponent outer_inner west4'.split())
C=pd.DataFrame(cells,columns=config+'ring start mass_fraction density_per_m2 relative'.split())
A=pd.DataFrame(scores,columns=config+'date metric mask mae mae_no_first'.split())
assert len(T)==72 and len(C)==4320
# Flat surface analytic check for a point source: mass beyond r proportional to r^(-3mu/2).
for mu in [.41,.55]:
 p=pool[0,45,mu,'Flat'].mean(1)
 theory=-np.diff(np.arange(4.,10.)**(-1.5*mu))/area
 assert np.max(abs(p/p[0]-theory/theory[0]))<.08
ref=pool[55.5,45,.41,'Terrain'].mean(1)
def predict(y,v):
 z=v/v.mean()
 predictions=[]
 for j in range(5):
  ok=np.arange(5)!=j
  design=np.c_[np.ones(5),z]
  f=nnls(design[ok],y[ok])[0]
  predictions.append([y[ok].mean(),z[j]*(z[ok]@y[ok])/(z[ok]@z[ok]),design[j]@f])
 return np.array(predictions)
for day in days:
 for key in ['magnitude','bright','dark']:
  for mask in ['full','screened']:
   q=obs[(obs.pair==day)&(obs['mask']==mask)].groupby('ring')[key].mean().to_numpy()
   assert (q>0).all() and len(q)==5
   preds=predict(q,ref)
   errors=abs(preds-q[:,None]).mean(0)
   fits.append([day,key,mask,beta(q),-np.polyfit(np.log(radii[1:]),np.log(q[1:]),1)[0],q[-1]/q[0],*errors])
   for j,y0 in enumerate(q):
    rad.append([day,key,mask,radii[j],y0,ref[j],*preds[j]])
F=pd.DataFrame(fits,columns='date metric mask exponent omit_first outer_inner constant proportional offset'.split())
U=pd.DataFrame(rad,columns='date metric mask radius_D observed density_per_m2 pred_constant pred_proportional pred_offset'.split())
for key,table in [('balance',T),('cells',C),('direction',A),('fits',F),('profiles',U)]:
 table.to_csv(out/(key+'.csv'),index=False)
t=T.query("model=='Terrain'")
print(t[['target','exponent','outer_inner','west4']].agg(['min','max']).round(5))
print('closure',T.closure.max())
print(t.query('source_m==55.5 and phi==45').round(6).to_string(index=False))
print(F.query("mask=='full' and metric!='dark'").round(5).to_string(index=False))
print(A.query("source_m==55.5 and phi==45 and mu==.41 and mask=='full' and metric=='bright'").pivot(index='date',columns='model',values='mae').round(4))
print('ref',ref*1e6)

# Numerical sensitivity and conditional equivalent thickness, not an absolute estimate.
speed0=speed
speed=np.arange(15,75.001,.05)
Rfine=simulate(55.5,45,2)
_,fine=deposition(Rfine,.41,np.ones(360))
speed=speed0
print('fine change',np.max(abs(fine.mean(1)/ref-1)),beta(fine.mean(1)))
checks=[]
for tag,S in pool.items():
 for (day,key,mask),h in U.groupby(['date','metric','mask']):
  y=h.observed.to_numpy()
  mae=abs(predict(y,S.mean(1))-y[:,None]).mean(0)
  checks.append([*tag,day,key,mask,*mae])
K=pd.DataFrame(checks,columns=config+'date metric mask constant proportional offset'.split())
K.to_csv(out/'validation.csv',index=False)
for mask0 in ['full','screened']:
 q=K[(K['mask']==mask0)&(K.metric=='magnitude')&(K.model=='Terrain')]
 print(mask0,[(day,(v.proportional<v.constant).sum(),(v.offset<v.constant).sum()) for day,v in q.groupby('date')])
cal=pd.DataFrame(dict(radius_D=radii,area_m2=area,modeled_fraction=ref*area,per_m2=ref,
                     kg_m2_per_1e6kg=ref*1e6,mm_per_1e6kg_at_1500=ref*1e6/1500*1000))
cal.to_csv(out/'conversion.csv',index=False)
print(cal.round(6).to_string(index=False))
print('screen',F.query("mask=='screened' and metric=='magnitude'").exponent.values)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1aab6','text.color':'#142e46','pdf.fonttype':42})
fig,axes=plt.subplots(2,2,figsize=(10.6,6.4),layout='constrained')
a,b,c,e=axes.ravel()
colors=['#00786a','#b4401b','#6156a0','#747f8d']
labels=['Dec 2025','Mar 2026','Aug 2026','Aug–Mar']
for i,mu in enumerate([.41,.55]):
 v=t[(t.mu==mu)&(t.source_m==55.5)&(t.phi==45)].iloc[0]
 left=0
 for j,(key,col,label) in enumerate(zip(['inside','target','outside'],['#375880','#008577','#b65627'],['<4 D','4–9 D','>9 D'])):
  p=100*v[key]
  a.barh(i,p,left=left,color=col,height=.51,label=label if not i else None)
  a.text(left+p/2,i,f'{p:.1f}',ha='center',va='center',color='white',fontsize=7.5 if j==2 else 9,weight='bold')
  left+=p
 y=pool[55.5,45,mu,'Terrain'].mean(1)*1e9
 b.plot(radii,y,'o-',color=colors[i],label=f'μ = {mu:.2f}')
a.set(yticks=[0,1],yticklabels=['μ = 0.41','μ = 0.55'],ylim=(1.5,-.88),xlim=(0,100),xlabel='Mass in modeled speed interval (%)')
a.legend(loc='upper center',ncol=3,frameon=False)
b.set(xticks=radii,xlabel='Radius (D)',ylabel='Surface density (g/m² per 1000 t)')
assert np.allclose(b.lines[0].get_ydata(),cal.kg_m2_per_1e6kg*1000)
assert b.get_ylim()[1]>max(b.lines[0].get_ydata())
b.legend(frameon=False)
sc=np.stack([s.mean(1)/s[0].mean() for tag,s in pool.items() if tag[3]=='Terrain'])
c.fill_between(radii,sc.min(0),sc.max(0),color='#bcc7ce')
c.plot(radii,ref/ref[0],'-',c='#15293c',lw=2,label='Deposition')
for j,day in enumerate(days):
 y=U[(U.date==day)&(U['mask']=='full')&(U.metric=='magnitude')].observed.values
 c.plot(radii,y/y[0],marker='o',ls='--' if j==3 else '-',color=colors[j],label=labels[j],ms=4)
c.set(xticks=radii,xlabel='Radius (D)',ylabel='Relative to 4–5 D',ylim=(0,1.38))
c.legend(ncol=3,frameon=False,fontsize=8,loc='upper center',columnspacing=.8)
v=F.query("mask=='full' and metric=='magnitude'")
for j,(key,col,label) in enumerate(zip(['constant','proportional','offset'],['#889299','#b65627','#008577'],['Constant','Mass only','Mass + offset'])):
 e.bar(np.arange(4)+.25*(j-1),v[key].values*1000,width=.24,color=col,label=label)
e.set(xticks=np.arange(4),xticklabels=['Dec','Mar','Aug','Aug–Mar'],ylabel='Held-out MAE (× 1000)',ylim=(0,36))
e.legend(loc='upper center',frameon=False,ncol=3,fontsize=8,columnspacing=.8)
for ax,title in zip(axes.ravel(),['A   Mass balance, 15–75 m/s','B   Conditional surface density','C   Deposition and optical magnitude','D   Prediction of withheld rings']):
 ax.set_title(title,loc='left',weight='bold',fontsize=10.5)
 if ax!=a:ax.grid(axis='y',alpha=.22);ax.set_axisbelow(True)
for ext in ['png','pdf']:fig.savefig(out/('deposition.'+ext),dpi=310)
pic=Image.open(out/'deposition.png');pic.thumbnail((1000,650));pic.save(out/'preview.png')

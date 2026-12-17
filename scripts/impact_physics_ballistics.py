"""Lunar ejecta first-contact scenarios. No mass or optical calibration."""
from pathlib import Path
import numpy as np, pandas as pd, rasterio as rio
from scipy.ndimage import map_coordinates
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
g=Path('outputs/geometry')
out=g/'impact_physics_ballistics_v1'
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
def score(pred,actual):
 return np.mean(abs(pred-actual)),np.corrcoef(pred.ravel(),actual.ravel())[0,1] if np.std(pred)>1e-10 else np.nan
def counts(R,w):
 n=np.histogram2d(R.ravel(),np.broadcast_to(az[:,None],R.shape).ravel(),bins=[np.arange(4,10)*D,np.arange(0,361,30)],weights=w.ravel())[0]
 return normalize(n)
rows=[];stats=[];cells=[];bounds=[];pool={};paths=[]
for origin in [0,55.5,111]:
 for phi in [30,45,60]:
  flat=origin+speed**2*np.sin(2*np.deg2rad(phi))/gravity
  assert abs(simulate(origin,phi,2,True)[0]-flat).max()<.02
  R=simulate(origin,phi,2)
  if origin==55.5 and phi==45:
   fine=simulate(origin,phi,1)
   print('convergence',abs(fine-R).max(),np.mean((fine//D)!=(R//D)))
   assert abs(fine-R).max()<2
   central=R
   np.savez_compressed(out/'landing.npz',azimuth=az,speed=speed,range_m=R,flat_m=flat)
  for target in [888,999,1110]:
   u=np.array([np.interp(target,v,speed) for v in R])
   for label,sel in [('West',west),('East',east),('All',az>0)]:
    bounds.append([origin,phi,target,label,np.sqrt((target-origin)*gravity/np.sin(2*np.deg2rad(phi))),*np.percentile(u[sel],[0,50,100])])
  ix=np.where(speed==40)[0][0]
  for j in range(360):paths.append([origin,phi,az[j],flat[ix],R[j,ix],R[j,ix]-flat[ix]])
  for power in [0,2]:
   w=(speed/40)**(-power)
   for model,ang in models.items():
    weights=ang[:,None]*w
    N=counts(R if model!='Flat' else np.broadcast_to(flat,R.shape),weights)
    pool[origin,phi,power,model]=N
    for (day,key,mask),actual in opt.items():
     for first in [0,1]:
      err,corr=score(N[first:],actual[first:])
      rows.append([origin,phi,power,model,day,key,mask,4+first,err,corr,N[0,9],actual[0,9]])
    if origin==55.5 and phi==45 and power==0:
     for k,j in np.ndindex(N.shape):
      cells.append([model,4+k,j*30,N[k,j],*[opt[day,'bright','full'][k,j] for day in days]])
B=pd.DataFrame(bounds,columns='source_m angle_deg target_m direction flat_mps low median high'.split())
P=pd.DataFrame(paths,columns='source_m angle_deg azimuth flat_m terrain_m shift_m'.split())
S=pd.DataFrame(rows,columns='source_m angle_deg speed_power model date metric mask first_ring mae corr west4_pred west4_obs'.split())
C=pd.DataFrame(cells,columns='model ring start predicted dec mar aug control'.split())
assert np.allclose(S[S.model=='Flat'].west4_pred,1)
assert len(S)==18*4*16*2 and S.mae.notna().all()
for t,key in [(P,'range40'),(S,'scores'),(C,'sectors'),(B,'speeds')]:t.to_csv(out/(key+'.csv'),index=False)
sel=S.query("metric=='bright' and mask=='full' and first_ring==4")
main=sel.query("source_m==55.5 and angle_deg==45 and speed_power==0")
print(main.pivot(index='date',columns='model',values='mae').round(3))
print(main.query("model=='Terrain'")[['date','west4_pred','west4_obs','corr']])
print(B.query("source_m==55.5 and angle_deg==45 and direction=='West'").round(3))
print(P.query("source_m==55.5 and angle_deg==45").groupby(P.azimuth//30).shift_m.mean().round(2))
for low in [4,5]:
 t=S.query("metric=='bright' and mask=='full' and first_ring==@low").pivot(index=['date','source_m','angle_deg','speed_power'],columns='model',values='mae')
 print(low,t.lt(t.Flat,axis=0).groupby(level=0).sum())
print(sel.query("model=='Terrain'").west4_pred.agg(['min','max']))

# Rotate an axis, not a directed ray. Scores are descriptive, not held-out discovery.
angles=np.arange(0,180,5)
rot=[]
for axis in angles:
 weights=np.broadcast_to((1+.5*np.cos(np.deg2rad(2*(az-axis))))[:,None],central.shape)
 n=counts(central,weights)
 if axis==105:assert np.allclose(n,pool[55.5,45,0,'Axis'])
 for (day,key,mask),actual in opt.items():
  for start in [0,1]:
   rot.append([day,key,mask,axis,4+start,score(n[start:],actual[start:])[0]])
H=pd.DataFrame(rot,columns='date metric mask axis first_ring mae'.split())
H.to_csv(out/'rotation.csv',index=False)
print('rotation')
sub=H.query("mask=='full' and first_ring==4")
for (key,day),v in sub.groupby(['metric','date']):
 val=v[v.axis==105].mae.iloc[0]
 print(key,day,v.loc[v.mae.idxmin(),'axis'],round(v.mae.min(),4),int((v.mae<val).sum()+1),round(val,4))
print('screened',S.query("metric=='bright' and mask=='screened' and first_ring==4 and source_m==55.5 and angle_deg==45 and speed_power==0").pivot(index='date',columns='model',values='mae').round(3))
print('flat range',flat[0],P.query('source_m==55.5 and angle_deg==45').flat_m.mean())
print('speed envelope',B.query("direction=='West'").groupby("target_m").agg({'low':'min','high':'max'}))
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9baab9','text.color':'#142e46','pdf.fonttype':42})
fig,axes=plt.subplots(2,2,figsize=(11,6.55),layout='constrained')
a,b,cx,e=axes.ravel()
colors=['#007869','#b4431c','#575399','#737f89']
dist=np.arange(55.5,1220,2)
ground=height(dist)
surf=ground-ground[:,0,None]
s=dist-55.5
z=s-gravity*s**2/40**2
a.axvspan(888,1110,color='#eddbac',alpha=.5)
a.plot(dist,np.where(z>=0,z,np.nan),color='#183457',label='Flight to flat ground',lw=1.7)
for lab,sl,col in [('West',west,colors[1]),('East',east,colors[0])]:
 a.plot(dist,surf[sl].mean(0),label=lab+' terrain',lw=1.8,c=col)
 hit=central[sl,np.where(speed==40)[0][0]].mean()
 a.scatter(hit,hit-55.5-gravity*(hit-55.5)**2/40**2,color=col,s=38,zorder=4)
a.axhline(0,ls='--',lw=.8,c='gray')
a.set(xlabel='Distance from crater center (m)',ylabel='Height above launch (m)',ylim=(-40,307),xlim=(0,1220))
a.legend(loc='upper center',ncol=3,frameon=False,fontsize=8)
b.axvspan(270,300,color='#eddbac',alpha=.5)
for j,phi in enumerate([30,45,60]):
 v=P.query('source_m==55.5 and angle_deg==@phi')
 b.plot(v.azimuth,v.shift_m,color=colors[j],label=str(phi)+'°',lw=1.6)
b.axhline(0,c='gray',ls='--',lw=.8)
b.set(xlim=(0,360),xticks=np.arange(0,361,45),xlabel='Azimuth clockwise from north (°)',ylabel='Range change (m)')
b.legend(frameon=False,ncol=3,loc='lower left')
cx.axvspan(270,300,color='#eddbac',alpha=.5)
for j,day in enumerate(days):
 cx.plot(sector+15,opt[day,'bright','full'][0],color=colors[j],marker='o',ms=3,label=day,ls='--' if j==3 else '-')
cx.plot(sector+15,pool[55.5,45,0,'Terrain'][0],c='#131c2d',lw=2,label='Landing count')
cx.set(xlim=(0,360),xticks=np.arange(0,361,45),xlabel='Sector center (°)',ylabel='Relative to ring mean',ylim=(0,max(opt[day,'bright','full'][0].max() for day in days)*1.35))
cx.legend(frameon=False,ncol=3,loc='upper center',fontsize=7.8)
e.axvline(105,color='#333333',lw=1,ls=':')
for j,day in enumerate(days):
 v=sub[(sub.date==day)&(sub.metric=='bright')]
 y=v.mae.to_numpy()
 e.plot(v.axis,y,color=colors[j],label=day,ls='--' if j==3 else '-',lw=1.8)
 e.scatter(v.axis.iloc[np.argmin(y)],y.min(),color=colors[j],s=25)
e.set(xlim=(0,180),xticks=[0,30,60,90,105,135,165],xlabel='Axis orientation modulo 180°',ylabel='Mean absolute error')
for ax,title in zip(axes.ravel(),['A   First contact at 40 m/s and 45°','B   Terrain minus flat range at 40 m/s','C   Landing count and brightening at 4–5 D','D   Rotating the bidirectional model, 4–9 D']):
 ax.set_title(title,loc='left',weight='bold',fontsize=10.5)
 ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
for ext in ['png','pdf']:fig.savefig(out/('ballistics.'+ext),dpi=310)
pic=Image.open(out/'ballistics.png');pic.thumbnail((1020,650));pic.save(out/'preview.png')

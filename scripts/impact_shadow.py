"""McGetchin west illumination test. Run from LunarSafeMap root."""
from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import re,json,cv2 as cv,numpy as np,pandas as pd,rasterio as rio
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
cv.setNumThreads(2)
g=Path('outputs/geometry')
out=g/'impact_shadow_v1'
out.mkdir(exist_ok=True)
o=g/'impact_mc10g_v1'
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

def estimate(x,B,s):
 q,tau=x
 return np.log1p((-np.expm1(-tau*s))*(q/B-1))
def solve(B,s,y):
 return min([least_squares(lambda x:estimate(x,B,s)-y,[1,h],bounds=([.2,0],[3,12])) for h in [.1,2]],key=lambda fit:fit.cost).x

E=np.load(g/'impact_mc10d_v1/change.npy')[268:1349,268:1349]
common=np.isfinite(E+M+A)
ok=common&(R>=4)&(R<11)
x=X[ok].astype(float);y=-Y[ok].astype(float)
reg=R[ok]<9
r=R[ok];idx=(np.floor(r).astype(int)-4)*12+(az[ok]//30).astype(int)
mc=pd.read_csv(g/'impact_physics_annulus_v1/sectors.csv').query("mask=='full' and pair=='Aug 2026'").sort_values(['ring','start'])
ring=mc.ring.to_numpy();v=mc.start.to_numpy()
up=(ring==4)&mc.uphill.to_numpy()
dep=pd.read_csv(g/'impact_physics_deposition_v1/cells.csv').query("source_m==55.5 and phi==45 and mu==0.41 and model=='Terrain'")
s=dep.sort_values(['ring','start']).density_per_m2.to_numpy();s=s/s[:12].mean()
old=pd.read_csv(g/'impact_physics_photometry_v1/summary.csv').query("site=='McGetchin'")
rad=1737400
cx=np.radians(67.1765-180)*rad*np.cos(np.radians(1))
cy=np.radians(1.3536)*rad
with rio.open('data/raw/terrain/mcgetchin/NAC_DTM_MCGETCHIN03.TIF') as ds:
 c0,r0=(~ds.transform)*(cx,cy)
 win=rio.windows.Window(round(c0)-1300,round(r0)-1300,2601,2601)
 Z=ds.read(1,window=win,masked=True,boundless=True).filled(np.nan)
 c0-=win.col_off+.5;r0-=win.row_off+.5
 assert Z.shape==(2601,2601) and np.allclose(ds.res,(3.,3.))
print('DTM',np.nanmin(Z),np.nanmax(Z),np.isfinite(Z).mean(),c0,r0,flush=True)
def grid(z,x,y):
 return map_coordinates(z,[r0-y/3,c0+x/3],order=1,mode='constant',cval=np.nan)
# Locate stable microrelief using the before image only. Fit even tiles, test odd.
def hp(a):
 return cv.GaussianBlur(a,(0,0),1)-cv.GaussianBlur(a,(0,0),4)
syn=hp(grid(np.gradient(gaussian_filter(Z,1),3,axis=1),X,-Y))
obs=hp(np.log(np.maximum(pre,.01)))
rows=[]
for j in range(78,1003,84):
 for i in range(78,1003,84):
  if not 4.7<R[j,i]<10.4:continue
  a=obs[j-32:j+32,i-32:i+32];b=syn[j-64:j+64,i-64:i+64]
  if not np.isfinite(b).all() or not np.all(pre[j-32:j+32,i-32:i+32]>.12):continue
  _,q,_,(u,w)=cv.minMaxLoc(cv.matchTemplate(b,a,cv.TM_CCOEFF_NORMED))
  rows.append([X[j,i],-Y[j,i],(u-32)*5,(32-w)*5,q,((i+j-156)//84)%2])
t=pd.DataFrame(rows,columns='x y dx dy corr held'.split())
print(t.describe().round(2),flush=True)
def basis(x,y):return np.column_stack([np.ones(len(x)),x/1000,y/1000])
fit=(t.held==0)&(t['corr']>.35)
assert fit.sum()>=6
B=basis(t.x,t.y);D=t[['dx','dy']].values
coef=least_squares(lambda p:(B[fit]@p.reshape(3,2)-D[fit]).ravel(),np.zeros(6),loss='soft_l1',f_scale=5).x.reshape(3,2)
t['residual_m']=np.linalg.norm(B@coef-D,axis=1)
t.to_csv(out/'registration.csv',index=False)
print(coef,t.query('held==1 and corr>.35').residual_m.describe(percentiles=[.5,.9]),flush=True)
shift=basis(x,y)@coef;xx=x+shift[:,0];yy=y+shift[:,1]
np.savez(out/'geometry.npz',coef=coef)
headers=json.loads((o/'metadata.json').read_text())
def meta(id):
 h=next(b for b in headers if b['id']==id)
 raw=' '.join(re.sub('<.*?>',' ',Path('data/raw/impact/mc10b',id+'.html').read_text()).split())
 def get(k):return float(re.search(k+r' ([-.0-9]+)',raw)[1])
 return h,[get(k) for k in ['Sub solar latitude','Sub solar longitude','Sub spacecraft latitude','Sub spacecraft longitude','Target center distance','Center latitude','Center longitude']]
ids=['M1113730318LC','M1529539464LC','M1529539464RC','M1542395927LC','M1542395927RC']
info=[meta(id) for id in ids]
print(info[0][1],flush=True)
def unit(a,b,c):
 l=np.sqrt(a*a+b*b+c*c)
 return a/l,b/l,c/l
def vectors(k,x,y,z,center=False):
 h,(sl,so,cl,co,dist,lat,lon)=info[k]
 la=np.radians(1.3536)+y/rad;lo=np.radians(67.1765)+x/(rad*np.cos(np.radians(1)))
 # Estimate spacecraft displacement along the image track from the four corners.
 p=np.array(h['corners']);track=(p[2]+p[3]-p[1]-p[0])/2
 tx,ty=track/np.linalg.norm(track)
 u=x-np.radians(lon-67.1765)*rad*np.cos(la)
 w=y-np.radians(lat-1.3536)*rad
 along=tx*u+ty*w
 def vec(phi,lam,q):
  e=np.cos(phi)*np.sin(lam-lo)
  n=np.sin(phi)*np.cos(la)-np.cos(phi)*np.sin(la)*np.cos(lam-lo)
  up=np.sin(phi)*np.sin(la)+np.cos(phi)*np.cos(la)*np.cos(lam-lo)-q
  return unit(e,n,up)
 sun=vec(np.radians(sl),np.radians(so),0)
 view=vec(np.radians(cl)+ty*along/rad,np.radians(co)+tx*along/(rad*np.cos(la)),(rad+z)/(dist*1000))
 return sun,view
pairs=['Mar 2026','Aug 2026','Aug vs Mar']
pairs_idx=[(0,1),(0,2),(1,2)]
changes=[M[ok],A[ok],(A-M)[ok]]
bases=[pre[ok],pre[ok],hm[ok]]
print('n',len(x),reg.sum(),flush=True)
def select(kernels):
 return [kernels[0],np.where(cm[ok],kernels[2],kernels[1]),np.where(ca[ok],kernels[4],kernels[3])]
def ls(e,n,sun,view):
 def dot(d):return (d[2]-e*d[0]-n*d[1])/np.sqrt(1+e*e+n*n)
 a=dot(sun);b=dot(view)
 return np.where((a>.05)&(b>.05),np.log(np.maximum(.001,a)/np.maximum(.001,a+b)*(sun[2]+view[2])/sun[2]),np.nan)
# Frozen coarse baseline from the archived photometry model
with rio.open(g/'impact_mc10d_v1/height.tif') as ds:
 step=ds.transform.a;dx=float(step*np.cos(np.deg2rad(1.3536)))
 c0a,r0a=(~ds.transform)*(np.radians(67.1765-180)*rad,cy)
 north0,east0=np.gradient(ds.read(1).astype(float),step,dx)
 coords=[r0a-.5+(-y+40)/step,c0a-.5+(x+40)/dx]
 ec,nc=[map_coordinates(f,coords,order=1) for f in (east0,-north0)]
ge=pd.read_csv(g/'impact_physics_photometry_v1/geometry.csv')
def constant(k,branch):
 a=ge[(ge['product']==ids[k])&(ge.branch==branch)].iloc[0]
 def vec(i,j):
  i,j=np.radians([i,j]);return np.sin(i)*np.sin(j),np.sin(i)*np.cos(j),np.cos(i)
 return vec(a.inc,a.sun_az),vec(a.emission,a.view_az)
zeros=[np.zeros_like(x)]*3
coarse=[select([ls(ec,nc,*constant(k,b)) for k in range(5)]) for b in [-1,1]]
results=[];cells=[];masks=[];angles=[]
def evaluate(run,model,ks,valid,branch=0):
 ii=valid&reg;bb=valid&~reg
 count=np.bincount(idx[ii],minlength=60)
 assert count.min()>100 and bb.sum()>1000
 def mean(a):return np.bincount(idx[ii],weights=a[ii])/count
 for name,base,z,(a,b) in zip(pairs,bases,changes,pairs_idx):
  obs=mean(z-np.median(z[bb]))
  y1=z-ks[b]+ks[a];y1-=np.median(y1[bb]);yc=mean(y1)
  b0=base*np.exp(-ks[a]);B=mean(b0)/np.median(b0[bb])
  pred=np.zeros(60)
  for j in range(0,360,30):
   test=v==j;train=np.abs((v-j+180)%360-180)>30
   pred[test]=estimate(solve(B[train],s[train],yc[train]),B[test],s[test])
  pred+=obs-yc
  results.append([run,model,branch,name,ii.sum(),bb.sum(),count.min(),obs[up].mean(),yc[up].mean(),pred[up].mean(),np.abs(pred-obs).mean(),(yc[up]>0).sum(),up.sum()])
  if run=='main':
   for i in range(60):cells.append([model,branch,name,ring[i],v[i],up[i],count[i],obs[i],yc[i],pred[i]])
full=np.ones_like(reg)
evaluate('replay','Raw',zeros,full)
for b,k in zip([-1,1],coarse):evaluate('replay','237 m',k,full,b)
def run_case(tag,du,dv,smooth):
 u=xx+du;w=yy+dv
 z=grid(Z,u,w)
 gy,gx=np.gradient(gaussian_filter(Z,smooth),3)
 e=grid(gx,u,w);n=-grid(gy,u,w)
 track=[];shade=[];unknown=[]
 for k in (0,1,3):
  sun,view=vectors(k,u,w,z)
  a,b,h=sun;l=np.hypot(a,b);a=a/l;b=b/l;rise=h/l
  # Stop rays when they exceed the highest terrain inside the extraction.
  shadow=np.zeros(len(u),bool);missing=~np.isfinite(z)
  ceiling=np.nanmax(Z)
  # Use a 3 m sampled ray path, with conservative block bounds to skip distant tests.
  from scipy.ndimage import maximum_filter
  for start,stop in [(3,30),(33,99),(102,300),(303,1050)]:
   top=grid(bounds[stop],u,w)
   need=np.where(~missing&~shadow&((z+rise*start<=top)|~np.isfinite(top)))[0]
   for d0 in range(start,stop+1,3):
    if not len(need):break
    zz=grid(Z,u[need]+a[need]*d0,w[need]+b[need]*d0)
    shadow[need]|=zz>z[need]+rise[need]*d0
    missing[need]|=~np.isfinite(zz)
    need=need[~(shadow[need]|missing[need])&(z[need]+rise[need]*(d0+3)<ceiling)]
  shade.append(shadow);unknown.append(missing)
 for k in range(5):
  sun,view=vectors(k,u,w,z)
  track.append(ls(e,n,sun,view))
  if tag=='main':
   inc=np.degrees(np.arccos(sun[2]));em=np.degrees(np.arccos(view[2]))
   angles.append([ids[k],*np.nanpercentile(inc,[5,50,95]),*np.nanpercentile(em,[5,50,95])])
 high=select(track)
 fixed=[select([ls(e,n,*constant(k,b)) for k in range(5)]) for b in [-1,1]]
 prevalid=np.isfinite(np.sum(high+fixed[0]+fixed[1],axis=0))&~np.any(unknown,axis=0)
 valid=prevalid&~np.any(shade,axis=0)
 masks.append([tag,reg.sum(),np.isfinite(z[reg]).sum(),prevalid[reg].sum(),*[np.sum(h&reg) for h in shade],np.sum((prevalid&~valid)&reg),valid[reg].sum(),valid[~reg].sum()])
 print('mask',masks[-1],flush=True)
 if tag=='main':
  evaluate('before_shadow','3 m variable',high,prevalid)
  for j,b in enumerate([-1,1]):
   evaluate(tag,'237 m',coarse[j],valid,b)
   evaluate(tag,'3 m fixed',fixed[j],valid,b)
  np.savez_compressed(out/'mask.npz',valid=valid,prevalid=prevalid,ok=ok,shadow=np.stack(shade))
 evaluate(tag,'Raw',zeros,valid)
 evaluate(tag,'3 m variable',high,valid)
from scipy.ndimage import maximum_filter
bounds={d0:maximum_filter(np.nan_to_num(Z,nan=1e5),size=2*(d0//3+3)+1) for d0 in [30,99,300,1050]}
def write():
 T=pd.DataFrame(results,columns='run model branch pair target background min_cell observed corrected predicted mae positive sectors'.split())
 T.to_csv(out/'results.csv',index=False)
 pd.DataFrame(cells,columns='model branch pair ring start uphill n observed corrected predicted'.split()).to_csv(out/'cells.csv',index=False)
 pd.DataFrame(masks,columns='run available dtm lit_candidate jan2013 mar2026 aug2026 additional_mask retained background'.split()).to_csv(out/'coverage.csv',index=False)
 pd.DataFrame(angles,columns='product inc05 inc50 inc95 em05 em50 em95'.split()).to_csv(out/'angles.csv',index=False)
 return T
T=write()
for name in pairs:
 for label,ref in [('Raw','Raw'),('237 m','LS')]:
  a1=T[(T.pair==name)&(T.model==label)][['observed','corrected','predicted','mae']].mean().values
  a2=old[(old.pair==name)&(old.model==ref)][['observed','corrected','predicted','mix_mae']].values[0]
  print(name,label,np.max(np.abs(a1-a2)),flush=True)
  assert np.allclose(a1,a2,atol=1e-5)
for case in [('main',0,0,1),('E5',5,0,1),('W5',-5,0,1),('N5',0,5,1),('S5',0,-5,1),('fine',0,0,0),('smooth',0,0,2)]:
 run_case(*case)
 T=write()
 print(T.tail(3).round(5).to_string(index=False),flush=True)

C=pd.read_csv(out/'cells.csv')
T=pd.read_csv(out/'results.csv')
tab=T.query("run=='main'").groupby(['pair','model'],sort=False)[['observed','corrected','predicted','mae']].mean().reset_index()
tab.to_csv(out/'summary.csv',index=False)
contrast=[]
for (model,name),b in C.query("ring==4").groupby(['model','pair']):
 h=b.groupby('start').mean(numeric_only=True).sort_index()
 mask=h.uphill.to_numpy().astype(bool);opp=np.roll(mask,6)
 assert not (mask&opp).any()
 for col in ['observed','corrected','predicted']:
  vals=h[col].values
  contrast.append([model,name,col,vals[mask].mean(),vals[opp].mean(),(vals[mask]-vals[opp]).mean()])
D=pd.DataFrame(contrast,columns='model pair metric uphill opposite contrast'.split())
D.to_csv(out/'contrast.csv',index=False)
print(D.query("model=='3 m variable'").round(6).to_string(index=False))
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':'#939aa1','text.color':'#152536','axes.labelcolor':'#152536'})
fig,ax=plt.subplots(2,2,figsize=(10.6,6.3),layout='constrained')
cols=['#0e7776','#6828c4','#b25925']
for j,name in enumerate(pairs):
 h=C.query("model=='3 m variable' and ring==4 and pair==@name").sort_values('start')
 a=ax.flat[j]
 for ang in h.loc[h.uphill,'start']:a.axvspan(ang,ang+30,color='#eae1fc',lw=0)
 for metric,col,m,lab in zip(['observed','corrected','predicted'],['#343e49',cols[j],'#bf4274'],['o','s','^'],['Observed','Corrected','Predicted on observed scale']):
  a.plot(h.start+15,1000*h[metric],marker=m,lw=1.35,ms=4,color=col,ls='--' if m=='^' else '-',label=lab)
 a.axhline(0,color='#7a858c',lw=.7);a.set(xlim=(0,360),xticks=np.arange(0,361,60),xlabel='Azimuth (degrees)',ylabel='Log change × 1,000')
 a.set_title(['A   March 2026 vs January 2013','B   August 2026 vs January 2013','C   August vs March 2026   |   post-impact control'][j],loc='left',weight='bold',fontsize=10)
a=ax.flat[3]
for j,name in enumerate(pairs):
 b=tab[tab.pair==name].set_index('model').loc[['Raw','237 m','3 m fixed','3 m variable']]
 a.plot(range(4),b.mae*1000,'o-',color=cols[j],label=name)
a.set(xticks=range(4),xticklabels=['Raw','237 m','3 m fixed','3 m varying'],ylabel='Held-out MAE × 1,000',xlabel='Terrain and viewing geometry')
a.legend(frameon=False,fontsize=8,ncol=3,loc='lower center');a.set_ylim(13,31)
a.set_title('D   Prediction error across 60 cells',loc='left',weight='bold',fontsize=10)
import matplotlib.patches as patches
handles,labs=ax.flat[0].get_legend_handles_labels()
fig.legend(handles+[patches.Patch(color='#eae1fc')],labs+['Uphill sectors (4–5 D)'],loc='outside upper center',ncol=4,frameon=False)
for ext,dpi in [('png',160),('pdf',300)]:fig.savefig(out/('shadow.'+ext),dpi=dpi)

assert len(C)==1080 and len(T)==66 and np.isfinite(C.corrected).all()
assert (t.held==1).sum()>=10 and t.loc[t.held==1,'residual_m'].quantile(.9)<5
assert np.allclose(C.query("pair=='Aug 2026'").observed.values, C.query("pair=='Aug 2026'").observed.iloc[:60].values.tolist()*6,atol=1e-7)
print(tab.round(7).to_string(index=False))


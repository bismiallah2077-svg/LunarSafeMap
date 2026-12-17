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
out=g/'impact_physics_annulus_v1'
out.mkdir(exist_ok=True)

E=np.load(g/'impact_mc10d_v1/change.npy')[268:1349,268:1349]
days=['Dec 2025','Mar 2026','Aug 2026']
with rio.open(g/'impact_mc10d_v1/height.tif') as ds:
 Z=ds.read(1).astype(float);step=ds.transform.a
 assert np.all(Z!=ds.nodata) and 236<step<238
 x0,y0=np.deg2rad([67.1765-180,1.3536])*1737400
 c,r=(~ds.transform)*(x0,y0)
 dx=step*np.cos(np.deg2rad(1.3536))
 xx,yy=np.meshgrid((np.arange(65)+.5-c)*dx-40,(r-.5-np.arange(65))*step+40)
def bearing(e,n):return np.degrees(np.arctan2(e,n))%360
def gap(a,b):return abs((a-b+180)%360-180)
m=(np.hypot(xx,yy)>=888)&(np.hypot(xx,yy)<1998)
ge,gn,_=np.linalg.lstsq(np.c_[xx[m],yy[m],np.ones(m.sum())],Z[m],rcond=None)[0]
down=bearing(-ge,-gn)
print('plane',m.sum(),down,np.degrees(np.arctan(np.hypot(ge,gn))))

import pyogrio,shapely
common=np.isfinite(E+M+A)
bg=common&(R>=9)&(R<11)
maps=[np.where(common,z-np.median(z[bg]),np.nan) for z in [E,M,A,A-M]]
days+=['Aug vs Mar']
theta=np.arange(15,360,30)
up=gap(theta,down)>120
print('up',theta[up])
code=np.minimum((az/30).astype(int),11)
target=common&up[code]&(R>=4)&(R<5)
mare=pyogrio.read_dataframe('zip://'+str(Path('data/raw/impact/08/mare.zip').resolve()),bbox=(66.9,1.1,67.45,1.6))
assert len(mare)>0 and mare.crs.is_geographic
poly=shapely.union_all(mare.geometry)
lon=67.1765+np.rad2deg((X.astype(float)+40)/(1737400*np.cos(np.deg2rad(1.3536))))
lat=1.3536-np.rad2deg((Y.astype(float)+40)/1737400)
shapely.prepare(poly)
geo=shapely.contains_xy(poly,lon,lat)
print('geo',geo[target].mean(),geo[common&area].mean())
# Conservative low-brightness and high-gradient mask proxies on pre-event images.
pair=np.load(g/'impact_mc10d_v1/fine3.npz')
pe=cv.remap(cv.GaussianBlur(pair['a'],(0,0),.5),(X+40)/3+1400,(Y+40)/3+1400,cv.INTER_LINEAR)
clean=common.copy()
for v in [pe,pre]:
 gradient=np.hypot(*np.gradient(np.log(np.maximum(v,.001))))
 clean&=(v>np.percentile(v[common&area],10))&(gradient<np.percentile(gradient[common&area],90))
print('kept',clean[target].mean())
def summarise(site,days,maps,rad,az,valid,upslope,unit,variants):
 rows=[]
 ids=np.minimum((az/30).astype(int),11)
 for mode,mask in variants:
  for name,w in zip(days,maps):
   sel=valid&mask
   for k in range(4,9):
    for j in range(12):
     ok=sel&(rad>=k)&(rad<k+1)&(ids==j)
     v=w[ok]
     assert len(v)>10 and np.isfinite(v).all()
     rows.append([site,name,mode,k,j*30,upslope[j],len(v),abs(v).mean(),np.maximum(v,0).mean(),np.maximum(-v,0).mean(),unit[ok].mean()])
 return pd.DataFrame(rows,columns='site pair mask ring start uphill pixels magnitude bright dark mare_fraction'.split())
T=summarise('McGetchin',days,maps,R,az,common,up,geo,[('full',common),('screened',clean)])
def profile(t):
 return t[t.uphill].groupby(['pair','mask','ring'],sort=False)[['magnitude','bright','dark','mare_fraction']].mean().reset_index()
U=profile(T)
ref=pd.read_csv(g/'impact_mc10j_v1/profiles.csv')
assert np.allclose(U[U['mask'].eq('full')&U.pair.isin(days[:3])].magnitude,ref.up,atol=1e-6)
assert np.allclose(T.bright+T.dark,T.magnitude)
print(U[U.ring<6].round(5).to_string(index=False))
print(T[(T.ring==4)&T.uphill&(T['mask']=='full')][['pair','start','bright','dark','mare_fraction']].round(4).to_string(index=False))
# Share of same-sign upper-tail pixels and positional persistence after coarse block averaging
over=[]
for cell in [25,50,100]:
 def avg(w):
  q=((Y[target]+2700)//cell*300+(X[target]+2700)//cell).astype(int)
  n=np.bincount(q)
  good=n>=.5*(cell/5)**2
  return np.bincount(q,weights=w[target])[good]/n[good]
 blocks=np.stack([avg(w) for w in maps])
 for i,j in [(0,1),(0,2),(1,2),(0,3)]:
  u,v=blocks[[i,j]]
  top=abs(u)>=np.quantile(abs(u),.75)
  high=abs(v)>=np.quantile(abs(v),.75)
  over.append([cell,days[i],days[j],len(u),np.corrcoef(u,v)[0,1],high[top].mean(),(high&(u*v>0))[top].mean()])
O=pd.DataFrame(over,columns='cell_m first second blocks correlation top_overlap same_sign_overlap'.split())
print(O[O.cell_m==50].round(3).to_string(index=False))
for t,name in [(T,'sectors'),(U,'profile'),(O,'overlap')]:t.to_csv(out/(name+'.csv'),index=False)

# Recheck contrast against three outer rings, including separate chip backgrounds in west-lit pairs
checks=[]
for name,z,ch in zip(days,[E,M,A,A-M],[None,cm,ca,None]):
 for lo,hi in [(9,11),(9,10),(10,11)]:
  ref=common&(R>=lo)&(R<hi)
  for mode in (['shared','separate'] if ch is not None else ['shared']):
   zero=np.median(z[ref]) if mode=='shared' else np.where(ch,np.median(z[ref&ch]),np.median(z[ref&~ch]))
   w=z-zero
   for ang in theta[up]:
    mask=common&(code==int(ang//30))
    def calc(k):
     v=w[mask&(R>=k)&(R<k+1)]
     return np.array([np.maximum(v,0).mean(),np.maximum(-v,0).mean(),abs(v).mean()])
    x1,x2=calc(4),calc(5)
    checks.append([name,ang-15,lo,hi,mode,*x1,*(x1-x2)])
C=pd.DataFrame(checks,columns='date start lo hi mode bright dark magnitude bright_gap dark_gap gap'.split())
C.to_csv(out/'contrast.csv',index=False)
print(C.groupby(['date','start']).agg({'bright_gap':['min','max'],'gap':['min','max']}).round(4).to_string())
# 2013 September case. Terrain is post-event, used only as an orientation reference.
with rio.open(g/'impact_midas_05C_v1/run01/stack.tif') as ds:
 stack=ds.read()
 assert ds.descriptions==('2010','2013','2014','2022')
yy0,xx0=np.indices(stack.shape[1:],dtype=float)
xx0-=799.92273;yy0-=800.42934
rr=np.hypot(xx0,yy0)/34
aa=bearing(xx0,-yy0)
assert np.isfinite(stack[:,rr<12]).all()
dt=np.load('data/raw/impact/05DE/NAC_DTM_SEPTIMPACT_E172S3396.npz')
zz=dt['data'][0]
iy,ix=np.indices(zz.shape)
ex=(ix-float(dt['x']))*5+31.08
ny=-(iy-float(dt['y']))*5-52.57
sel=(np.hypot(ex,ny)>=136)&(np.hypot(ex,ny)<306)
assert np.isfinite(zz[sel]).all() and zz[sel].min()>-5000
ue,un,_=np.linalg.lstsq(np.c_[ex[sel],ny[sel],np.ones(sel.sum())],zz[sel],rcond=None)[0]
dslope=bearing(-ue,-un)
logs=[gaussian_filter(np.log(np.clip(np.nan_to_num(v,nan=.06),.001,1)),3) for v in stack]
mnames=['Before','Main','Alt','After','Alt A','Alt B']
mv=[]
for ii,jj in [(0,1),(1,2),(0,3),(2,3),(0,2),(1,3)]:
 v=logs[jj]-logs[ii]
 mv.append(v-np.median(v[(rr>=9)&(rr<11)]))
mt=summarise('MIDAS',mnames,mv,rr,aa,rr<12,gap(theta,dslope)>120,rr*np.nan,[('full',rr<12)])
mt.drop(columns='mare_fraction').to_csv(out/'midas.csv',index=False)
print('MIDAS slope',dslope)
print(profile(mt).query('ring<6').drop(columns='mare_fraction').round(4).to_string(index=False))
print('geo',geo[target].mean(),geo[common&area].mean(),clean[target].mean())

# Same 5-degree bins in successive rings to check radial alignment.
alignment=[]
for day,w in zip(days,maps):
 for start in range(240,360,5):
  for k in range(4,9):
   ok=common&(az>=start)&(az<start+5)&(R>=k)&(R<k+1)
   if ok.sum()>0:
    alignment.append([day,start,k,ok.sum(),w[ok].mean(),np.maximum(w[ok],0).mean()])
Q=pd.DataFrame(alignment,columns='date start ring pixels signed bright'.split())
Q.to_csv(out/'angular.csv',index=False)
print('sector maxima',Q.loc[Q.groupby(['date','ring']).bright.idxmax(),['date','start','ring']].pivot(index='date',columns='ring',values='start'))
assert np.allclose(C.query("mode=='shared' and lo==9 and hi==11").groupby('date').gap.mean().sort_index(),(U[(U['mask']=='full')&(U.ring==4)].set_index('pair').magnitude-U[(U['mask']=='full')&(U.ring==5)].set_index('pair').magnitude).sort_index(),atol=1e-6)
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9baab9','text.color':'#142e46','pdf.fonttype':42})
fig=plt.figure(figsize=(12.4,6.1),layout='constrained')
grid=fig.add_gridspec(2,12,height_ratios=[1.1,1])
axs=[]
for j,(day,w) in enumerate(zip(days,maps)):
 ax=fig.add_subplot(grid[0,3*j:3*j+3]);axs.append(ax)
 ix=np.s_[250:691,240:681]
 im=ax.imshow(np.where((R[ix]>=3)&(R[ix]<7),w[ix],np.nan),cmap='RdBu_r',vmin=-.13,vmax=.13,extent=(-1502.5,702.5,-752.5,1452.5),interpolation='nearest')
 ax.contour(X[ix],-Y[ix],geo[ix].astype(float),levels=[.5],colors='#008248',linewidths=1.2)
 for k in [4,5,6]:
  t=np.deg2rad(np.arange(240,361))
  ax.plot(222*k*np.sin(t),222*k*np.cos(t),color='#292636',lw=.85,ls='-' if k<6 else '--')
 for ang in [240,270,300,330,360]:
  t=np.deg2rad(ang)
  ax.plot(np.array([888,1332])*np.sin(t),np.array([888,1332])*np.cos(t),color='#292636',lw=.7)
 ax.plot(0,0,'k+',ms=8)
 ax.text(45,35,'Center',fontsize=8)
 ax.set(xlim=(-1420,220),ylim=(-720,1420),xticks=[-1200,-600,0],yticks=[-600,0,600,1200],xlabel='East (m)')
 if not j:ax.set_ylabel('North (m)')
 ax.set_title('ABCD'[j]+'   '+day,loc='left',weight='bold')
fig.colorbar(im,ax=axs,label='Signed log change',aspect=24,shrink=.92,pad=.012)
a,b,cx=[fig.add_subplot(grid[1,j:j+4]) for j in [0,4,8]]
red,blue='#b44022','#25598e'
def bars(ax,v,names):
 x=np.arange(len(names))
 ax.bar(x,1000*v.bright,color=red,label='Brightening',width=.63)
 ax.bar(x,-1000*v.dark,color=blue,label='Darkening',width=.63)
 ax.axhline(0,lw=.6,c='#394255')
 ax.set_xticks(x,names)
 ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
bars(a,U[(U.ring==4)&(U['mask']=='full')],['Dec','Mar','Aug','Aug–Mar'])
a.set(ylabel='Contribution (× 1000)',ylim=(-55,83))
a.legend(ncol=2,frameon=False,fontsize=8,loc='upper center')
for day,col in zip(days,['#197969','#b44022','#504d96','#7a8795']):
 v=C[C.date==day].groupby('start').gap.agg(['mean','min','max'])*1000
 b.plot(v.index+15,v['mean'],'o-',ms=4,c=col,label=day.split()[0] if day!=days[-1] else 'Aug–Mar')
 b.fill_between(v.index+15,v['min'],v['max'],color=col,alpha=.18)
b.axhline(0,c='#394255',lw=.6)
b.set(xticks=[255,285,315,345],xlabel='Sector center (° from north)',ylabel='Magnitude difference (× 1000)',ylim=(-21,67))
b.legend(ncol=4,loc='upper center',fontsize=7,frameon=False,columnspacing=.7,handlelength=1)
bars(cx,profile(mt).query('ring==4'),['Pre–pre','13–14','10–22','Post–post','10–14','13–22'])
cx.tick_params(axis='x',labelsize=7)
cx.set(ylabel='Contribution (× 1000)',xlabel='Image pair (year)')
for ax,title in zip([a,b,cx],['E   McGetchin uphill, 4–5 D','F   Inner minus outer, 4–5 vs 5–6 D','G   MIDAS uphill, 4–5 D']):
 ax.set_title(title,loc='left',weight='bold',fontsize=10)
for ext in ['png','pdf']:fig.savefig(out/('annulus.'+ext),dpi=320)
pic=Image.open(out/'annulus.png');pic.thumbnail((1100,600));pic.save(out/'preview.png')

# Exploratory proximity check, selected after viewing angular.csv.
from scipy.ndimage import distance_transform_edt
dist=5*(distance_transform_edt(geo)-distance_transform_edt(~geo))
proximity=[]
for k in range(4,9):
 for j in [255,260,265,270,275,280,285,290,295]:
  keep=common&(R>=k)&(R<k+1)&(az>=j)&(az<j+5)
  if not keep.any():continue
  proximity.append([k,j,keep.sum(),np.median(dist[keep]),(abs(dist[keep])<=100).mean(),*[w[keep].mean() for w in maps]])
G=pd.DataFrame(proximity,columns='ring angle count signed_distance_m within100 dec mar aug control'.split())
G.to_csv(out/'boundary.csv',index=False)
print(G.loc[G[['dec','mar','aug']].mean(axis=1).groupby(G.ring).idxmax()].round(4).to_string(index=False))
print(G.query('ring==4').round(4).to_string(index=False))

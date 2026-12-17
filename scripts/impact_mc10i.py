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
E=np.load(g/'impact_mc10d_v1/change.npy')[252:1333,268:1349]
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
 return np.where(good&~seam,cv.GaussianBlur(z,(0,0),1),np.nan),right>.12
A,ca=west('M1542395927')
M,cm=west('M1529539464')
common=np.isfinite(E+M+A)
area=(R>=4)&(R<9)

import rasterio as rio
from scipy.ndimage import gaussian_filter,map_coordinates
out=g/'impact_mc10i_v1'
out.mkdir(exist_ok=True)
old=E
E=np.load(g/'impact_mc10d_v1/change.npy')[268:1349,268:1349]
days=['Dec 2025','Mar 2026','Aug 2026']
audit=[]
for row,dec in [(792,old),(808,E)]:
 common=np.isfinite(dec+M+A)
 bg=common&(R>=9)&(R<11)
 maps=[]
 for day,z,ch in zip(days,[dec,M,A],[None,cm,ca]):
  v=z-np.median(z[bg]);maps.append(v)
  for mode in (['shared','separate'] if ch is not None else ['shared']):
   w=v if mode=='shared' else z-np.where(ch,np.median(z[bg&ch]),np.median(z[bg&~ch]))
   e,s=[np.mean(abs(w[common&area&(az>=k)&(az<k+30)])) for k in [60,210]]
   audit.append([row,day,mode,e,s,e/s,common[area].mean()])
audit=pd.DataFrame(audit,columns='row date background east sw ratio coverage'.split())
audit.to_csv(out/'center.csv',index=False)
print(audit.round(4).to_string(index=False))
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
cells=[];results=[]
for sig in [0,1,2]:
 gy,gx=np.gradient(gaussian_filter(Z,sig),step,dx)
 def sample(v):return map_coordinates(v,[r-.5+(Y+40)/step,c-.5+(X+40)/dx],order=1)
 east,north=sample(-gx),sample(gy)
 radial=(east*X-north*Y)/np.maximum(222*R,1)
 slopes=np.hypot(east,north)
 data=[]
 for ring in range(4,9):
  for j in range(12):
   mask=(R>=ring)&(R<ring+1)&(az>=j*30)&(az<(j+1)*30)
   ok=mask&common
   assert ok.sum()>.6*mask.sum()
   vals=[ring,j*30+15,ok.sum()/mask.sum()]+[v[ok].mean() for v in [east,north,slopes,radial]]+[abs(v[ok]).mean() for v in maps]
   cells.append([sig]+vals);data.append(vals)
 a=np.array(data)
 for k,day in enumerate(days):
  y=a[:,7+k]
  weights=y.reshape(5,12).mean(0)
  vec=np.average(np.exp(1j*np.deg2rad(a[:12,1])),weights=weights)
  direction=np.angle(vec,deg=True)%360
  dn=gap(a[:,1],down)<60;up=gap(a[:,1],down)>120
  def ratio(v):return v[dn].mean()/v[up].mean()
  outer=a[:,0]>=7;inner=a[:,0]<6
  rel=ratio(y*outer)/ratio(y*inner)
  base=np.eye(5)[a[:,0].astype(int)-4]
  terrain=np.c_[base,a[:,3:6]]
  errors=[]
  for design in [base,terrain,np.c_[terrain,a[:,6]]]:
   pred=np.zeros_like(y)
   for angle in a[:12,1]:
    train=gap(a[:,1],angle)>30;test=a[:,1]==angle
    pred[test]=design[test]@np.linalg.lstsq(design[train],y[train],rcond=None)[0]
   errors.append(abs(y-pred).mean())
  # Standardize slope components and magnitude to their within-ring means
  correction=terrain[:,5:]@np.linalg.lstsq(terrain,y,rcond=None)[0][5:]
  adjusted=y-correction+np.repeat(correction.reshape(5,12).mean(1),12)
  def diff(v):return v[a[:,1]==75].mean()-v[a[:,1]==225].mean()
  results.append([sig,day,down,direction,abs(vec),gap(down,direction),ratio(y),rel,*errors,diff(y),diff(adjusted)])
pd.DataFrame(cells,columns='sigma ring angle coverage east north gradient outward dec mar aug'.split()).to_csv(out/'cells.csv',index=False)
df=pd.DataFrame(results,columns='sigma date down direction concentration gap down_up retention mae_ring mae_slope mae_radial raw_diff adj_diff'.split())
df.to_csv(out/'terrain.csv',index=False)
print(df.round(5).to_string(index=False))

# Plane facets at native resolution, one set of nominal angles per acquisition.
meta=json.loads((g/'impact_mc10b_v1/candidates.json').read_text())
def sun(prefix):
 rec=[q for q in meta if q['id'].startswith(prefix)]
 assert rec,prefix
 inc,ang=np.median([[q['inc'],q['az']] for q in rec],axis=0)
 print(prefix,inc,ang)
 return np.deg2rad([inc,ang])
pairs=[('M1243223980','M1521345601'),('M1113730318','M1529539464'),('M1113730318','M1542395927')]
light=[]
for k,(preid,postid) in enumerate(pairs):
 p0,p1=sun(preid),sun(postid)
 for sig in [0,1,2]:
  gy,gx=np.gradient(gaussian_filter(Z,sig),step,dx)
  u,v=sample(-gx),sample(gy)
  def illum(inc,ang):return 1+np.tan(inc)*(u*np.sin(ang)+v*np.cos(ang))
  i0,i1=illum(*p0),illum(*p1)
  keep=common&(i0>.1)&(i1>.1)
  corrected=maps[k]-np.log(np.maximum(.1,i1)/np.maximum(.1,i0))
  corrected-=np.median(corrected[bg&keep])
  w=abs(corrected)
  vals=[w[area&keep&(az>=j)&(az<j+30)].mean() for j in [60,210]]
  light.append([days[k],sig,keep[area].mean(),*vals,vals[0]/vals[1]])
l=pd.DataFrame(light,columns='date sigma coverage east southwest ratio'.split())
l.to_csv(out/'lighting.csv',index=False)
print(l.round(4))
assert np.allclose(audit.ratio[:5],[2.6784,1.3098,1.2963,1.5839,.8522],atol=.0002)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8799aa','text.color':'#142e46','pdf.fonttype':42})
fig,ax=plt.subplots(2,2,figsize=(10,6.1),layout='constrained')
colors=['#007870','#b54919','#534b97']
aa,b,c0,e=ax.ravel()
im=aa.pcolormesh(xx/1000,yy/1000,Z,cmap='cividis',shading='nearest',vmin=np.min(Z[m])-40,vmax=np.max(Z[m])+40)
fig.colorbar(im,ax=aa,label='Elevation (m)',pad=.02)
for rad in [.888,1.998]:aa.add_patch(plt.Circle((0,0),rad,fill=False,ec='white',ls='--',lw=1))
aa.set(xlim=(-2.45,2.45),ylim=(-2.3,2.3),aspect='equal',xlabel='East (km)',ylabel='North (km)')
aa.annotate('',xy=(1.85*np.sin(np.deg2rad(down)),1.85*np.cos(np.deg2rad(down))),xytext=(0,0),arrowprops=dict(arrowstyle='->',lw=2.5,color='#ff9d48'))
aa.text(-2.3,-2.1,'Downslope 112.7°',color='white',bbox=dict(facecolor='#142e46',alpha=.78,pad=2,edgecolor='none'))
b.axvline(down,ls='--',color='#777777')
for k,day in enumerate(days):
 sub=df[df.date==day].iloc[0]
 b.plot(a[:12,1],a[:,7+k].reshape(5,12).mean(0)*1000,'o-',ms=4,color=colors[k],label=day)
 c0.bar(k-.17,sub.down_up,.32,color=colors[k])
 c0.bar(k+.17,sub.retention,.32,color=colors[k],alpha=.52)
 for x,y in [(k-.17,sub.down_up),(k+.17,sub.retention)]:c0.text(x,y+.04,f'{y:.2f}',ha='center')
 e.plot([0,1,2],1000*np.array([sub.mae_ring,sub.mae_slope,sub.mae_radial]),'o-',color=colors[k],label=day)
b.legend(frameon=False,ncol=3,fontsize=8,loc='upper center')
b.set(xlim=(0,360),xticks=np.arange(0,361,60),xlabel='Azimuth clockwise from north (°)',ylabel='Mean magnitude (× 1000)',ylim=(0,b.get_ylim()[1]*1.22))
c0.axhline(1,ls='--',lw=1,color='#777')
c0.set(xticks=range(3),xticklabels=days,ylim=(0,1.87),ylabel='Downslope / upslope')
c0.set_xlabel('Solid: magnitude     Pale: outer / inner retention')
e.set(xticks=range(3),xticklabels=['Radius','+ Slope & aspect','+ Radial slope'],ylabel='Held-out MAE (× 1000)')
e.legend(frameon=False,ncol=3,fontsize=8,loc='upper center')
e.set_ylim(7,16)
for axis,tit in zip(ax.ravel(),['A   Pre-impact topography','B   Change by sector, 4–9 D','C   Directional contrast','D   Prediction in withheld sectors']):
 axis.set_title(tit,loc='left',weight='bold',fontsize=11)
 if axis!=aa:axis.set_axisbelow(True);axis.grid(axis='y',alpha=.22)
for ext in ['png','pdf']:fig.savefig(out/('terrain.'+ext),dpi=300)
pic=Image.open(out/'terrain.png');pic.thumbnail((980,610));pic.save(out/'preview.png')

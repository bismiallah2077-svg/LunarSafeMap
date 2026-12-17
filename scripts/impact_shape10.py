"""Spatial heterogeneity of catalogued sites. Run from repository root."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
g=Path('outputs/geometry')
s=g/'impact_strengthen_v1'
o=g/'impact_shape10_v1'
o.mkdir(exist_ok=True)
geom=pd.read_csv(g/'impact_08_v1/geometry.csv').set_index('record')
ev=pd.read_csv(s/'events.csv').set_index('record')
base=pd.read_csv(s/'wide_placebo_summary.csv').set_index('record')
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
R=np.hypot(X,Y)
rows=[];cuts=[];maps={};rings=[]
def gap(a):return (a+180)%360-180
for i,h in geom.iterrows():
 for mode,folder in [('main',s),('refit',g/('impact_extra_center_v1' if ev.loc[i,'test'] else 'impact_recenter_v1'))]:
  z=np.load(folder/f'surface{i}.npz')
  bg=z['mask']&(R>=1100)&(R<1450)
  w=z['v'].astype(float)-np.median(z['v'][bg])
  mask=(R>=4*h.D)&(R<13*h.D)
  assert z['mask'][mask].all()
  theta=np.degrees(np.arctan2(X[mask],-Y[mask]))%360
  bins=(R[mask]/h.D).astype(int)-4
  v=w[mask];u=abs(v)
  def profile(values,keep=None):
   if keep is None:keep=np.ones(len(v),bool)
   n=np.bincount(bins[keep],minlength=9)
   assert n.min()>0
   return np.bincount(bins[keep],values[keep],minlength=9)/n
  def C(a):return a[:3].mean()-a[-3:].mean()
  def slope(a):return np.polyfit(np.log(np.arange(4.5,13)),np.log(a),1)[0]
  a=profile(u);b=profile(v.clip(min=0));d=profile((-v).clip(min=0))
  assert np.allclose(b+d,a)
  if mode=='main':
   assert np.isclose(C(a),base.loc[i,'delta'],atol=1e-7)
   assert np.isclose(slope(a),base.loc[i,'beta'],atol=1e-5)
  for k in range(9):rings.append([i,mode,k+4.5,b[k],d[k],a[k]])
  vec=np.sum(u*np.exp(1j*np.radians(theta)))/sum(u)
  if mode=='main':assert np.isclose(abs(vec),h.concentration,atol=1e-5)
  vals=[]
  for width in [60,90,120]:
   for az in [*range(0,360,15),'sun','anti']:
    center=(h.sun if az=='sun' else h.sun+180 if az=='anti' else az)%360
    keep=(theta-center+width/2)%360>=width
    p=profile(u,keep)
    cuts.append([i,mode,width,az,center,slope(p),C(p)])
    if width==90 and type(az)==int:vals.append(slope(p))
  rows.append([i,mode,h.D,ev.loc[i,'p90' if mode=='main' else 'recenter_p90'],h.sun,abs(vec),np.angle(vec,deg=True)%360,b.mean()/a.mean(),C(b),C(d),C(a),slope(a),min(vals),max(vals),sum(np.array(vals)>0)])
  if i==68:
   maps[mode]=np.where(mask,w,np.nan)[258:343,258:343]
t=pd.DataFrame(rows,columns='id mode D p90 sun concentration azimuth bright_share Cbright Cdark C slope min90 max90 positive90'.split())
q=pd.DataFrame(cuts,columns='id mode width direction azimuth slope C'.split())
p=pd.DataFrame(rings,columns='id mode distance bright dark absolute'.split())
assert len(t)==28 and len(q)==2184
for name,f in [('sites',t),('sectors',q),('rings',p)]:f.to_csv(o/(name+'.csv'),index=False)
main=t[t['mode']=='main'].sort_values('bright_share')
print(main[['id','bright_share','concentration','Cbright','Cdark','slope','min90','max90']].round(4).to_string(index=False))
print(t[t.id==68].round(4).to_string(index=False))
for (m,width),h in q[q.id==68].groupby(['mode','width']):
 f=h.iloc[:24]
 print(m,width,'min/az/max/positive/sun/anti',np.round([f.slope.min(),f.loc[f.slope.idxmin(),'azimuth'],f.slope.max(),(f.slope>0).sum(),*h.slope.tail(2)],4))
for m,h in t.groupby('mode'):
 for col in ['concentration','bright_share','p90','D']:
  print(m,col,round(spearmanr(h[col],h.slope).statistic,3),round(spearmanr(h[h.id!=68][col],h[h.id!=68].slope).statistic,3))
print(p.query("id==68 and mode=='main'").round(5).to_string(index=False))
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Wedge
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlesize':10,'pdf.fonttype':42,'axes.labelcolor':'#223343','text.color':'#182c3d'})
red='#be4929';blue='#25669a';dark='#122e40';green='#008577'
fig=plt.figure(figsize=(10.6,6.45))
gs=fig.add_gridspec(2,3,left=.053,right=.982,bottom=.084,top=.947,width_ratios=[1,1,1.46],wspace=.25,hspace=.345)
for j,i in enumerate([19,68]):
 h=main[main.id==i].iloc[0]
 ax=fig.add_subplot(gs[0,j])
 z=np.load(s/f'surface{i}.npz')
 w=z['v']-np.median(z['v'][z['mask']&(R>=1100)&(R<1450)])
 u=np.where((R>=4*h.D)&(R<13*h.D),w,np.nan)
 im=ax.imshow(u,cmap='RdBu_r',vmin=-.05,vmax=.05,extent=np.array([-1502.5,1502.5,-1502.5,1502.5])/h.D,interpolation='nearest')
 ax.set(xlim=(-13.6,13.6),ylim=(-13.6,13.6),xticks=[],yticks=[])
 ax.set_title(f"{'AB'[j]}   Record {i}   |   {h.D:g} m",loc='left')
 for sp in ax.spines.values():sp.set_visible(False)
 def xy(ang,rad):return rad*np.sin(np.deg2rad(ang)),rad*np.cos(np.deg2rad(ang))
 for radius in [7,10]:ax.add_patch(plt.Circle((0,0),radius,fill=False,ls=':',color='#374852',lw=.8))
 ax.annotate('',xy(h.sun,3.8),(0,0),arrowprops=dict(arrowstyle='->',color=dark,lw=1.6))
 ax.text(0,1,'Sun',ha='center',fontsize=8)
 ax.text(-13,12,'N ↑',fontsize=8)
 ax.plot([8,13],[-12.5]*2,color=dark,lw=2);ax.text(10.5,-11.6,'5D',ha='center',fontsize=8)
 if i==68:
  for az in [165,285]:ax.plot(*zip(xy(az,4),xy(az,13)),color=dark,lw=1.3,ls='--')
 ax=fig.add_subplot(gs[1,j])
 a=p[(p.id==i)&(p['mode']=='main')]
 for col,name in [(red,'bright'),(blue,'dark'),(dark,'absolute')]:
  ax.plot(a.distance,a[name]*1000,'o-',lw=1.6,ms=3,color=col,label=name.title())
 ax.set(xticks=[4.5,6.5,8.5,10.5,12.5],xlabel='Distance (D)',ylabel='Change (×10⁻³)')
 ax.set_ylim(bottom=0)
 ax.set_title(f"{'DE'[j]}   Record {i}   |   slope {h.slope:+.2f}",loc='left')
 ax.grid(axis='y',alpha=.2)
 if i==19:ax.legend(frameon=False,fontsize=8)
bar=fig.colorbar(im,cax=fig.add_axes([.114,.525,.365,.012]),orientation='horizontal',extend='both',ticks=[-.05,-.025,0,.025,.05])
bar.ax.tick_params(labelsize=7,pad=1)
ax=fig.add_subplot(gs[0,2])
ax.set_title('C   Radial slope after removing 90°',loc='left')
for j,h in enumerate(main.sort_values('slope').itertuples()):
 c=red if h.id==68 else blue if h.id==19 else '#79919d'
 ax.plot([h.min90,h.max90],[j,j],lw=2,color=c)
 ax.scatter(h.slope,j,color=c,s=21,zorder=3)
 ax.text(1.1,j,f'{100*h.bright_share:.1f}%',va='center',fontsize=7.6,color=dark)
ax.set(yticks=range(14),yticklabels=main.sort_values('slope').id,xlim=(-2.15,1.7),ylim=(-.6,14.6),xticks=[-2,-1.5,-1,-.5,0,.5,1])
ax.axvline(0,color=dark,ls=':',lw=.9);ax.text(1.02,14,'Bright',fontsize=8,weight='bold')
ax=fig.add_subplot(gs[1,2])
for width,c in [(60,blue),(90,green),(120,red)]:
 a=q[(q.id==68)&(q['mode']=='main')&(q.width==width)].iloc[:24]
 ax.plot(a.azimuth,a.slope,'o-',color=c,lw=1.6,ms=2.7,label=f'{width}°')
ax.axhline(0,color=dark,lw=.8);ax.axvline(190.13,color='#59656f',ls=':',lw=1)
ax.axhline(.5906,color='#59656f',ls='--',lw=.9)
ax.set(xlabel='Center of omitted sector (° clockwise from north)',ylabel='Remaining slope',xticks=np.arange(0,346,45),xlim=(-4,350),ylim=(-.11,1.21))
ax.set_title('F   Record 68   |   Sector width',loc='left')
ax.legend(frameon=False,ncol=3,fontsize=8,loc='upper left')
for ext in ['png','pdf']:fig.savefig(o/('shape.'+ext),dpi=350)
from PIL import Image
im=Image.open(o/'shape.png');im.thumbnail((960,640));im.save(o/'preview.png')
print(t[t.id==19].round(5).to_string(index=False))
print(t.groupby('mode').apply(lambda a:sum((a.min90>0)|(a.max90<0))))

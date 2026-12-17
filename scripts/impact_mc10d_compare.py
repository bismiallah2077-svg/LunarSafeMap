from pathlib import Path
import numpy as np,cv2 as cv,pandas as pd,rasterio as rio
from scipy.ndimage import gaussian_filter as gf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
g=Path('outputs/geometry')
b=g/'impact_mc10d_v1'
ids=[i+j+'E' for i in ['M1243223980','M1521345601'] for j in 'RL']
cv.setNumThreads(2)
def read(i,step):
 f=(g/'impact_mc10c_v1'/(i+'_core.tif')) if step==1 else b/(i+'_wide.tif')
 with rio.open(f) as ds:
  v=ds.read(1,masked=True).filled(0)
  assert v.shape==(3001,3001) if step==1 else v.shape==(2801,2801)
  return np.where((v>0)&(v<2),v,0).astype('f')
def pair(step):
 A,C,E,H=[read(i,step) for i in ids]
 return np.where(A>0,A,C),np.where(H>0,H,E),np.uint8(A>0)+2*np.uint8(H>0)
V=np.load(b/'change.npy')
y,x=np.mgrid[-4000:4001:5,-4000:4001:5]
r=np.hypot(x-40,y-40)/222
a=np.degrees(np.arctan2(x-40,40-y))%360
zone=(r>=4)&(r<9)&np.isfinite(V)
valid=(r>=4)&(r<13)&np.isfinite(V)
bg=(r>=14)&(r<17)&np.isfinite(V)
p99=np.percentile(abs(V[bg]),99)
print('areas',valid.sum()*25,bg.sum()*25,p99)
sec=[]
for k in range(12):
 m=zone&(a//30==k)
 sec.append([k*30+15,m.sum()*25,abs(V[m]).mean(),V[m].clip(min=0).mean(),(-V[m]).clip(min=0).mean()])
S=pd.DataFrame(sec,columns=['az','area','absolute','bright','dark'])
print(S.round(4).to_string(index=False))
S.to_csv(b/'sectors.csv',index=False)
def bins(r,a,v):
 out=[]
 for k in range(4,9):
  keep=(r>=k)&(r<k+1)&np.isfinite(v)
  assert keep.any()
  out.append(np.mean(abs(v[keep])))
 return np.array(out)
def fit(r,a,v):
 p=bins(r,a,v)
 slopes=[]
 for az in range(0,360,15):
  z=bins(r,a,np.where(abs((a-az+180)%360-180)<45,np.nan,v))
  slopes.append(np.polyfit(np.log(np.arange(4.5,9)),np.log(z),1)[0])
 return [np.polyfit(np.log(np.arange(4.5,9)),np.log(p),1)[0],min(slopes),max(slopes),*p]
short=fit(r[zone],a[zone],V[zone])
other=[]
s=g/'impact_strengthen_v1'
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
rr=np.hypot(X,Y);ang=np.degrees(np.arctan2(X,-Y))%360
for h in pd.read_csv(g/'impact_08_v1/geometry.csv').itertuples():
 z=np.load(s/f'surface{h.record}.npz')
 u=z['v']-np.median(z['v'][z['mask']&(rr>=1100)&(rr<1450)])
 m=(rr>=4*h.D)&(rr<9*h.D)
 other.append([h.record,h.D,*fit(rr[m]/h.D,ang[m],u[m])])
df=pd.DataFrame(other+[['McG',222,*short]],columns=['id','D','slope','low','high','r4','r5','r6','r7','r8'])
df.to_csv(b/'compare.csv',index=False)
print(df[['id','slope','low','high']].round(3).to_string(index=False))
t=pd.read_csv(b/'profiles.csv').query("setting=='fine_5_14'")
u=pd.read_csv(b/'summary.csv').query("setting=='fine_5_14'")
print(u.to_string(index=False))
teal='#006c70';rust='#b54e23';ink='#182e43'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':10,'axes.titleweight':'bold','text.color':ink,'axes.labelcolor':ink,'pdf.fonttype':42})
fig,axes=plt.subplots(2,3,figsize=(11.2,6.65),layout='constrained')
def title(ax,t):ax.set_title(t,loc='left')
ax=axes[0,0]
ax.set_facecolor('#d0d5db')
im=ax.imshow(V[160:1457:2,168:1465:2],extent=[-3.24,3.24,-3.24,3.24],vmin=-.12,vmax=.12,cmap='RdBu_r',interpolation='nearest')
for k in [4,9,13]:ax.add_patch(plt.Circle((0,0),k*.222,color=ink,lw=.6,fill=False))
ax.set(xlabel='East (km)',ylabel='North (km)')
title(ax,'A   Centered log ratio')
fig.colorbar(im,ax=ax,fraction=.042,extend='both')
ax=axes[0,1]
for i,(name,label) in enumerate([('available','All valid pixels'),('shared','Shared directions')]):
 z=t[t.support==name]
 ax.plot(z.k+.5,z.absolute*1000,'o-',color=[teal,rust][i],label=label,ms=4)
ax.set(xticks=range(5,14,2),xlabel='Distance (D)',ylabel='Mean absolute change (×10⁻³)')
ax.legend(frameon=False);title(ax,'B   Radial change')
ax=axes[0,2]
cov=np.empty((9,36))
for j in range(9):
 m=(r>=4+j)&(r<5+j)
 k=(a[m]//10).astype(int)
 cov[j]=np.bincount(k,weights=np.isfinite(V[m]))/np.bincount(k)
ax.imshow(cov,cmap='Blues',vmin=0,vmax=1,aspect='auto',extent=[0,360,13,4],interpolation='nearest')
ax.set(xticks=[0,90,180,270,360],xlabel='Azimuth (° clockwise from north)',ylabel='Distance (D)')
title(ax,'C   Coverage   |   dark = complete')
ax=axes[1,0]
ax.bar(S.az,S.bright*1000,width=26,color=rust,label='Bright')
ax.bar(S.az,S.dark*1000,bottom=S.bright*1000,width=26,color='#396793',label='Dark')
ax.set(xticks=[0,90,180,270,360],xlim=(0,360),xlabel='Azimuth (° clockwise from north)',ylabel='Mean contribution (×10⁻³)')
ax.legend(frameon=False);title(ax,'D   Directional structure   |   4–9D')
ax=axes[1,1]
for j,h in enumerate(df.sort_values('slope').itertuples()):
 c=rust if h.id=='McG' else teal
 ax.plot([h.low,h.high],[j,j],color=c,lw=1.6);ax.scatter(h.slope,j,s=16,color=c)
ax.set(yticks=range(15),yticklabels=df.sort_values('slope').id,xlabel='Log slope   |   90° sector omitted')
ax.axvline(0,lw=.8,color=ink,ls=':')
title(ax,'E   Matched interval   |   4–9D')
ax=axes[1,2]
for n,label,col in [('ties1','Core, 1 m',teal),('dense3','Wide, 3 m',rust)]:
 h=pd.read_csv(b/(n+'.csv')).query('not train and cc>=.45')
 x1=np.sort(h.local)
 ax.step(x1,100*np.arange(1,len(x1)+1)/len(x1),color=col,label=label)
ax.set(xlim=(0,2.5),ylim=(0,103),xlabel='Local residual (m)',ylabel='Held-out matches (%)')
ax.axhline(90,color=ink,ls=':');ax.axvline(1,color=ink,ls=':')
ax.legend(frameon=False,loc='lower right');title(ax,'F   Registration check')
for ext in ['png','pdf']:fig.savefig(b/('results.'+ext),dpi=330)
from PIL import Image
im=Image.open(b/'results.png');im.thumbnail((1020,680));im.save(b/'preview.png')

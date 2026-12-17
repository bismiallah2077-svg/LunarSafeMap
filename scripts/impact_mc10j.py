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
 return v,np.where(good&~seam,cv.GaussianBlur(z,(0,0),1),np.nan),right>.12
ha,A,ca=west('M1542395927')
hm,M,cm=west('M1529539464')
common=np.isfinite(E+M+A)
area=(R>=4)&(R<9)

import rasterio as rio
from scipy.ndimage import gaussian_filter,map_coordinates
out=g/'impact_mc10j_v1'
out.mkdir(exist_ok=True)
old=E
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
meta=json.loads((g/'impact_mc10b_v1/candidates.json').read_text())
def sun(prefix):
 rec=[q for q in meta if q['id'].startswith(prefix)]
 assert rec,prefix
 inc,ang=np.median([[q['inc'],q['az']] for q in rec],axis=0)
 print(prefix,inc,ang)
 return np.deg2rad([inc,ang])
pairs=[('M1243223980','M1521345601'),('M1113730318','M1529539464'),('M1113730318','M1542395927')]

# Positive offsets sample the post image east or south of its nominal position.
p=np.load(g/'impact_mc10d_v1/fine3.npz')
def decgrid(key):
 return cv.remap(cv.GaussianBlur(p[key],(0,0),.5), (X+40)/3+1400,(Y+40)/3+1400,cv.INTER_LINEAR)
he=decgrid('h');pe=decgrid('a')
common=np.isfinite(E+M+A)
shifts=[(0,0),(5,0),(-5,0),(0,5),(0,-5)]
def delta(img,x,y):
 vl=np.log(np.maximum(img,.00001))
 return cv.GaussianBlur(np.roll(vl,(-y//5,-x//5),(0,1))-vl,(0,0),1)
safe=cv.erode(common.astype('uint8'),np.ones((5,5),'uint8'))>0
for v in [pe,he,pre,hm,ha]:
 safe&=cv.erode((v>.0001).astype('uint8'),np.ones((11,11),'uint8'))>0
print('support',safe[area].mean(),down,flush=True)
angles=np.arange(15,360,30)
dn=gap(angles,down)<60;up=gap(angles,down)>120
x=np.log(np.arange(4.5,9,.99999999)[:5]);x-=x.mean()
def samples(mask):
 sel=mask&area
 code=(np.floor(R[sel]).astype(int)-4)*12+np.floor(az[sel]/30).astype(int)
 n=np.bincount(code,minlength=60)
 assert n.min()>100
 def extract(w):
  return (np.bincount(code,weights=abs(w[sel]),minlength=60)/n).reshape(5,12)
 return extract
def metrics(a):
 v=np.c_[a[:,dn].mean(1),a[:,up].mean(1)]
 assert v.min()>0
 y=np.log(v);b=np.polyfit(x,y,1)
 t=y[:,0]-y[:,1]
 cv0=[];cv1=[]
 for j in range(5):
  ok=np.arange(5)!=j
  cv0.append(abs(t[j]-t[ok].mean()))
  cv1.append(abs(t[j]-np.polyval(np.polyfit(x[ok],t[ok],1),x[j])))
 return [np.exp(t.mean()),-b[0,0],-b[0,1],b[0,0]-b[0,1],
 (v[-2:,0].mean()/v[:2,0].mean())/(v[-2:,1].mean()/v[:2,1].mean()),np.mean(cv0),np.mean(cv1),a.mean()]
fields='level beta_down beta_up advantage retention cv_flat cv_slope magnitude'.split()
extract=samples(safe)
baseline=[];rows=[];profiles=[];null=[]
for k,(day,z,post,prior,ch) in enumerate(zip(days,[E,M,A],[he,hm,ha],[pe,pre,pre],[None,cm,ca])):
 bg=common&(R>=9)&(R<11)
 base=samples(common)(z-np.median(z[bg]))
 baseline.append([day]+metrics(base))
 for j,v in enumerate(base):profiles.append([day,j+4.5,v[dn].mean(),v[up].mean()])
 inc0,inc1=map(sun,pairs[k])
 lamps=[np.zeros_like(X)]
 for sig in [0,1]:
  gy,gx=np.gradient(gaussian_filter(Z,sig),step,dx)
  u,v=[map_coordinates(t,[r-.5+(Y+40)/step,c-.5+(X+40)/dx],order=1) for t in [-gx,gy]]
  def light(inc,ang):return 1+np.tan(inc)*(u*np.sin(ang)+v*np.cos(ang))
  l0,l1=light(*inc0),light(*inc1)
  assert min(l0[safe].min(),l1[safe].min())>.1
  lamps.append(np.log(np.maximum(l1,.1)/np.maximum(l0,.1)))
 for j,(sx,sy) in enumerate(shifts):
  pred=z+delta(post,sx,sy)
  q=delta(prior,sx,sy)
  null.append([day,sx,sy,extract(q-np.median(q[safe&bg])).mean()])
  for il,lamp in enumerate(lamps):
   w=pred-lamp
   for lo,hi in [(9,11),(9,10),(10,11)]:
    ref=safe&(R>=lo)&(R<hi)
    for mode in (['shared','separate'] if k else ['shared']):
     zero=np.median(w[ref]) if mode=='shared' else np.where(ch,np.median(w[ref&ch]),np.median(w[ref&~ch]))
     vals=extract(w-zero)
     rows.append([day,j,sx,sy,il,f'{lo}-{hi}',mode]+metrics(vals))
z= A-M
baseline.append(['Aug vs Mar']+metrics(samples(common)(z-np.median(z[bg]))))
B=pd.DataFrame(baseline,columns=['date']+fields)
T=pd.DataFrame(rows,columns='date shift dx dy light ring mode'.split()+fields)
P=pd.DataFrame(profiles,columns='date radius down up'.split())
N=pd.DataFrame(null,columns='date dx dy magnitude'.split())
assert np.allclose(B.retention[:3],[1.31908,1.23779,1.03755],atol=.0001)
assert len(T)==225 and np.isfinite(T[fields]).all().all()
V=[]
for day,q in T.groupby('date',sort=False):
 for key in ['level','advantage','retention']:
  v=q[key];var=v.var(ddof=0)
  shares=[q.groupby(f)[key].transform('mean').var(ddof=0)/var for f in ['shift','light','ring','mode']]
  V.append([day,key,v.min(),v.max(),(v>(0 if key=='advantage' else 1)).sum(),len(v),*shares,1-sum(shares)])
V=pd.DataFrame(V,columns='date metric low high positive n shift light ring mode interaction'.split())
assert V.interaction.min()>-1e-8
for t,n in [(V,'effects'),(T,'grid'),(B,'model'),(P,'profiles'),(N,'self')]:t.to_csv(out/(n+'.csv'),index=False)
print(B.round(4).to_string(index=False));print(V.round(3).to_string(index=False));print(N.groupby('date').magnitude.max())

print('ref',T.query("shift==0 and light==0 and ring=='9-11' and mode=='shared'")[['date','level','advantage','retention']])
print(P.round(4))
print(T.query("shift==0 and light==0 and ring=='9-11' and mode=='separate'")[['date','level','advantage','retention']])
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9baab9','text.color':'#17344c','pdf.fonttype':42})
fig,axes=plt.subplots(2,3,figsize=(11.2,5.7),layout='constrained',height_ratios=[1,1.05])
colors=['#007c79','#b54a17']
for k,day in enumerate(days):
 ax=axes[0,k]
 part=P[P.date==day]
 for ii,key in enumerate(['down','up']):
  y=part[key].to_numpy()
  ax.plot(part.radius,y*1000,'o-',lw=1.65,ms=5,color=colors[ii],label=['Downslope','Upslope'][ii])
  ax.plot(part.radius,np.exp(np.polyval(np.polyfit(x,np.log(y),1),x))*1000,'--',color=colors[ii],lw=1)
 ax.set(ylim=(0,72),xticks=part.radius,xlabel='Radius (D)')
 ax.set_title('ABC'[k]+'   '+day,loc='left',weight='bold')
 if k==0:ax.set_ylabel('Mean magnitude (× 1000)');ax.legend(frameon=False,ncol=2,fontsize=8,loc='lower center')
 ax.grid(axis='y',alpha=.2)
for j,field in enumerate(['level','advantage']):
 ax=axes[1,j]
 ax.axvline(1-j,color='#667688',lw=1,ls='--')
 for k,day in enumerate(days):
  vals=np.sort(T[T.date==day][field])
  ax.scatter(vals,k+np.linspace(-.18,.18,len(vals)),s=8,color='#4588ac',alpha=.55,edgecolors='none')
  ax.scatter(B[field][k],k,marker='D',s=45,color='#b03518',edgecolor='white',lw=.7,zorder=5)
 ax.set(yticks=range(3),yticklabels=days,ylim=(2.55,-.55),xlabel=['Downslope / upslope at 6.34 D','Uphill exponent minus downhill exponent'][j])
 ax.set_title(['D   Strength ratio','E   Decay difference'][j],loc='left',weight='bold')
 ax.grid(axis='x',alpha=.2)
ax=axes[1,2]
h=V[V.metric=='advantage']
left=np.zeros(3)
for col,key,label in zip(['#305682','#dd8840','#419784','#8b649e','#9ca9b3'],['shift','light','ring','mode','interaction'],['Shift','Lighting','Ring','Camera baseline','Interactions']):
 w=h[key].values*100
 ax.barh(range(3),w,left=left,color=col,label=label,height=.6)
 for k in range(3):
  if w[k]>=17:ax.text(left[k]+w[k]/2,k,str(round(w[k])),color='white',ha='center',va='center',weight='bold')
 left+=w
ax.set(yticks=range(3),yticklabels=days,xlim=(0,100),ylim=(3.52,-.55),xlabel='Share of scenario variance (%)')
ax.legend(loc='lower left',frameon=False,fontsize=7.5,ncol=2,columnspacing=.8,handlelength=1)
ax.set_title('F   Sensitivity of decay difference',loc='left',weight='bold',fontsize=10.5)
for ext in ['png','pdf']:fig.savefig(out/('sensitivity.'+ext),dpi=315)
pic=Image.open(out/'sensitivity.png');pic.thumbnail((1070,620));pic.save(out/'preview.png')

checks=[]
for day,part in P.groupby('date',sort=False):
 for j in range(5):
  keep=part.radius!=4.5+j
  sub=part[keep]
  checks.append([day,4.5+j,np.polyfit(np.log(sub.radius),np.log(sub.down/sub.up),1)[0]])
K=pd.DataFrame(checks,columns=['date','omitted_D','advantage'])
K.to_csv(out/'omit.csv',index=False)
print(K.pivot(index='date',columns='omitted_D',values='advantage').round(4))

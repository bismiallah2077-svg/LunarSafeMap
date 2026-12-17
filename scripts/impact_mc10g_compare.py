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
B=[E,M,A];labels=['Dec 2025','Mar 2026','Aug 2026']
colors=['#006c71','#ba512c','#49568b']
rows=[];profiles=[]
def angle(x):return (az>=x)&(az<x+30)
for lo,hi in [(9,11),(9,10),(10,12)]:
 for j,z in enumerate(B):
  for kind in (['global'] if j==0 else ['camera','global']):
   bg=common&(R>=lo)&(R<hi)
   v=z.copy()
   if kind=='global':v-=np.median(z[bg])
   else:
    chip=[None,cm,ca][j]
    for k in [True,False]:v[chip==k]-=np.median(z[bg&(chip==k)])
   if lo==9 and hi==11 and (kind=='global'):
    if j==0:maps=[]
    maps.append(v)
   for dx,dy in [(0,0),(10,0),(-10,0),(0,10),(0,-10)]:
    t=np.roll(v,(dy//5,dx//5),axis=(0,1))
    mask=common&area&np.isfinite(t)
    vals=[]
    for start in range(0,360,30):
     sel=mask&angle(start)
     vals.append(np.mean(abs(t[sel])))
     if not (dx or dy):profiles.append([labels[j],lo,hi,kind,start,sel.sum()/(area&angle(start)).sum(),vals[-1],np.mean(t[sel])])
    rows.append([labels[j],lo,hi,kind,dx,dy,vals[2],vals[7],vals[2]/vals[7],np.argmax(vals)*30])
q=pd.DataFrame(rows,columns='date lo hi correction dx dy east sw ratio peak'.split())
p=pd.DataFrame(profiles,columns='date lo hi correction start coverage amplitude signed'.split())
q.to_csv(o/'ratios.csv',index=False);p.to_csv(o/'sectors.csv',index=False)
print(q.query('dx==0 and dy==0 and correction=="global"').round(4).to_string(index=False))
print(p.groupby('start').coverage.min().round(2).to_dict())
print(q.groupby(['date','correction']).ratio.agg(['min','max']))
print('common',(common&area).sum()/area.sum())
print(p.query("lo==9 and hi==11 and start in [60,210] and correction=='global'").round(4).to_string(index=False))
fig,ax=plt.subplots(2,3,figsize=(10.7,6.15),gridspec_kw={'height_ratios':[1,.81]},layout='constrained')
for j,v in enumerate(maps):
 a=ax[0,j];a.set_facecolor('#d9dfe3')
 im=a.imshow(np.where(area&common,v,np.nan),extent=[-2.7,2.7,-2.7,2.7],cmap='RdBu_r',vmin=-.12,vmax=.12)
 a.set(xlim=(-2.05,2.05),ylim=(-2.05,2.05),xticks=[-2,-1,0,1,2],yticks=[-2,-1,0,1,2])
 a.set_title('ABC'[j]+'   '+labels[j]+'  |  '+['East','West','West'][j]+' light',loc='left',weight='bold',fontsize=10)
 a.annotate('',(.8 if j==0 else -.8,0),(0,0),arrowprops=dict(arrowstyle='->',lw=2))
 a.text(0,.28,'Sun',ha='center',fontsize=8)
 if not j:a.set_ylabel('North (km)')
 for theta in [60,90,210,240]:
  t=np.radians(theta);a.plot(np.sin(t)*np.array([.888,1.998]),np.cos(t)*np.array([.888,1.998]),color='#223444',lw=.8,ls='--')
 h=p[(p.date==labels[j])&(p.lo==9)&(p.hi==11)&(p.correction=='global')]
 ax[1,0].plot(h.start+15,1000*h.amplitude,'o-',ms=3,color=colors[j],label=labels[j])
 ax[1,1].bar(np.arange(2)+(j-1)*.23,h[h.start.isin([60,210])].amplitude*1000,width=.22,color=colors[j])
fig.colorbar(im,ax=ax[0,2],fraction=.045,extend='both')
ax[1,0].set(ylim=(0,100),xticks=[0,90,180,270,360],xlabel='Azimuth (° from north)',ylabel='Absolute change (×10⁻³)')
ax[1,0].legend(frameon=False,fontsize=7,loc='upper left')
ax[1,1].set(xticks=[0,1],xticklabels=['60–90°','210–240°'],ylabel='Absolute change (×10⁻³)')
ax[1,2].bar(np.arange(15,360,30),100*h.coverage,width=26,color='#527887')
ax[1,2].set(xticks=[0,90,180,270,360],xlabel='Azimuth (° from north)',ylabel='Shared area (%)',ylim=(0,104))
for a,t in zip(ax[1],['D   Angular profiles','E   Fixed sectors','F   Common coverage']):a.set_title(t,loc='left',fontsize=10,weight='bold')
for ext in ['pdf','png']:fig.savefig(o/('light.'+ext),dpi=320)
im=Image.open(o/'light.png');im.thumbnail((960,600));im.save(o/'preview.png')

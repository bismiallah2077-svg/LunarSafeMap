"""McGetchin NAC pair radiometric consistency and spatial holdout."""
from pathlib import Path
import numpy as np,pandas as pd,cv2 as cv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
cv.setNumThreads(2)
g=Path('outputs/geometry')
o=g/'impact_mc10g_v1'
out=g/'impact_physics_camera_v1'
out.mkdir(exist_ok=True)
ref=g/'impact_physics_validation_v1'
pred=pd.read_csv(ref/'predictions.csv')
old=pd.read_csv(ref/'stress.csv')
rng=np.random.default_rng(867)
Y,X=np.mgrid[-2700:2701:5,-2700:2701:5].astype('f')
R=np.hypot(X,Y)/222
az=np.degrees(np.arctan2(X,-Y))%360

def read(n):
 v=np.load(o/(n+'.npy'))
 v=cv.GaussianBlur(v,(0,0),.75)
 return cv.remap(v,X/2+1591,Y/2+1644,cv.INTER_LINEAR)
pre=read('before')

rows=[];folds=[];cal=[];cells=[];resamp=[];profiles=[]
for day,i in [('Mar','M1529539464'),('Aug','M1542395927')]:
 right=read(i+'RC');left=read(i+'LC')
 same=(right>.12)&(left>.12)&(R>=4)&(R<11)
 logdiff=np.log(right[same]/left[same]).astype(float)
 gain=np.median(logdiff)
 ch=right>.12
 v=np.where(ch,right,left*np.exp(gain))
 good=cv.erode(np.uint8((pre>.12)&(v>.12)),np.ones((7,7),'uint8'))>0
 seam=cv.morphologyEx(np.uint8(ch),cv.MORPH_GRADIENT,np.ones((7,7),'uint8'))>0
 valid=good&~seam&(R>=4)&(R<11)
 reg=valid&(R<9);bg=valid&~reg
 idx=((np.floor(R[reg])-4)*12+az[reg]//30).astype(int)
 count=np.bincount(idx)
 assert len(count)==60 and count.min()>0
 def avg(a):return np.bincount(idx,weights=a[reg])/count
 p=pred[pred.date==day].sort_values(['ring','az'])
 def image(a,b=0):
  l=np.where(ch,right,left*np.exp(a+b*Y/1000))
  z=np.log(np.maximum(l,.01)/np.maximum(pre,.01))
  return cv.GaussianBlur(z,(0,0),1)
 base=image(gain)
 zR,zL=[np.median(base[bg&mask]) for mask in (ch,~ch)]
 split=gain+zR-zL
 u=Y[same].astype(float)/1000
 rad=R[same]
 clean=cv.erode(((left>.12)&(right>.12)).astype('uint8'),np.ones((5,5),'uint8'))[same]>0
 outer=clean&(rad>=9.25);inside=clean&(rad<9)
 print(day,len(u),gain,split,'outer',outer.sum(),'inner',inside.sum(),np.percentile(u[outer],[0,25,75,100]))
 assert min(outer.sum(),inside.sum())>=100
 def fit(mask):
  # Median of 100 m strip medians and Theil-Sen trend on the same strips.
  from scipy.stats import theilslopes
  tab=pd.DataFrame(dict(y=u[mask],z=logdiff[mask])).groupby(np.floor(u[mask]*10)).median()
  slope,intercept,*_=theilslopes(tab.z,tab.y,method='joint')
  return {'Raw':(0,0),'Median':(np.median(logdiff[mask]),0),'Strip':(tab.z.median(),0),'Trend':(intercept,slope)}
 for k,ind in enumerate(np.array_split(np.where(clean)[0][np.argsort(u[clean])],8)):
  train=clean&((u<u[ind].min()-.1)|(u>u[ind].max()+.1))
  for name,(a,b) in fit(train).items():
   err=logdiff[ind]-a-b*u[ind]
   folds.append([day,k,name,len(ind),train.sum(),a,b,np.mean(abs(err)),np.median(err)])
 fits=fit(outer)
 fits.update({'Legacy':(gain,0),'Split':(split,0)})
 def measure(a,b,mode):
  z=image(a,b)
  if mode=='Split':z=np.where(ch,base-zR,base-zL)
  else:z=z-np.median(z[bg])
  obs=avg(z)
  if mode=='Legacy':assert np.allclose(obs,p.obs,atol=2e-7)
  mae=np.array([abs(obs-p[k].values).mean() for k in ['M0','M5','Zero']])
  if mode=='Split':assert abs(mae[1]-old.query("date==@day and model=='M5' and change=='Camera BG'").mae.item())<1e-6
  return obs,[*mae,mae[0]-mae[1],obs[9]-obs[:12].mean(),obs[9],obs[9]-obs[21]]
 for name,(a,b) in fits.items():
  err=logdiff[inside]-a-b*u[inside]
  cal.append([day,name,outer.sum(),inside.sum(),a,b,np.exp(a),np.mean(abs(err)),np.median(err),np.percentile(abs(err),90)])
  obs,values=measure(a,b,name)
  rows.append([day,name,*values])
  for j,(value,frac) in enumerate(zip(obs,avg(ch))):cells.append([day,name,4+j//12,30*(j%12),count[j],frac,value])
 for k in np.unique(np.floor(u[clean]*5)):
  mask=clean&(np.floor(u*5)==k)
  profiles.append([day,np.median(u[mask]),mask.sum(),*np.percentile(logdiff[mask],[25,50,75])])
 # Resample spatial strips of the outer reference area only; recompute image and background for gain quantiles.
 groups=[logdiff[outer&(np.floor(u*5)==k)] for k in np.unique(np.floor(u[outer]*5))]
 print('blocks',len(groups))
 assert len(groups)>2
 draws=np.array([np.median(np.concatenate([groups[j] for j in rng.integers(0,len(groups),len(groups))])) for _ in range(1000)])
 for quant in [.025,.5,.975]:
  a=np.quantile(draws,quant)
  _,values=measure(a,0,'Sensitivity')
  resamp.append([day,len(groups),quant,a,*values])
def save(name,ls,cols):
 df=pd.DataFrame(ls,columns=cols.split())
 assert not df.isna().any().any()
 df.to_csv(out/(name+'.csv'),index=False)
 return df
cols='M0 M5 Zero advantage west_contrast west_value west_inner_minus_outer'
A=save('scores',rows,'date method '+cols)
B=save('holdout',cal,'date method outer inner log_gain trend gain mae bias p90')
C=save('blocks',folds,'date fold method n train log_gain trend mae bias')
D=save('sectors',cells,'date method ring start pixels right_fraction observed')
H=save('sensitivity',resamp,'date blocks quantile log_gain '+cols)
F=save('profile',profiles,'date y n q25 median q75')
print(B[['date','method','gain','mae','bias']].round(5))
print(A[['date','method','M5','advantage','west_contrast']].round(6))
print(C.groupby(['date','method']).mae.mean())

def plot(out):
 A,B,F=[pd.read_csv(out/(key+'.csv')) for key in ['scores','holdout','profile']]
 D=pd.read_csv(out/'sectors.csv')
 W=D.query("start==270")
 assert len(W)==60 and W.right_fraction.max()==0
 fig,axs=plt.subplots(3,2,figsize=(11.4,9.4),layout='constrained')
 colors=['#106c72','#c15124']
 for i,day in enumerate(['Mar','Aug']):
  ax=axs[0,i];a=F[F.date==day];b=B[B.date==day].set_index('method')
  for part,seg in enumerate(np.split(np.arange(len(a)),np.where(np.diff(a.y)>.39)[0]+1)):
   sub=a.iloc[seg]
   ax.fill_between(sub.y,sub.q25*1000,sub.q75*1000,color='#dce6e9',label='Middle 50%' if part==0 else None)
   ax.plot(sub.y,sub['median']*1000,'.-',color='#344c64',label='Strip median' if part==0 else None)
  for k,name in enumerate(['Median','Split']):
   ax.axhline(b.loc[name,'log_gain']*1000,color=colors[k],ls=['--',':'][k],lw=2,label=['Outer gain','Split equivalent'][k])
  ax.set(title=['A    March 2026','B    August 2026'][i],xlabel='Southward position (km)',ylabel='ln(R / L) × 1,000')
  ax.legend(fontsize=8,frameon=False,ncol=2)
  for j,(df,val) in enumerate([(B,'mae'),(A,'advantage')]):
   names=['Raw','Legacy','Median','Strip','Trend','Split']
   v=df[df.date==day].set_index('method').loc[names,val]
   axs[1,j].bar(np.arange(6)+(i-.5)*.37,1000*v,.36,color=colors[i],label=day)
   axs[1,j].set(xticks=range(6),xticklabels=['Raw','Legacy','Outer','Strips','Trend','Split'])
 axs[1,0].set(title='C    Camera disagreement  /  4–9 D',ylabel='Log MAE × 1,000')
 axs[1,1].set(title='D    Frozen prediction  /  positive favors M5',ylabel='(MAE of M0 − MAE of M5) × 1,000')
 for ax in axs[1]:ax.legend(ncol=2,frameon=False,fontsize=9);ax.axhline(0,c='#496272',lw=.7)
 for i,day in enumerate(['Mar','Aug']):
  a=W.query("date==@day and method=='Median'")
  axs[2,0].plot(a.ring+.5,a.observed*1000,'o-',color=colors[i],label=day)
  names=['Raw','Legacy','Median','Strip','Trend','Split']
  b=A[A.date==day].set_index('method').loc[names]
  assert np.ptp(b.drop('Trend').west_inner_minus_outer)<1e-6
  axs[2,1].bar(np.arange(6)+(i-.5)*.37,1000*b.west_inner_minus_outer,.36,color=colors[i],label=day)
 axs[2,0].set(xticks=np.arange(4.5,9),xlabel='Distance from center (D)',ylabel='Signed log change × 1,000',title='E    West sector (270–300°)   /   left camera only')
 axs[2,1].set(xticks=range(6),xticklabels=['Raw','Legacy','Outer','Strips','Trend','Split'],title='F    West sector   /   4–5 D minus 5–6 D',ylabel='Difference × 1,000',ylim=(0,74))
 for ax in axs[2]:ax.legend(ncol=2,frameon=False,fontsize=9)
 for ax in axs.ravel():
  ax.spines[['top','right']].set_visible(False)
  ax.set_axisbelow(True);ax.grid(axis='y',alpha=.18);ax.title.set_weight('bold')
 for ext in ['png','pdf']:fig.savefig(out/('camera.'+ext),dpi=235)
 im=Image.open(out/'camera.png');im.thumbnail((1100,950));im.save(out/'preview.png')
plot(out)

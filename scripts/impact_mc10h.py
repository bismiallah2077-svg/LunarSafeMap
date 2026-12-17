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
out=g/'impact_mc10h_v1'
out.mkdir(exist_ok=True)
old=pd.read_csv(o/'ratios.csv')
stripes=np.floor((Y+2700)/300).astype(int)
rows=[];effects=[];points=[]
for name,im,z,rc in [('Mar 2026','M1529539464',M,cm),('Aug 2026','M1542395927',A,ca)]:
 L=read(im+'LC');H=read(im+'RC')
 log=np.log(np.maximum(H,.01)/np.maximum(L,.01))
 both=(H>.12)&(L>.12)
 geom=(R>=4)&(R<11)
 strict=cv.erode(both.astype('uint8'),np.ones((9,9),'uint8'))>0
 full=np.median(log[both&geom])
 for policy,mask in [('original',both),('buffered',strict)]:
  ok=mask&geom
  for j in np.unique(stripes[ok]):
   test=ok&(stripes==j)
   train=ok&(abs(stripes-j)>1)
   if test.sum()<100 or train.sum()<100:continue
   fit=np.median(log[train])
   y=log[test]
   rows.append([name,policy,j,int(j*300-2700),test.sum(),train.sum(),fit,np.median(y),abs(y).mean(),abs(y-fit).mean(),np.median(y-fit)])
 base=common&(R>=9)&(R<11)
 east=common&area&(az>=60)&(az<90)
 sw=common&area&(az>=210)&(az<240)
 print(name,'right share',*[round(rc[m].mean(),4) for m in [east,sw,base]],'zero',full)
 def assess(tag,offset,bg=base,usecam=False):
  # Positive offset adds to the left image on the log scale; seam is masked
  pred=z+(~rc)*(offset-full)
  br=np.median(pred[bg&rc]);bl=np.median(pred[bg&~rc]);b0=np.median(pred[bg])
  if tag=='right_only':bl=b0
  if tag=='left_only':br=b0
  vv=pred-(np.where(rc,br,bl) if usecam else b0)
  a,b=[np.mean(abs(vv[m])) for m in [east,sw]]
  near=log[strict&area]
  eff=offset+(br-bl if usecam else 0)
  effects.append([name,tag,offset,br,bl,b0,eff,abs(near-eff).mean(),a,b,a/b,np.mean(vv[east]),np.mean(vv[sw])])
  return a/b
 for tag,is_cam in [('global',False),('camera',True)]:
  ratio=assess(tag,full,usecam=is_cam)
  v=old[(old.date==name)&(old.lo==9)&(old.hi==11)&(old.dx==0)&(old.dy==0)&(old.correction==tag)]
  assert len(v)==1 and abs(v.ratio.iloc[0]-ratio)<.0001
 for tag in ['right_only','left_only']:assess(tag,full,usecam=True)
 for tag,m in [('outer',strict&(R>=9.2)&(R<11)),('inner',strict&area),('north',strict&geom&(Y<0)),('south',strict&geom&(Y>0)),('buffered',strict&geom)]:
  assert m.sum()>100
  assess(tag,np.median(log[m]))
 for row in rows:
  if row[0]==name and row[1]=='buffered':assess('fold'+str(row[2]),row[6])
 for angle in np.arange(0,360,30):
  reg=base&(az>=angle)&(az<angle+30)
  points.append([name,angle,reg.sum(),rc[reg].mean() if reg.any() else np.nan,np.nanmedian(z[reg]) if reg.any() else np.nan])
t=pd.DataFrame(rows,columns='date mask block y count train gain obs raw_mae mae bias'.split())
d=pd.DataFrame(effects,columns='date method log_gain right_bg left_bg global_bg effective_gain near_mae east southwest ratio signed_east signed_sw'.split())
p=pd.DataFrame(points,columns='date start pixels right_fraction median'.split())
for table,key in [(t,'holdout'),(d,'effects'),(p,'background')]:table.to_csv(out/(key+'.csv'),index=False)
for (day,mask),h in t.groupby(['date','mask']):
 print(day,mask,len(h),h['count'].sum(),sum(h.mae<h.raw_mae),*[round(np.average(h[k],weights=h['count']),5) for k in ['raw_mae','mae']],h.gain.min(),h.gain.max())
print(d[~d.method.str.startswith('fold')].round(5).to_string(index=False))
print(d[d.method.str.startswith('fold')].groupby('date').ratio.agg(['min','max']))


plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a7b1bd','text.color':'#193049','axes.labelcolor':'#193049','xtick.color':'#384c60','ytick.color':'#384c60','pdf.fonttype':42})
fig,axs=plt.subplots(2,3,figsize=(11,5.1),layout='constrained',width_ratios=[1.15,1,1.03])
blue,red,teal='#2257a0','#be4819','#008273'
for i,day in enumerate(['Mar 2026','Aug 2026']):
 a,b,c=axs[i]
 h=t[(t.date==day)&(t['mask']=='buffered')]
 q=d[d.date==day].set_index('method')
 v=p[p.date==day]
 a.plot(h.y+150,h.obs,'o',color=blue,ms=4,lw=1,label='Observed median')
 a.plot(h.y+150,h.gain,'s',color=teal,ms=3,lw=1.4,label='Held-out prediction')
 a.axhline(q.loc['camera','effective_gain'],color=red,lw=1.4,ls=':',label='Separate backgrounds')
 a.set(ylabel=day+'\nLog offset (R/L)',ylim=(.005,.117),xticks=[-1500,0,1500])
 if i==0:a.legend(loc='lower left',fontsize=8,frameon=False)
 b.bar(v.start+15,v['median'],width=27,color=np.where(v.right_fraction>.9,blue,np.where(v.right_fraction<.1,teal,'#8997a9')))
 b.axhline(0,color='#556779',lw=.8)
 b.set(xticks=[0,90,180,270,360],xlim=(0,360),ylim=(-.056,.103),ylabel='Median log change')
 if not i:
  for j,(label,col) in enumerate(zip(['Right','Left','Mixed'],[blue,teal,'#8997a9'])):b.text(.06+.3*j,.04,label,color=col,weight='bold',transform=b.transAxes)
 c.axvline(1,color='#556779',ls='--',lw=1)
 for j,(k,l) in enumerate(zip(['global','outer','right_only','left_only','camera'],['Shared','Outer fit','Right only','Left only','Separate'])):
  x=q.loc[k,'ratio']
  col=red if j==4 else blue if j<2 else teal
  c.plot([1,x],[j,j],color=col,lw=2)
  c.plot(x,j,'o',color=col,ms=6)
  c.text(x+.045,j-(.31 if x<1 else 0),f'{x:.2f}',va='center',color=col,weight='bold')
 c.set(yticks=range(5),yticklabels=['Shared','Outer fit','Right only','Left only','Separate'],xlim=(.65,1.94),ylim=(4.55,-.55),xticks=[.75,1,1.25,1.5,1.75])
 for ax in [a,b,c]:ax.grid(axis='y',color='#e5eaef',lw=.6);ax.set_axisbelow(True)
for ax,title,xl in zip(axs[0],['A   Same-ground overlap','B   Background at 9–11 D','C   Disturbance at 4–9 D'],['Distance south of center (m)','Azimuth clockwise from north (°)','East / southwest magnitude']):
 ax.set_title(title,loc='left',weight='bold',fontsize=11)
for ax,xl in zip(axs[1],['Distance south of center (m)','Azimuth clockwise from north (°)','East / southwest magnitude']):ax.set_xlabel(xl)
for ext in ['png','pdf']:fig.savefig(out/('comparison.'+ext),dpi=320)
im=Image.open(out/'comparison.png');im.thumbnail((1050,560));im.save(out/'preview.png')

from pathlib import Path
import numpy as np,pandas as pd,cv2 as cv
import matplotlib.pyplot as plt
g=Path('outputs/geometry')
o=g/'impact_strengthen_v1';e=g/'impact_extra_v1'
a=pd.read_csv(o/'events.csv')
a=a[a.test|(a.status=='training')]
y,x=np.mgrid[-1500:1501:5,-1500:1501:5]
r=np.hypot(x,y)
rows=[]
for h in a.itertuples():
 z=np.load(o/f'surface{h.record}.npz')
 bg=z['mask']&(r>=1100)&(r<1450)
 u=abs(z['v']-np.median(z['v'][bg]))
 def profile(i,j):
  patch=u[i-44:i+45,j-44:j+45]
  rr=r[256:345,256:345]/h.D
  vals=[patch[(rr>=k)&(rr<k+1)].mean() for k in range(4,13)]
  return np.polyfit(np.log(np.arange(4.5,13)),np.log(vals),1)[0],np.mean(vals[:3])-np.mean(vals[-3:])
 s,c=profile(300,300)
 assert np.isclose(s,h.radial_slope)
 rows.append([h.record,'event',0,0,s,c])
 # 5 m grid, paired fixed versus strongest smoothed point within a 100 m disk
 for j in range(90,511,70):
  for i in range(90,511,70):
   if not 700<=r[i,j]<=1250:continue
   win=np.s_[i-20:i+21,j-20:j+21]
   allowed=r[280:321,280:321]<=100
   good=cv.erode(z['mask'][i-64:i+65,j-64:j+65].astype('uint8'),np.ones((89,89),'uint8'))[44:85,44:85]
   if not good[allowed].all():continue
   m=np.where(allowed,u[win],-1)
   p,q=np.unravel_index(m.argmax(),m.shape)
   for label,ii,jj in [('fixed',i,j),('peak',i+p-20,j+q-20)]:
    rows.append([h.record,label,(jj-300)*5,(ii-300)*5,*profile(ii,jj)])
df=pd.DataFrame(rows,columns='record kind x y slope contrast'.split())
df.to_csv(o/'placebo.csv',index=False)
summary=[]
for i,t in df.groupby('record'):
 b=t[t.kind=='event'].iloc[0];p=t[t.kind=='peak'];f=t[t.kind=='fixed']
 summary.append([i,len(p),b.slope,f.slope.median(),p.slope.median(),(p.slope<0).mean(),b.contrast,p.contrast.max(),(p.contrast>=b.contrast).sum()])
v=pd.DataFrame(summary,columns='record n beta fixed peak neg delta max_delta exceed'.split())
print(v.round(4).to_string(index=False))
v.to_csv(o/'placebo_summary.csv',index=False)
fig,ax=plt.subplots(1,2,figsize=(11,5))
for i,h in enumerate(v.itertuples()):
 p=df[(df.record==h.record)&(df.kind=='peak')]
 for aa,k,t in zip(ax,['slope','contrast'],[h.beta,h.delta]):
  aa.scatter(p[k],np.full(len(p),i),s=13,color='#819bb3',alpha=.6)
  aa.scatter(t,i,s=44,color='#b64b26',marker='D')
for aa,title in zip(ax,['Log-log slope','Mean inner minus outer strength']):
 aa.set_yticks(range(len(v)),v.record)
 aa.axvline(0,ls=':',color='gray')
 aa.set_title(title)
fig.suptitle('Orange: crater site     Blue: local peaks in peripheral windows')
fig.tight_layout()
fig.savefig(o/'placebo.png',dpi=160)
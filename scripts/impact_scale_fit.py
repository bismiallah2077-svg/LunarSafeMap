from pathlib import Path
import pandas as pd,numpy as np,cv2 as cv
from scipy.ndimage import gaussian_filter as gf
o=Path('outputs/geometry/impact_06C_v1')
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
r=np.hypot(X,Y)
zone=(r>=20)&(r<400)
ref=(r>=1100)&(r<1450)
rows=[];tiles=[]
for i,x,y in [(215,1669,1387),(56,1706,1362),(45,1475,1814),(61,1495,1796),(68,1615,1621)]:
 z=np.load(o/f'pair{i}.npz')
 a,b=z['a'],z['b']
 good=cv.erode(z['good'],np.ones((9,9),'uint8'))
 def sample(im):
  return cv.remap(im,(X+x).astype('f'),(Y+y).astype('f'),cv.INTER_NEAREST)
 A,B=[sample(cv.GaussianBlur(im.astype('f'),(9,9),1.5)) for im in (a,b)]
 mask=sample(good)>0
 v=np.log(np.maximum(B,1)/np.maximum(A,1))
 weight=gf(mask.astype(float),1)
 w=gf(v*mask,1)/np.maximum(weight,.001)
 ok=mask&(weight>.99)
 m=ok&zone
 bg=ok&ref
 rows.append((i,w,ok))
import matplotlib.pyplot as plt
from scipy.stats import t as student
dest=o.parent/'impact_06_final_v1'
old=o.parent/'impact_05DE_v1'
D=pd.read_csv('outputs/geometry/impact_06A_v1/queue.csv').set_index('record').diam_m
records=[];sectors=[]
for i,v,ok in rows:
 bg=ref&ok
 w=v-np.median(v[bg])
 threshold=np.percentile(abs(w[bg]),99)
 d=D[i]
 records.append([str(i),d,abs(w[zone]).mean(),25*((abs(w[zone])>threshold).sum()-zone.sum()*(abs(w[bg])>threshold).mean()),abs(w[(r>=4*d)&(r<13*d)]).mean()])
 if i==68:
  theta=np.degrees(np.arctan2(X,-Y))%360
  for k in range(4,13):
   for j in range(12):
    h=w[(theta//30==j)&(r>=k*d)&(r<(k+1)*d)]
    sectors.append([k,j*30,len(h),h.mean(),np.maximum(h,0).sum(),np.maximum(-h,0).sum()])
s=pd.DataFrame(sectors,columns=['D_start','az_start','n','signed','bright','dark'])
s.to_csv(dest/'sectors.csv',index=False)
print(s.query('D_start==8').round(3).to_string(index=False))
a=pd.read_csv(old/'compare.csv').query('sigma==5 and shiftx==0 and shifty==0 and bg_inner==1100 and qt==99')
for h,d,z in zip(a.itertuples(),[18.35,30.23],np.load(old/'panel.npz')['changes']):
 z=z[10:-10,10:-10]
 assert np.isclose(abs(z[zone]).mean(),h.mean)
 records.append([h.event,d,h.mean,h.excess_m2,abs(z[(r>=4*d)&(r<13*d)]).mean()])
df=pd.DataFrame(records,columns=['id','D','I','A','relative'])
base=pd.read_csv(o/'measure.csv')
assert np.allclose(df.A[:5],base.net_m2,rtol=.001) and np.allclose(df.I[:5],base['mean'])
df.to_csv(dest/'events.csv',index=False)
models=[];tests=[]
fig,axes=plt.subplots(1,3,figsize=(13,4))
for n in [5,7]:
 x=np.log(df.D.values[:n])
 for ax,key in zip(axes,['I','A','relative']):
  y=np.log(df[key].values[:n])
  m,c=np.polyfit(x,y,1)
  delta=student.ppf(.975,n-2)*np.linalg.norm(y-m*x-c)/np.sqrt((n-2)*sum((x-x.mean())**2))
  errors=[];null=[];slopes=[]
  for i in range(n):
   mask=np.arange(n)!=i
   b,k=np.polyfit(x[mask],y[mask],1)
   pred=b*x[i]+k
   errors.append(abs(pred-y[i]))
   null.append(abs(y[mask].mean()-y[i]))
   slopes.append(b)
   tests.append([n,key,df.id[i],np.exp(y[i]),np.exp(pred),np.exp(y[mask].mean()),b])
  models.append([n,key,np.exp(c),m,m-delta,m+delta,np.exp(np.mean(errors)),np.exp(np.mean(null)),min(slopes),max(slopes)])
  u=np.linspace(min(x),max(x))
  ax.plot(np.exp(u),np.exp(m*u+c),label=f'n={n}',color='#008078' if n==5 else '#bd5836',ls='-' if n==5 else '--')
  if n==7:
   ax.scatter(np.exp(x),np.exp(y),color='#233954')
   ax.set(xlabel='Diameter (m)',title={'I':'Mean change | 20–400 m','A':'Net area (m²) | 20–400 m','relative':'Mean change | 4–13 D'}[key])
   ax.legend()
fig.tight_layout()
fig.savefig(dest/'models.png',dpi=150)
pd.DataFrame(tests,columns=['n','metric','held','actual','pred','baseline','slope']).to_csv(dest/'loo.csv',index=False)
md=pd.DataFrame(models,columns=['n','metric','k','slope','low','high','factor','baseline','min_slope','max_slope'])
md.to_csv(dest/'models.csv',index=False)
print(md.round(3).to_string(index=False))

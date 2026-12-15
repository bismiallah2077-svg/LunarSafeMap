from pathlib import Path
import numpy as np,pandas as pd,json,rasterio as rio,pyogrio
from shapely.geometry import Point
from scipy.optimize import nnls
from scipy.stats import spearmanr
import matplotlib.pyplot as plt
g=Path('outputs/geometry')
o=g/'impact_08_v1';o.mkdir(exist_ok=True)
s=g/'impact_strengthen_v1'
a=pd.read_csv(s/'sensitivity.csv')
a=a.query('ref==1100 and not refit').copy()
cat=pd.read_csv(g/'impact_06A_v1/audit.csv').set_index('record')
mare=pyogrio.read_dataframe('zip://'+str(Path('data/raw/impact/08/mare.zip').resolve()))
print(mare.columns,mare.total_bounds)
dem=rio.open('/home/zwx/miniconda3/envs/asp/data/base/dems/ldem_128ppd_Mar2011_clon180_radius_pad.cub')
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
r=np.hypot(X,Y);ang=np.arctan2(X,-Y)
def gap(a,b):return abs((a-b+180)%360-180)
rows=[]
for h in a.itertuples():
 i=h.record;lat,lon=cat.loc[i,['lat','lon']]
 pt=Point(lon,lat)
 hit=mare.geometry.intersects(pt)
 m=json.loads((g/('impact_extra_v1' if h.test else 'impact_06B_v1')/f'{i}.json').read_text())
 date=int(m[0]['url'].split('/')[-3])
 row,col=dem.index(*np.deg2rad([lon%360-180,lat])*1737400)
 z=dem.read(1,window=rio.windows.Window(col-5,row-5,11,11))*.5
 assert z.shape==(11,11) and abs(z).max()<11000
 az=[]
 for n in (2,4):
  y,x=np.mgrid[-n:n+1,-n:n+1]
  A=np.c_[x.ravel()*np.cos(np.radians(lat)),-y.ravel(),np.ones(x.size)]
  east,north,_=np.linalg.lstsq(A,z[5-n:6+n,5-n:6+n].ravel()/236.9,rcond=None)[0]
  az.append(np.degrees(np.arctan2(-east,-north))%360)
  if n==2:slope=np.degrees(np.arctan(np.hypot(east,north)))
 v=np.load(s/f'surface{i}.npz')
 bg=v['mask']&(r>=1100)&(r<1450)
 u=abs(v['v']-np.median(v['v'][bg]))
 mask=(r>=4*h.D)&(r<13*h.D)
 assert v['mask'][mask].all()
 vec=(u[mask]*np.exp(1j*ang[mask])).sum()/u[mask].sum()
 direct=np.degrees(np.angle(vec))%360
 sun=m[0]['az']+((m[1]['az']-m[0]['az']+180)%360-180)/2
 rows.append(dict(record=i,D=h.D,lat=lat,lon=lon,mare=hit.any(),before=date,inc=m[0]['inc'],sun=sun,down=az[0],down9=az[1],slope=slope,dir=direct,concentration=abs(vec),gap_sun=gap(sun,direct),gap_down=gap(az[0],direct),gap9=gap(az[1],direct),beta=h.beta,I=h.I))
d=pd.DataFrame(rows)
d.to_csv(o/'geometry.csv',index=False)
print(d[['record','mare','before','concentration','gap_sun','gap_down','gap9']].round(2).to_string(index=False))
print(d.groupby('mare')[['D','inc','I','beta']].median())
print(d[['gap_sun','gap_down','gap9']].median())
x=np.arange(4.5,13)
cols=[f'r{k}' for k in range(4,13)]
def normalize(y):return y/y[:3].mean()
def shapes(p):
 return {'Flat':np.ones(9),'Power':normalize(x**p[0]),'Exponential':normalize(np.exp(x*p[1])),'Inverse cube':normalize(x**-3),'Broken power':normalize(np.exp(p[2]*np.log(x)+p[3]*np.maximum(np.log(x/8),0))),'Cube + floor':normalize(p[4]*x**-3+p[5])}
results=[]
for keys,t in pd.read_csv(s/'sensitivity.csv').groupby(['ref','common','refit']):
 train=t[~t.test][cols].values
 train=train/train[:,:3].mean(axis=1)[:,None]
 y=np.log(train).mean(axis=0)
 p=[np.polyfit(np.log(x),y,1)[0],np.polyfit(x,y,1)[0],*np.linalg.lstsq(np.c_[np.log(x),np.maximum(np.log(x/8),0),np.ones(9)],y,rcond=None)[0][:2],*nnls(np.c_[x**-3,np.ones(9)],np.exp(y))[0]]
 test=t[t.test]
 for name,curve in shapes(p).items():
  for _,h in test.iterrows():
   obs=normalize(h[cols].values.astype(float))
   results.append([*keys,h.record,name,np.mean(abs(np.log(obs[3:]/curve[3:]))),h.strict])
 if keys==(1100,False,False):params=p;curves=shapes(p)
q=pd.DataFrame(results,columns='ref common refit record model error strict'.split())
q.to_csv(o/'prediction.csv',index=False)
b=q.query('ref==1100 and not refit')
scores=np.exp(q.groupby(['ref','common','refit','model']).error.mean()).unstack()
scores.to_csv(o/'scores.csv')
print(params,scores.round(3).to_string(),np.exp(b[b.strict].groupby('model').error.mean()))
fig,ax=plt.subplots(1,3,figsize=(14,4.5))
for y in a[a.test][cols].values:ax[0].plot(x,normalize(y),color='#adbbcb',lw=1)
for k in ['Power','Exponential','Inverse cube','Cube + floor']:ax[0].plot(x,curves[k],label=k,lw=2)
ax[0].axvline(7,ls=':',color='gray')
ax[0].set(xlabel='Radius / diameter',ylabel='Normalized strength',title='Profiles | 9 new cases')
ax[0].legend(fontsize=8)
z=np.exp(b.groupby('model').error.mean()).sort_values()
ax[1].barh(z.index,z.values-1,left=1,color='#167c77')
ax[1].set(xlabel='Error factor (lower is better)',title='Held-out rings | 7–13 D')
for k,h in d.groupby('mare'):
 ax[2].scatter(h.gap_sun,h.gap_down,s=30+300*h.concentration,label='Mare' if k else 'Outside mare')
ax[2].plot([0,180],[0,180],ls=':',color='gray')
ax[2].set(xlabel='Separation from Sun (deg)',ylabel='Separation from downslope (deg)',title='Direction | regional terrain')
ax[2].legend()
fig.tight_layout()
for ext in ['png','pdf']:fig.savefig(o/('mechanisms.'+ext),dpi=350)

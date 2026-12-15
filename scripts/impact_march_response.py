import numpy as np,pandas as pd,cv2 as cv
from pathlib import Path
from scipy.ndimage import gaussian_filter as gf
from scipy.stats import spearmanr
import matplotlib.pyplot as plt
o=Path('outputs/geometry/impact_07_v1')
raw=Path('data/raw/impact')
def old(i):return np.load(next((raw/'05DE').glob('*'+i+'.npz')))['data'][0,350:551,1246:1447]
a=old('M183689789L')
b=old('M1129645568L')
panel=np.load(o.parent/'impact_05DE_v1/panel.npz')
y,x=np.indices(b.shape)
r=np.hypot(x+1246-float(panel['x0']),y+350-float(panel['y0']))*5
def valid(v):return (v>0)&(v<1)&np.isfinite(v)
def log(v):return gf(np.log(np.clip(np.nan_to_num(v),.001,1)),1)
ims={p.stem:np.load(p) for p in sorted((raw/'07').glob('*.npz'))}
assert np.allclose(b[valid(b)],ims['M1129645568L']['data'][valid(b)])
mask=np.logical_and.reduce([valid(a)]+[valid(z['data']) for z in ims.values()])
mask=cv.erode(mask.astype('uint8'),np.ones((9,9),'uint8'))>0
bg=mask&(r>=350)&(r<450)
roi=mask&(r>=30)&(r<300)
diff=log(b)-log(a)
low,high=np.percentile(diff[roi],[10,90])
dark=roi&(diff<=low)
bright=roi&(diff>=high)
print('coverage',roi.sum()/((r>=30)&(r<300)).sum(),bg.sum(),dark.sum())
rows=[]
for i,z in ims.items():
 for dx,dy in [(0,0),(-1,0),(1,0),(0,1),(0,-1)]:
  v=np.roll(log(z['data']),(dy,dx),axis=(0,1))-log(a)
  v-=np.median(v[bg])
  rows.append(dict(id=i,date=str(z['date']),phase=float(z['phase']),dx=dx,dy=dy,dark=np.median(v[dark]),bright=np.median(v[bright]),contrast=np.median(v[bright])-np.median(v[dark]),background=np.median(abs(v[bg]))))
t=pd.DataFrame(rows)
t.to_csv(o/'march.csv',index=False)
base=t.query('dx==0 and dy==0')
print(base.round(4).to_string(index=False))
u=t[t.id!='M1129645568L']
for _,g in u.groupby(['dx','dy']):print(spearmanr(g.phase,g.contrast).statistic,g.contrast.min())
fig,ax=plt.subplots(1,2,figsize=(10,4))
ax[0].imshow(np.where(roi,diff-np.median(diff[bg]),np.nan),cmap='RdBu_r',vmin=-.05,vmax=.05)
ax[0].set_title('March site | selection pair')
ax[0].axis('off')
for k,col in [('bright','#b4592e'),('dark','#147677')]:
 for i,g in u.groupby('id'):
  ax[1].plot([g.phase.iloc[0]]*2,[g[k].min(),g[k].max()],color=col)
 h=base[base.id!='M1129645568L']
 ax[1].scatter(h.phase,h[k],color=col,label=k)
ax[1].axhline(0,color='gray',ls=':')
ax[1].set(xlabel='Phase angle (deg)',ylabel='Median relative log change',title='Held-out post images | shift range')
ax[1].legend()
fig.tight_layout()
fig.savefig(o/'phase.png',dpi=160)
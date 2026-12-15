from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter as gf
import rasterio as rio
g=Path('outputs/geometry');o=g/'impact_08_v1'
with rio.open(g/'impact_midas_05C_v1/run01/stack.tif') as ds:im=ds.read()
y,x=np.indices(im.shape[1:]);x=x-799.92273;y=y-800.42934
r=np.hypot(x,y);az=np.arctan2(x,-y)
L=gf(np.log(np.clip(np.nan_to_num(im,nan=.06),.001,1)),(0,3,3))
rows=[]
for i,j in [(0,1),(1,2),(0,3),(2,3),(0,2),(1,3)]:
 v=L[j]-L[i]
 v-=np.median(v[(r>=650)&(r<760)])
 for label,w in [('bright',np.maximum(v,0)),('dark',np.maximum(-v,0)),('absolute',abs(v))]:
  m=(r>=100)&(r<600)
  a=(w[m]*np.exp(1j*az[m])).sum()/w[m].sum()
  rows.append([i,j,label,np.degrees(np.angle(a))%360,abs(a)])
t=pd.DataFrame(rows,columns='pre post type direction concentration'.split())
print(t.round(3).to_string(index=False))
t.to_csv(o/'september.csv',index=False)
import numpy as np,pandas as pd,cv2 as cv
from pathlib import Path
from scipy.ndimage import gaussian_filter as gf
from scipy.stats import spearmanr
import matplotlib.pyplot as plt
o=Path('outputs/geometry/impact_08_v1')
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

hi=log(ims['M1131985103L']['data'])
lo=log(ims['M1131999331R']['data'])
offsets=[(0,0),(-1,0),(1,0),(0,1),(0,-1)]
rows=[]
for a1 in offsets:
 for a2 in offsets:
  z=np.roll(hi,a1,(0,1))-np.roll(lo,a2,(0,1))
  rows.append([*a1,*a2,np.median(z[bright])-np.median(z[dark])])
v=pd.DataFrame(rows,columns='y1 x1 y2 x2 contrast'.split())
v.to_csv(o/'same_day.csv',index=False)
print(v.contrast.iloc[0],v.contrast.min(),v.contrast.max())

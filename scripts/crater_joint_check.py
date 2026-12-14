"""Numerical covariance check, grid thresholds and C02 conditional sensitivity."""
from crater_joint import out,noise,measure,grids
import numpy as np
import rasterio
from pathlib import Path
import json,csv

rng = np.random.default_rng(12345)
a = noise(12,4,5000,rng)
for k in [1,5,11]:
    expected = 2.609*np.sqrt(2*(1-np.exp(-4*k/1564.38)))
    observed = (a[:,0,0]-a[:,k,0]).std()
    print(k,expected,observed)
    assert abs(observed/expected-1)<.05
root = Path('outputs/geometry')
case = json.loads((root/'nac_crater_pilot/C02.json').read_text())
D = case['diameter_m']
x,y = case['center_xy']
folder = Path('outputs/formal_abc_20261203/safety.P9e6PS/results/C')
with rasterio.open(folder/'dem_4m.tif') as src:
    i,j = src.index(x,y)
    window = rasterio.windows.Window(j-32,i-32,65,65)
    z = src.read(1,window=window).astype(float)
    col,row = (~src.window_transform(window))*(x,y)
with rasterio.open(folder/'gross_4m.tif') as src:
    z[src.read(1,window=window)!=0] = np.nan
center = np.array([[row-.5,col-.5]])
dy,dx = np.indices(z.shape)-center[0,:,None,None]
dist = 4*np.hypot(dx,dy)
ring = (dist>=64)&(dist<=80)&np.isfinite(z)
assert ring.sum()>100
design = np.stack([dy,dx,np.ones_like(dx)],axis=-1)
z -= design@np.linalg.lstsq(design[ring],z[ring],rcond=None)[0]
ref = measure(z[None],center,np.array([D/8]))
assert ref[2][0]
assert np.allclose(ref[:2],measure(z[None]+120,center,np.array([D/8]))[:2])
runs = []
for _ in range(20):
    perturbed = z+noise(65,4,25,rng)
    diam,dep,ok = measure(perturbed,np.repeat(center,25,axis=0),rng.uniform(.85,1.15,25)*D/8)
    runs.extend(np.c_[diam*4,dep,dep/(diam*4),ok])
runs = np.array(runs)
result = dict(reference=[ref[0][0]*4,ref[1][0],ref[1][0]/(ref[0][0]*4)],valid=int(runs[:,3].sum()),
              percentiles=np.percentile(runs[runs[:,3]>0,:3],[2.5,50,97.5],axis=0).tolist())
print(result)
(out/'C02_joint.json').write_text(json.dumps(result,indent=2))
if (out/'results.csv').exists():
    a = np.loadtxt(out/'results.csv',delimiter=',',skiprows=1)
    assert len(a)==176 and np.isfinite(a).all() and np.all(a[:,9]<=a[:,7])
    with (out/'thresholds.csv').open('w',newline='') as stream:
        w = csv.writer(stream,lineterminator='\n')
        w.writerow('ratio,power,offset_m,grid_m,point90_m,wilson90_m,all90_m'.split(','))
        for block in np.split(a,16):
            def threshold(k):
                ids = np.where(np.minimum.accumulate(block[::-1,k])[::-1]>=.90)[0]
                return int(block[ids[0],0]) if ids.size else 'NA'
            vals = [*block[0,2:5],block[0,1],*[threshold(k) for k in [7,8,9]]]
            w.writerow(vals)

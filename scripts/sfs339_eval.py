"""Evaluate completed runs without using third-image scores in reconstruction."""
import csv, re, json
import numpy as np
import rasterio
from scipy.ndimage import map_coordinates
from sfs339_registration import read, root
from sfs339_forward import forward
from sfs339_scan import cases, out
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt

base = read(root/'S1.tif')
with rasterio.open(root/'S1.tif') as src:
    inv = ~src.transform
points = []
with open('outputs/formal_abc_20261203/C-production.9Rhd2s/control_provenance.csv') as stream:
    for row in csv.DictReader(stream):
        col, line = inv*tuple(np.radians([float(row['longitude_deg'])-354.81,float(row['latitude_deg'])])*1737400)
        if .5<=col<=511.5 and .5<=line<=511.5:
            points.append([line-.5,col-.5,float(row['radius_m'])-1737400,row['orbit_id'],row['product_id']])
np.savetxt(root/'control_points.csv',points,fmt='%s',delimiter=',',header='row,col,height_m,orbit,product',comments='')
rr,cc,hh = np.array(points)[:,:3].astype(float).T


def rms(x):
    return np.sqrt(np.mean(x*x))


def score(prefix):
    p = str(prefix)
    stem = p+'-M1412863252LE_cal-'
    measured, simulated = [read(stem+k+'-intensity.tif') for k in ('meas','sim')]
    exposure = float(open(p+'-exposures.txt').read().split()[-1])
    gain = float((root/'check1-exposures.txt').read_text().split()[-1])/exposure
    return measured, simulated*gain


runs = []
for i, name in enumerate(['S1','S2-DEM-final','S3-DEM-final'],1):
    runs.append((name,root/(name+'.tif'),root/f'check{i}',None,None))
for w,s in cases:
    folder = out/f'w{w:g}_s{s:g}'
    if not (folder/'complete.json').exists():
        continue
    dem = folder/'run-DEM-final.tif'
    if not (folder/'third-exposures.txt').exists():
        forward(dem,folder/'third')
    runs.append((folder.name,dem,folder/'third',w,s))

pairs = [score(run[2]) for run in runs]
metrics = []
for (name,dem,prefix,w,s),(obs,pred) in zip(runs,pairs):
    z = read(dem)
    delta = (z-base)[16:-16,16:-16]
    blocks = delta.reshape(120,4,120,4)
    means = blocks.mean((1,3),keepdims=True)
    low, high = rms(means),rms(blocks-means)
    np.testing.assert_allclose(rms(delta)**2,low**2+high**2,atol=1e-12)
    err = map_coordinates(z,[rr,cc],order=1)-hh
    scores = []
    for dy in range(-4,5):
        for dx in range(-4,5):
            residual = obs[312+dy:424+dy,88+dx:424+dx]-pred[312:424,88:424]
            if not np.isfinite(residual).all():
                raise ValueError('masked holdout')
            scores.append(rms(residual))
    if not metrics:
        baseline = np.array(scores)
    row = dict(name=name,weight=w,smooth=s,block_m=low,within_m=high,
               control_n=len(err),control_bias_m=np.mean(err),control_rmse_m=rms(err),
               third_rmse=scores[40],better_shifts=int(np.sum(scores<baseline)))
    if w is not None:
        log = (dem.parent/'solve.log').read_text()
        row['termination'] = re.search(r'Termination:\s+(\w+)',log)[1]
        row['iteration'] = max(map(int,re.findall(r'^\s*(\d+)  [0-9.]+e[+-]',log,re.M)))
        errors = []
        for img in sorted(dem.parent.glob('run-*-final-meas-intensity.tif')):
            errors.append((read(img)-read(str(img).replace('meas-intensity','sim-intensity')))[16:-16,16:-16])
        assert len(errors)==2 and np.isfinite(errors).all()
        row['fit_rmse'] = rms(np.array(errors))
    metrics.append(row)
with (out/'metrics.csv').open('w',newline='') as f:
    writer = csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in metrics for k in r)),lineterminator='\n')
    writer.writeheader()
    writer.writerows(metrics)
if len(metrics)>3:
    fig,axes = plt.subplots(1,4,figsize=(15,4),layout='constrained')
    for s in (.04,.02):
        rows = sorted([r for r in metrics if r['smooth']==s],key=lambda r:r['weight'])
        for ax,k in zip(axes,['fit_rmse','block_m','within_m','third_rmse']):
            ax.semilogx([r['weight'] for r in rows],[r[k] for r in rows],'o-',label=f'smooth {s}')
            ax.set(xlabel='Initial DEM weight',title=k)
            ax.grid(alpha=.25)
    axes[0].legend()
    axes[1].axhline(.1,ls=':',color='gray')
    axes[3].axhline(metrics[0]['third_rmse'],ls=':',color='gray')
    fig.savefig(out/'tradeoff.png',dpi=150)

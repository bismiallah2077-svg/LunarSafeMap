"""Paired terrain-only and relative-albedo transfer diagnostics."""
import json
import numpy as np
from scipy.ndimage import map_coordinates
from sfs339_joint import root, out, read
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sl = np.s_[16:-16,16:-16]
r,c,h = np.loadtxt(root/'control_points.csv',delimiter=',',skiprows=1,usecols=(0,1,2)).T
base = read(root/'S1.tif')


def rms(a):
    return float(np.sqrt(np.mean(a*a)))


def exposure(mode):
    return float((out/(mode+'-right-exposures.txt')).read_text().split()[-1])


result = {}
fig,axes = plt.subplots(1,3,figsize=(13,4),layout='constrained')
for mode in ['base','fixed','floating']:
    z = base if mode=='base' else read(out/(mode+'-DEM-final.tif'))
    dz = (z-base)[sl]
    b = dz.reshape(120,4,120,4)
    low = b.mean(axis=(1,3),keepdims=True)
    residual = map_coordinates(z,[r,c],order=1)-h
    stem = mode+'-right-M1406995626LE_cal-'
    measured,sim = [read(out/(stem+k+'-intensity.tif'))[sl] for k in ('meas','sim')]
    sim = sim*exposure('base')/exposure(mode)
    row = dict(block_m=rms(low),within_m=rms(b-low),control_rmse_m=rms(residual),
               right_terrain_rmse=rms(measured-sim))
    if mode!='base':
        errors = []
        for path in sorted(out.glob(mode+'-*-final-meas-intensity.tif')):
            errors.append((read(path)-read(str(path).replace('meas-intensity','sim-intensity')))[sl])
        assert len(errors)==2
        row['fit_rmse'] = rms(np.array(errors))
        ax = axes[int(mode=='floating')]
        im = ax.imshow(dz,cmap='RdBu_r',vmin=-.5,vmax=.5)
        ax.set_title(mode+' | elevation update (m)')
        fig.colorbar(im,ax=ax,shrink=.7,extend='both')
    if mode=='floating':
        a = read(out/'floating-albedo-final.tif')[sl]
        row['relative_albedo_percentiles'] = np.percentile(a,[5,50,95]).tolist()
        row['right_with_albedo_rmse'] = rms(measured-sim*a)
        im = axes[2].imshow(a,cmap='gray',vmin=.7,vmax=1.3)
        axes[2].set_title('Relative albedo')
        fig.colorbar(im,ax=axes[2],shrink=.7,extend='both')
    result[mode] = row
report = json.dumps(result,indent=2,allow_nan=False)
print(report)
(out/'comparison.json').write_text(report+'\n')
fig.savefig(out/'comparison.png',dpi=140)

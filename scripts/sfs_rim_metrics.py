"""Interior metrics for the 339 east rim. Photometric scores use fit images."""
import json
from pathlib import Path
import numpy as np
import rasterio

out = Path('outputs/geometry/sfs339')


def read(name):
    with rasterio.open(out/name) as ds:
        return ds.read(1, masked=True).astype(float).filled(np.nan)


def rms(a):
    return float(np.sqrt(np.mean(a**2)))


def slope(a, step):
    gy, gx = np.gradient(a, step)
    margin = 16//step
    return float(np.percentile(np.degrees(np.arctan(np.hypot(gx, gy)))[margin:-margin,margin:-margin],90))


base = read('S0.tif')
interp = read('S1.tif')
results = {}
for key, name in [('S0','S0.tif'),('S1','S1.tif'),('S2','S2-DEM-final.tif'),('S3','S3-DEM-final.tif')]:
    z = read(name)
    if not np.isfinite(z).all():
        raise ValueError(name)
    low = z if key=='S0' else z.reshape(128,4,128,4).mean(axis=(1,3))
    results[key] = dict(slope_p90_deg=slope(z,4 if key=='S0' else 1),
                        slope_4m_p90_deg=slope(low,4),
                        rms_vs_S0_4m_m=rms((low-base)[4:-4,4:-4]))
    if key in ('S2','S3'):
        dz = (z-interp)[16:-16,16:-16]
        results[key].update(rms_update_m=rms(dz),p95_abs_update_m=float(np.percentile(abs(dz),95)))
        for img in sorted(out.glob(key+'-*-iter0-meas-intensity.tif')):
            prefix = img.name.split('-iter0')[0]
            errors = [read(prefix+suffix+'-meas-intensity.tif')-read(prefix+suffix+'-sim-intensity.tif')
                      for suffix in ('-iter0','-final')]
            good = np.isfinite(errors).all(axis=0)
            good[:16] = good[-16:] = False
            good[:,:16] = good[:,-16:] = False
            if not good.any():
                raise ValueError(prefix)
            results[key][prefix] = dict(count=int(good.sum()),fit_rmse=[rms(e[good]) for e in errors])
report = json.dumps(results, indent=2, allow_nan=False)
print(report)
(out/'metrics.json').write_text(report+'\n')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout='constrained')
updates = [read(f'S{i}-DEM-final.tif')-interp for i in (2, 3)]
lim = np.percentile(np.abs(updates), 99)
for ax, title, field in zip(axes, ['S1 elevation', 'S2 minus S1', 'S3 minus S1'],
                            [interp, *updates]):
    style = dict(cmap='terrain') if ax is axes[0] else dict(cmap='RdBu_r',vmin=-lim,vmax=lim)
    im = ax.imshow(field, extent=(0,512,0,512), **style)
    ax.set(title=title, xlabel='East (m)', ylabel='North (m)')
    fig.colorbar(im, ax=ax, orientation='horizontal', label='m')
fig.suptitle('Crater 339 | East rim | Fixed iteration pilot')
fig.savefig(out/'rim.png', dpi=160)

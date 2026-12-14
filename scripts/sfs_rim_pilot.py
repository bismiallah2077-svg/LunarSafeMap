"""Crater 339 east rim pilot. Run from repository root."""
from pathlib import Path
import os
import subprocess
import numpy as np
import rasterio as rio
from rasterio.windows import Window
from rasterio.enums import Resampling

out = Path('outputs/geometry/sfs339')
out.mkdir(parents=True, exist_ok=True)
asp = Path.home()/'miniconda3/envs/asp'
os.environ.update(ISISROOT=str(asp), ISISDATA=str(asp/'data'))
with rio.open('outputs/formal_abc_20261203/safety.P9e6PS/results/C/dem_4m.tif') as src:
    r, c = src.index(331, 303893)
    win = Window(c-64, r-64, 128, 128)
    for scale in (4, 1):
        n = 512//scale
        z = src.read(1, window=win, out_shape=(n,n), masked=True, resampling=Resampling.cubic)
        if z.mask.any() or not np.isfinite(z).all():
            raise ValueError('missing terrain')
        with rio.open(out/f'S{int(scale==1)}.tif','w',driver='GTiff',width=n,height=n,count=1,
                      dtype='float32',crs=src.crs,nodata=-32768,
                      transform=src.window_transform(win)*rio.Affine.scale(scale/4)) as dst:
            dst.write(z.astype('float32'),1)
images = ['data/interim/nac_pair/M1406988604LE_cal.cub','data/interim/nac_pair/M1406995626LE_cal.cub']
for idx in (2,3):
    cmd = [str(asp/'bin/sfs'), '-i',str(out/'S1.tif'),'-o',str(out/f'S{idx}'),'-n','5',
           '--threads','2','--crop-input-images','--smoothness-weight','0.04',
           '--initial-dem-constraint-weight','0.001','--bundle-adjust-prefix',
           'outputs/geometry/trn_c_ortho_directionfix_20261208/cameras/run',*images[:idx-1]]
    with (out/f'S{idx}.log').open('w') as log:
        subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)

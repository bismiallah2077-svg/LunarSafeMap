"""Freeze approximate local camera translation from northern S1 patches."""
from sfs339_registration import root
from sfs339_scan import asp
import os, subprocess, json, shutil
import numpy as np

third = 'data/raw/trn_independent/M1412863252LE_cal.cub'
prefix = root/'local'
env = dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'))


def forward(dem, dest, adjusted=True):
    cmd = [str(asp/'bin/sfs'),'-i',str(dem),'-o',str(dest),'--save-sim-intensity-only',
           '--save-meas-intensity-only','--crop-input-images','--threads','2']
    if adjusted:
        cmd += ['--bundle-adjust-prefix',str(prefix)]
    with open(str(dest)+'.log','w') as stream:
        subprocess.run(cmd+[third],env=env,check=True,stdout=stream,stderr=subprocess.STDOUT)


if __name__ == '__main__':
    from sfs339_registration import estimate
    forward(root/'S1.tif',root/'third',False)
    estimate()
    dx, dy = np.median(np.array(json.loads((root/'registration.json').read_text()))[:6,:2],axis=0)
    lon, lat = np.deg2rad(354.81)+328/1737400,303896/1737400
    east = np.array([-np.sin(lon),np.cos(lon),0])
    north = np.array([-np.sin(lat)*np.cos(lon),-np.sin(lat)*np.sin(lon),np.cos(lat)])
    delta = -dx*np.cos(lat)*east+dy*north
    (root/'local-M1412863252LE_cal.adjust').write_text(' '.join(map(str,delta))+'\n1 0 0 0\n')
    shutil.copyfile('outputs/geometry/trn_c_ortho_directionfix_20261208/cameras/run-M1406988604LE_cal.adjust',
                    root/'local-M1406988604LE_cal.adjust')
    for i, name in enumerate(['S1','S2-DEM-final','S3-DEM-final'],1):
        forward(root/(name+'.tif'), root/f'check{i}')
        if i == 1:
            estimate('check1')

"""Local subpixel registration, then paired exploratory cross-light solves."""
import json, shutil, subprocess
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
from sfs339_forward import root, asp, env, third
from sfs339_registration import read

out = root/'joint'
out.mkdir(exist_ok=True)
left = 'data/interim/nac_pair/M1406988604LE_cal.cub'
right = 'data/interim/nac_pair/M1406995626LE_cal.cub'


def offsets(prefix):
    def band(kind):
        a = read(str(prefix)+f'-M1412863252LE_cal-{kind}-intensity.tif')
        a = np.where(np.isfinite(a),a,np.nanmedian(a))
        return gaussian_filter(a,3)-gaussian_filter(a,15)
    obs,sim = band('meas'),band('sim')
    results = []
    for r in (88,200,312):
        for c in (88,200,312):
            y,x = np.mgrid[r:r+112,c:c+112]
            ref = sim[y,x].ravel()
            def loss(d):
                z = map_coordinates(obs,[y+d[1],x+d[0]],order=1)
                return 1-np.corrcoef(ref,z.ravel())[0,1]
            opt = minimize(loss,[0.,0.],method='Powell',bounds=[(-6,6)]*2)
            if not opt.success:
                raise RuntimeError(opt.message)
            results.append([*opt.x,1-opt.fun])
    return np.array(results)


def execute(cmd, dest):
    dest.with_suffix('.json').write_text(json.dumps(cmd,indent=2))
    with dest.with_suffix('.log').open('w') as log:
        subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)


def project(dem, dest, image):
    execute([str(asp/'bin/sfs'),'-i',str(dem),'-o',str(dest),'--bundle-adjust-prefix',
             str(out/'cam'),'--save-sim-intensity-only','--save-meas-intensity-only',
             '--threads','2',image],dest)


if __name__=='__main__':
    before = offsets(root/'check1')
    dx,dy = np.median(before[:6,:2],axis=0)
    lon,lat = np.deg2rad(354.81)+328/1737400,303896/1737400
    east = np.array([-np.sin(lon),np.cos(lon),0])
    north = np.array([-np.sin(lat)*np.cos(lon),-np.sin(lat)*np.sin(lon),np.cos(lat)])
    adj = 'M1412863252LE_cal.adjust'
    delta = np.loadtxt(root/('local-'+adj),max_rows=1)-dx*np.cos(lat)*east+dy*north
    (out/('cam-'+adj)).write_text(' '.join(map(str,delta))+'\n1 0 0 0\n')
    for image in [left,right]:
        name = Path(image).stem+'.adjust'
        shutil.copyfile('outputs/geometry/trn_c_ortho_directionfix_20261208/cameras/run-'+name,out/('cam-'+name))
    project(root/'S1.tif',out/'refined',third)
    after = offsets(out/'refined')
    report = dict(before=before.tolist(),after=after.tolist(),shift=[dx,dy])
    (out/'offsets.json').write_text(json.dumps(report,indent=2))
    print(after,flush=True)
    for mode in ['fixed','floating']:
        dest = out/mode
        cmd = [str(asp/'bin/sfs'),'-i',str(root/'S1.tif'),'-o',str(dest),
               '--threads','4','--use-approx-camera-models','--crop-input-images',
               '--bundle-adjust-prefix',str(out/'cam'),'-n','25',
               '--smoothness-weight','0.02','--initial-dem-constraint-weight','0.01']
        if mode=='floating':
            cmd += ['--float-albedo','--albedo-constraint-weight','0.01']
        execute(cmd+[left,third],dest)
        project(out/(mode+'-DEM-final.tif'),out/(mode+'-right'),right)
    project(root/'S1.tif',out/'base-right',right)

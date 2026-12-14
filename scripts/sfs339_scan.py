"""Fixed-input two-camera SfS parameter sweep, from repository root."""
from pathlib import Path
import os, subprocess, json
from concurrent.futures import ThreadPoolExecutor

out = Path('outputs/geometry/sfs339/scan')
asp = Path.home()/'miniconda3/envs/asp'
cases = [(w, s) for s in (.04, .02) for w in (.1, .01, 1., .001)]


def solve(pair):
    w, s = pair
    folder = out/f'w{w:g}_s{s:g}'
    folder.mkdir(parents=True, exist_ok=True)
    cmd = [str(asp/'bin/sfs'), '-i',str(out.parent/'S1.tif'),'-o',str(folder/'run'),
           '-n','25','--threads','2','--crop-input-images','--smoothness-weight',str(s),
           '--initial-dem-constraint-weight',str(w),'--bundle-adjust-prefix',
           'outputs/geometry/trn_c_ortho_directionfix_20261208/cameras/run',
           'data/interim/nac_pair/M1406988604LE_cal.cub','data/interim/nac_pair/M1406995626LE_cal.cub']
    done = folder/'complete.json'
    if done.exists() and json.loads(done.read_text()) == cmd and (folder/'run-DEM-final.tif').exists():
        return
    with (folder/'solve.log').open('w') as log:
        subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT,
                       env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data')))
    done.write_text(json.dumps(cmd))
    print(folder, flush=True)


if __name__ == '__main__':
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(solve,cases))

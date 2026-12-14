"""Project the local calibrated left NAC in the frozen C frame."""
import os, subprocess, json
from pathlib import Path
out = Path('outputs/geometry/crater_strip')
out.mkdir(exist_ok=True,parents=True)
asp = Path.home()/'miniconda3/envs/asp'
cmd = [str(asp/'bin/mapproject'),'--threads','4','--tr','1','--t_srs',
       '+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=354.81 +R=1737400 +units=m +no_defs',
       '--t_projwin','-5040','274980','5040','324060','--bundle-adjust-prefix',
       'outputs/geometry/trn_c_ortho_directionfix_20261208/cameras/run',
       'outputs/formal_abc_20261203/safety.P9e6PS/results/C/dem_4m.tif',
       'data/interim/nac_pair/M1406988604LE_cal.cub',str(out/'left.tif')]
(out/'command.json').write_text(json.dumps(cmd,indent=2))
with (out/'ortho.log').open('w') as log:
    subprocess.run(cmd,env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'),
                                PATH=str(asp/'bin')+':'+os.environ['PATH']),
                   stdout=log,stderr=subprocess.STDOUT,check=True)

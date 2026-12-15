from pathlib import Path
import os,sys,subprocess,shutil,concurrent.futures as cf,re
asp=Path.home()/'miniconda3/envs/asp'
env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'),PATH=str(asp/'bin')+':'+os.environ['PATH'],LC_ALL='C.UTF-8')
src=Path('data/interim/impact/MIDAS-20130911')
a=Path('outputs/geometry/impact_camera_04B2_v1')
ids=['M1119014742LE','M1149637354LE']
import rasterio as rio,numpy as np

b=Path('outputs/geometry/impact_asp_check_v1')
b.mkdir()
z=np.load(next(Path('data/raw/impact/05DE').glob('*SEPT*npz')))
v=z['data'][0].copy()
v[(v<-6000)|(v>6000)|~np.isfinite(v)]=-32768
x,y=np.radians([339.599-180,-17.167])*1737400
x*=np.cos(np.radians(-17))
crs='+proj=eqc +lat_ts=-17 +lon_0=180 +R=1737400 +units=m +no_defs'
T=rio.transform.from_origin(x-(float(z['x'])+.5)*5,y+(float(z['y'])+.5)*5,5,5)
with rio.open(b/'height.tif','w',driver='GTiff',width=v.shape[1],height=v.shape[0],count=1,transform=T,crs=crs,dtype='float32',nodata=-32768) as dst:dst.write(v,1)
def project(id):
 cmd=[str(asp/'bin/mapproject'),'--threads','3','--tr','1','--t_srs','+proj=stere +lat_0=-17.167 +lon_0=-20.401 +k=1 +R=1737400 +units=m +no_defs','--t_projwin','-1650','-1650','1650','1650',str(b/'height.tif'),str(src/(id+'_cal.cub')),str(b/(id+'.tif'))]
 log=b/(id+'.txt')
 with log.open('x') as f:
  print(cmd,file=f,flush=True)
  r=subprocess.run(cmd,env=env,stdout=f,stderr=subprocess.STDOUT)
 print(log.read_text()[-500:])
 r.check_returncode()
 if not r.returncode:
  with rio.open(b/(id+'.tif')) as ds:print(ds.shape,ds.transform,ds.read(1,masked=True).count())
with cf.ThreadPoolExecutor(2) as pool:list(pool.map(project,ids))
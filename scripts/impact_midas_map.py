from pathlib import Path
import os,sys,subprocess,shutil,concurrent.futures as cf,re
asp=Path.home()/'miniconda3/envs/asp'
env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'),PATH=str(asp/'bin')+':'+os.environ['PATH'],LC_ALL='C.UTF-8')
src=Path('data/interim/impact/MIDAS-20130911')
a=Path('outputs/geometry/impact_camera_04B2_v1')
ids=['M1119014742LE','M1149637354LE']
import rasterio as rio,numpy as np
b=Path('outputs/geometry/impact_midas_v1')
dem=asp/'data/base/dems/ldem_128ppd_Mar2011_clon180_radius_pad.cub'
with rio.open(dem) as ds:
 i,j=ds.index(*np.deg2rad([339.599-180,-17.167])*1737400)
 win=rio.windows.Window(j-30,i-30,61,61)
 z=ds.read(1,window=win).astype('f4')*.5
 print(z[30,30],flush=True)
 assert abs(z[30,30]+2284)<150
 with rio.open(b/'height.tif','w',driver='GTiff',width=61,height=61,count=1,transform=ds.window_transform(win),crs=ds.crs,dtype='float32',nodata=-32768) as dst:dst.write(z,1)
def project(id):
 cmd=[str(asp/'bin/mapproject'),'--threads','3','--tr','1','--t_srs','+proj=stere +lat_0=-17.167 +lon_0=-20.401 +k=1 +R=1737400 +units=m +no_defs','--t_projwin','-1650','-1650','1650','1650',str(b/'height.tif'),str(src/(id+'_cal.cub')),str(b/(id+'.tif'))]
 log=b/(id+'.txt')
 with log.open('x') as f:
  print(cmd,file=f,flush=True)
  r=subprocess.run(cmd,env=env,stdout=f,stderr=subprocess.STDOUT)
 print(log.read_text()[-500:])
 if not r.returncode:
  with rio.open(b/(id+'.tif')) as ds:print(ds.shape,ds.transform,ds.read(1,masked=True).count())
with cf.ThreadPoolExecutor(2) as pool:list(pool.map(project,ids))
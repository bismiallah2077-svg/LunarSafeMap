from pathlib import Path
import requests,re,shutil,os,subprocess,concurrent.futures as cf
r=Path('data/raw/impact/mc10b')
src=Path('data/interim/impact/mc10c')
b=Path('outputs/geometry/impact_mc10d_v1')
for folder in (src,b):folder.mkdir(exist_ok=True)
asp=Path.home()/'miniconda3/envs/asp'
env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'),PATH=str(asp/'bin')+':'+os.environ['PATH'],LC_ALL='C.UTF-8')
ids=[i+j+'E' for i in ['M1243223980','M1521345601'] for j in 'RL']
def call(i,k,cmd):
 p=b/(i+k+'.log')
 with p.open('a') as fp:
  print(*cmd,file=fp,flush=True)
  ret=subprocess.run(cmd,env=env,stdout=fp,stderr=subprocess.STDOUT,timeout=1500)
 if ret.returncode:print(i,k,p.read_text()[-400:],flush=True)
 return ret.returncode==0
import rasterio as rio,numpy as np
with rio.open(asp/'data/base/dems/ldem_128ppd_Mar2011_clon180_radius_pad.cub') as ds:
 i,j=ds.index(*np.deg2rad([67.1765-180,1.3536])*1737400)
 win=rio.windows.Window(j-32,i-32,65,65)
 z=ds.read(1,window=win).astype('f4')*.5
 print(z[32,32],flush=True)
 if not (b/'height.tif').exists():
  with rio.open(b/'height.tif','w',driver='GTiff',width=65,height=65,count=1,transform=ds.window_transform(win),crs=ds.crs,dtype='float32',nodata=-32768) as dst:dst.write(z,1)
def project(i):
 cal=src/(i+'_cal.cub')
 if not cal.exists() and not call(i,'cal',['lronaccal','from='+str(src/(i+'.cub')),'to='+str(cal)]):return
 return call(i,'map',['mapproject_single','--threads','3','--tr','3','--t_srs','+proj=stere +lat_0=1.3536 +lon_0=67.1765 +k=1 +R=1737400 +units=m +no_defs','--t_projwin','-4200','-4200','4200','4200',str(b/'height.tif'),str(cal),str(b/(i+'_wide.tif'))])

with cf.ThreadPoolExecutor(4) as ex:print(list(ex.map(project,[i for i in ids if not (b/(i+'_wide.tif')).exists()])))
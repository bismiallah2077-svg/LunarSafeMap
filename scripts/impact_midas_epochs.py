from pathlib import Path
import re,concurrent.futures as cf,json,sys,subprocess
b=Path('outputs/geometry/impact_midas_05C_v1')
ode='https://oderest.rsl.wustl.edu/live2/?query=product&target=moon&ihid=LRO&iid=LROC&minlat=-17.168&maxlat=-17.166&westernlon=339.598&easternlon=339.600&results=copmf&output=JSON'
import numpy as np,cv2 as cv,rasterio as rio,csv
cv.setNumThreads(3)
src=b.parent/'impact_midas_v1'
root=Path('data/raw/impact/MIDAS-20130911/05C')
with rio.open(src/'aligned.tif') as ds:
 before,after=ds.read([1,2])
cx,cy=1618.92273,1597.42934
def load_img(f):
 pre=f.name.startswith('M124')
 raw=np.fromfile(f,dtype='<i2').reshape(-1,5064)
 img=raw.astype('f4')/32767
 print(f.name,np.percentile(img[::100],[5,50,95]),flush=True)
 scale=.503 if pre else .893
 return cv.resize(img,None,fx=scale,fy=scale,interpolation=cv.INTER_AREA)

from scipy.ndimage import gaussian_filter as blur
import hashlib
out=b/sys.argv[1] if len(sys.argv)>1 else b/'run01'
out.mkdir()
def save(name,rows):
 with (out/name).open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
P=json.loads((b/'metadata.json').read_text())['ODEResults']['Products']['Product']
fields=['LabelFileName','Observation_time','Incidence_angle','Emission_angle','Phase_angle','Map_resolution','Footprint_geometry','LabelURL']
save('inventory.csv',[{k:p.get(k) for k in fields} for p in P])
for p in P:
 if p['LabelFileName'][:11] in ['M1417641871','M124707982R','M1119014742','M1149637354']:
  print([s[-520:] for s in p['ODE_notes']['ODE_note'] if 'NAC/' in s])
# Frozen approximate seeds from the initial SIFT/FLANN fit, in resized strip coordinates
seeds=[('2010','M124707982RC_18000_28672.bin',1,[[-1.044012,.0095266,2546.58],[-.008835,-.916923,4255.39]]),
       ('2022','M1417641871LC_22800_29600.bin',-1,[[-1.011561,-.083969,3886.556],[.086172,-.953603,4478.78]])]
def hp(im):
 z=np.log(np.clip(np.nan_to_num(im,nan=.06),.02,.2))
 return blur(z,1.6)-blur(z,7)
def design(x,y):
 x=(x-cx)/1000;y=(y-cy)/1000
 return [np.ones_like(x),x,y,x*x,x*y,y*y]
def peak(a,c):
 r=cv.matchTemplate(c,a,cv.TM_CCOEFF_NORMED)
 i,j=np.unravel_index(r.argmax(),r.shape)
 if i*j==0 or max(i,j)==24:return 0,0,0
 def off(x,y,z):return .5*(x-z)/(x+z-2*y)
 return j-12+off(*r[i,j-1:j+2]),i-12+off(*r[i-1:i+2,j]),r[i,j]
def warp(im,h,coef=None):
 y,x=np.indices(before.shape,dtype='f4')
 if coef is not None:
  dx,dy=[sum(s*t for s,t in zip(design(x,y),k)) for k in coef.T]
  x+=dx;y+=dy
 u,v=[i*x+j*y+k for i,j,k in h]
 return cv.remap(im,u.astype('f4'),v.astype('f4'),cv.INTER_LINEAR,borderMode=cv.BORDER_CONSTANT,borderValue=np.nan)
def register(year,file,flip,h):
 im=load_img(root/file)[:,::flip].copy()
 z=warp(im,h)
 A=hp(before);B=hp(z)
 ties=[]
 for iy,i in enumerate(range(260,3080,150)):
  for jx,j in enumerate(range(260,3080,150)):
   if not np.isfinite(z[i-95:i+95,j-95:j+95]).all():continue
   if np.hypot(i-cy,j-cx)<240:continue
   dx,dy,rho=peak(A[i-60:i+60,j-60:j+60],B[i-72:i+72,j-72:j+72])
   ties.append([j,i,(iy+jx)%2,dx,dy,rho])
 t=np.asarray(ties)
 M=np.array(design(t[:,0],t[:,1])).T
 fit=(t[:,2]==0)&(t[:,5]>.45)
 check=(t[:,2]==1)&(t[:,5]>.45)
 for _ in range(5):
  co=np.linalg.lstsq(M[fit],t[fit,3:5],rcond=None)[0]
  err=np.linalg.norm(M@co-t[:,3:5],axis=1)
  fit &= err<max(1,3*np.median(err[fit]))
 co=np.linalg.lstsq(M[fit],t[fit,3:5],rcond=None)[0]
 err=np.linalg.norm(M@co-t[:,3:5],axis=1)
 local=check&(np.hypot(t[:,0]-cx,t[:,1]-cy)<800)
 print(year,len(t),fit.sum(),check.sum(),local.sum(),np.percentile(err[check],[50,90]),np.percentile(err[local],[50,90]),np.median(t[check,5]),flush=True)
 save(year+'_ties.csv',[dict(x=q[0],y=q[1],split=q[2],dx=q[3],dy=q[4],rho=q[5],fit=int(fit[k]),check=int(check[k]),error=err[k]) for k,q in enumerate(t)])
 np.savetxt(out/(year+'_model.txt'),co)
 assert fit.sum()>=30 and local.sum()>=10 and np.percentile(err[local],90)<3
 return warp(im,h,co)
ims={'2013':before,'2014':after}
for seed in seeds:ims[seed[0]]=register(*seed)
y,x=np.indices(before.shape,dtype=float);x-=cx;y-=cy
r=np.hypot(x,y)
valid=np.logical_and.reduce([np.isfinite(z)&(z>.001)&(z<1) for z in ims.values()])
limit=float(r[~valid].min())
print('fully covered radius',limit,flush=True)
assert limit>790
sl=np.s_[797:2398,819:2420]
with rio.open(src/'aligned.tif') as ds:
 prof=ds.profile
 prof.update(width=1601,height=1601,transform=ds.window_transform(rio.windows.Window(819,797,1601,1601)))
with rio.open(out/'stack.tif','w',**prof) as d:
 for k,yr in enumerate(sorted(ims),1):
  d.write(ims[yr][sl],k);d.set_band_description(k,yr)
with (out/'hashes.txt').open('x') as f:
 for a in [Path(__file__),src/'aligned.tif',b/'metadata.json',*[root/s[1] for s in seeds]]:
  with a.open('rb') as fd:print(hashlib.file_digest(fd,'sha256').hexdigest(),a,file=f)

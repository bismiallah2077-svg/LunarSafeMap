from pathlib import Path
import requests,re,concurrent.futures as cf,json,sys,subprocess
b=Path('outputs/geometry/impact_05DE_v1')
raw=Path('data/raw/impact/05DE')
site='https://data.lroc.im-ldi.com'

keys=['NAC_DTM_SEPTIMPACT_E172S3396','NAC_PHO_E207N3357_M183689789L','NAC_PHO_E207N3357_M1129645568L']
import numpy as np
from scipy.ndimage import gaussian_filter as gf,uniform_filter,map_coordinates
import csv
def load(k):
 a=np.load(raw/(k+'.npz'))
 return a['data'],float(a['x']),float(a['y'])
def save(name,rows):
 with (b/name).open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
id='M1129645568LC'
u=(raw/(id+'.txt')).read_text().splitlines()[0]
f=raw/'M1129645568LC_23000_29000.bin'
if not f.exists():
 lo=5064+10128*23000;end=lo+10128*6000-1
 r=requests.get(u,headers={'Range':f'bytes={lo}-{end}'},timeout=100)
 assert r.status_code==206 and len(r.content)==10128*6000 and r.headers['Content-Range'].startswith(f'bytes {lo}-{end}/')
 f.write_bytes(r.content)
import cv2 as cv
im=np.fromfile(f,dtype='<i2').reshape(6000,5064).astype('f4')/32767
P=load(keys[2])[0][0]
def sift(a):
 g=np.log(np.clip(a,.015,.08))
 v=np.uint8(np.clip(127+600*(g-gf(g,6)),0,255))
 k,d=cv.SIFT_create(8000).detectAndCompute(v,None)
 return np.float32([s.pt for s in k]),d
a,ad=sift(P)
for flip in [1]:
 scale=1.14/5
 z=cv.resize(im[:,::flip],None,fx=scale,fy=scale,interpolation=cv.INTER_AREA)
 d,dd=sift(z)
 pairs=[(i.queryIdx,i.trainIdx) for i,j in cv.BFMatcher().knnMatch(ad,dd,k=2) if i.distance<.82*j.distance]
 i,j=np.array(pairs).T
 h,k=cv.estimateAffine2D(a[i],d[j],ransacReprojThreshold=2)
 print(flip,len(i),k.sum(),h,flush=True)
 if k.sum()>20:
  u2,v2=h@[1346,452,1];xx,yy=(np.array([u2,v2])+.5)/scale-.5
  print(xx,yy)
  patch=im[:,::flip][round(yy)-55:round(yy)+55,round(xx)-55:round(xx)+55]
  from PIL import Image,ImageDraw
  lo,hi=np.percentile(patch,[.5,99.8])
  pic=Image.fromarray(np.uint8(np.clip((patch-lo)*255/(hi-lo),0,255))).resize((880,880),0).convert("RGB")
  dr=ImageDraw.Draw(pic)
  for v in range(0,110,5):
   for u3 in range(0,110,5):dr.point((8*u3+4,8*v+4),fill='cyan')
  pic.save(b/'march_primary.png')
  np.savez(b/'primary.npz',h=h,xy=[xx,yy],patch=patch,flip=flip,n=k.sum())

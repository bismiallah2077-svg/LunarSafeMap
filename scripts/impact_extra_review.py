from pathlib import Path
import cv2 as cv,numpy as np,pandas as pd,sys
o=Path('outputs/geometry/impact_extra_v1')
tiles=[]; rows=[]
for p in sorted(o.glob('pair*.npz')):
 i=int(p.stem[4:])
 z=np.load(p);a,b=z['a'],z['b'];good=z['good']
 w=np.log(np.maximum(b,1).astype('f')/np.maximum(a,1))
 w-=np.median(w[good>0])
 t=cv.blur(np.minimum(abs(w),.6),(15,15))
 y,x=np.ogrid[-1500:1500,-1500:1500]
 t[(x*x+y*y>400**2)|(cv.erode(good,np.ones((25,25),'uint8'))==0)]=0
 strip=[]
 for k in range(3):
  j,l=np.unravel_index(t.argmax(),t.shape)
  if t[j,l]==0:break
  rows.append([i,k,l,j,t[j,l]])
  sl=np.s_[j-50:j+50,l-50:l+50]
  imgs=[]
  for im in (a[sl],b[sl]):
   lo,hi=np.percentile(im,[1,99])
   imgs.append(np.clip((im.astype('f')-lo)*255/(hi-lo+1),0,255))
  strip.extend(imgs+[np.clip(128+w[sl]*400,0,255)])
  t[j-45:j+46,l-45:l+46]=0
 if len(strip)==9:
  tile=np.hstack(strip).astype('uint8')
  cv.putText(tile,str(i),(2,16),0,.5,255,2)
  tiles.append(tile)
pd.DataFrame(rows,columns='record rank x y score'.split()).to_csv(o/('peaks'+sys.argv[1]+'.csv'),index=False)
cv.imwrite(str(o/('review'+sys.argv[1]+'.png')),np.vstack(tiles))
print([r[:4] for r in rows if r[1]==0])
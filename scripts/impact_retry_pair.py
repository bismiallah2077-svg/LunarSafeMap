from pathlib import Path
import cv2 as cv,numpy as np
base=Path('outputs/geometry')
o=base/'impact_extra_v1'
tiles=[]
for i in [59,62]:
 z=np.load((o if i==62 else base/'impact_06C_v1')/f'pair{i}.npz')
 a,b=z['a'],z['b']
 def hp(x):
  t=np.log(np.maximum(x.astype('f'),1))
  return cv.GaussianBlur(t,(0,0),1.5)-cv.GaussianBlur(t,(0,0),14)
 aa,bb=map(hp,(a,b))
 diff=bb-aa
 score=cv.blur(np.minimum(.5,abs(diff)),(13,13))/(.015+cv.blur(abs(aa),(21,21)))
 score[(cv.blur(z['good'].astype('f'),(45,45))<.94)]=0
 score[:900]=score[2100:]=0
 score[:,:900]=score[:,2100:]=0
 for k in range(6):
  y,x=np.unravel_index(score.argmax(),score.shape)
  print(i,x,y,score[y,x])
  sl=np.s_[y-45:y+45,x-45:x+45]
  t=np.hstack([cv.normalize(im[sl],None,0,255,cv.NORM_MINMAX) for im in [a,b,diff]])
  tiles.append(t)
  score[y-40:y+41,x-40:x+41]=0
cv.imwrite(str(o/'retry.png'),np.vstack(tiles).astype('uint8'))
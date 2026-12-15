from pathlib import Path
import numpy as np,cv2 as cv
o=Path('outputs/geometry/impact_06C_v1')
z=np.load(o/'pair59.npz')
a,b=z['a'],z['b']
v=np.log(np.maximum(b,1).astype('f')/np.maximum(a,1))
v-=np.median(v[z['good']>0])
s=cv.blur(np.minimum(.5,abs(v)),(19,19))
s[cv.blur(z['good'].astype('f'),(35,35))<.8]=0
s[:850]=s[2150:]=0
s[:,:850]=s[:,2150:]=0
t=[]
for k in range(6):
 y,x=np.unravel_index(s.argmax(),s.shape)
 print(x,y,s[y,x])
 sl=np.s_[y-65:y+65,x-65:x+65]
 t.append(np.hstack([np.clip(i[sl].astype('f')*120/np.median(i[sl]),0,255) for i in [a,b]]+[np.clip(128+v[sl]*350,0,255)]))
 s[y-60:y+60,x-60:x+60]=0
cv.imwrite(str(o/'wide.png'),np.vstack(t).astype('uint8'))
print((o/'peaks.csv').read_text()[:950])
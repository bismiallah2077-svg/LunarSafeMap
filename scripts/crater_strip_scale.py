"""Re-fit each terrain proposal at four supports over all native grid phases."""
from crater_strip_scan import terrain,out
from crater_joint import measure
import numpy as np
import csv

z,t=terrain()
with (out/'scales.csv').open('w',newline='') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow('id,grid,phases,valid,D,depth,ratio,min_ratio,max_ratio'.split(','))
    for q in csv.DictReader((out/'terrain.csv').open()):
        col,row=(~t)*(float(q['x']),float(q['y']))
        radius=float(q['D'])/8
        m=int(np.ceil(radius*1.9))+12
        i,j=int(row)-m,int(col)-m
        a=z[i:i+2*m,j:j+2*m].astype(float)
        if a.shape!=(2*m,2*m):
            continue
        y,x=np.indices(a.shape)+.5
        y-=row-i
        x-=col-j
        d=np.hypot(y,x)/radius
        mask=(d>=1.27)&(d<=1.59)&np.isfinite(a)
        if mask.sum()<20:
            continue
        design=np.stack((x,y,np.ones_like(x)),axis=2)
        a-=design@np.linalg.lstsq(design[mask],a[mask],rcond=None)[0]
        for k in (1,2,3,5):
            tiles,centers=[],[]
            n=(2*m-k+1)//k
            for u in range(k):
                for v in range(k):
                    tiles.append(a[u:u+n*k,v:v+n*k].reshape(n,k,n,k).mean((1,3)))
                    centers.append([(row-i-u)/k-.5,(col-j-v)/k-.5])
            diam,depth,ok=measure(np.array(tiles),np.array(centers),np.full(k*k,radius/k))
            D=diam[ok]*4*k
            ratio=depth[ok]/D
            metrics=[np.median(D),np.median(depth[ok]),np.median(ratio),ratio.min(),ratio.max()] if ok.any() else ['']*5
            writer.writerow([q['id'],4*k,k*k,ok.sum(),*metrics])

from pathlib import Path
import csv,sys
import rasterio as rio
import numpy as np
from scipy.ndimage import gaussian_filter as smooth
run=Path("outputs/geometry/impact_midas_05C_v1")/(sys.argv[1] if len(sys.argv)>1 else 'run01')
with rio.open(run/'stack.tif') as ds:
    L=np.log(np.clip(np.nan_to_num(ds.read(),nan=.06),.001,1))
y,x=np.indices(L.shape[1:],dtype=float)
r=np.hypot(x-799.92273,y-800.42934)
rows=[]
for s in [15,30,60]:
    H=np.array([smooth(a,3)-smooth(a,s) for a in L])
    for inner,outer in [(100,300),(300,600),(650,760)]:
        sel=(r>=inner)&(r<outer)
        A,B,C,D=H[:,sel].astype('f8')
        def corr(u,v):return np.corrcoef(u,v)[0,1]
        row=dict(scale=s,inner=inner,outer=outer,n=len(A),cross=corr(C-B,D-A),control=corr(B-A,D-C),other_cross=corr(C-A,D-B))
        rows.append(row)
        print(s,inner,*[round(row[k],3) for k in ['cross','control','other_cross']])
with (run/'metrics/spatial.csv').open('x') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

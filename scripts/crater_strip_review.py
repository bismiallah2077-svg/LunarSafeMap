"""Rank terrain proposals by left NAC shading. Review the resulting contact sheets."""
from crater_strip_scan import out
import rasterio, csv
from rasterio.enums import Resampling
from rasterio.windows import from_bounds
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

edges=[40,80,160,320,640]
y,x=np.mgrid[-71.5:72,-71.5:72]/48
r=np.hypot(x,y)
inside=r<1
template=-x*np.exp(-r*r*.6)*(r<.97)
rows=[]
with rasterio.open(out/'left.tif') as src:
    def crop(q):
        a,b,k=q['x'],q['y'],q['D']*.75
        win=from_bounds(a-k,b-k,a+k,b+k,src.transform)
        return src.read(1,window=win,masked=True,out_shape=(144,144),
                        resampling=Resampling.bilinear).filled(np.nan)
    for row in csv.DictReader((out/'terrain.csv').open()):
        q={k:float(v) for k,v in row.items()}
        q['id']=int(q['id'])
        a=crop(q)
        if not np.isfinite(a).all() or a.std()==0:
            continue
        v=np.clip(a,*np.percentile(a,[2,98]))
        score=np.corrcoef(v.ravel(),template.ravel())[0,1]
        if not np.isfinite(score):
            continue
        q['corr']=score
        rows.append(q)
    rows.sort(key=lambda q:-q['corr'])
    with (out/'review.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    for lo,hi in zip(edges,edges[1:]):
        group=[q for q in rows if lo<=q['D']<hi]
        print(lo,len(group),sum(q['corr']>.4 for q in group))
        if not group:
            continue
        fig,axes=plt.subplots(6,6,figsize=(12,13))
        for ax in axes.flat:
            ax.axis('off')
        for q,ax in zip(group,axes.flat):
            a=crop(q)
            ax.imshow(a,cmap='gray',vmin=np.percentile(a,1),vmax=np.percentile(a,99))
            ax.add_patch(Circle((71.5,71.5),48,fill=False,color='cyan',lw=.65))
            ax.set_title(f"{q['id']}   {q['D']:.0f}m   {q['corr']:.2f}",fontsize=9)
        fig.tight_layout(pad=.4)
        fig.savefig(out/f'group{lo}.png',dpi=90)
        plt.close(fig)

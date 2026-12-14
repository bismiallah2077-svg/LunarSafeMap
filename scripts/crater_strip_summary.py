"""Frozen visual selection on the 4 m terrain proposal overlays, before scale scores."""
from crater_strip_scan import out
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

selected = {
40:[61,17,96,106,27,10,59,6,22,18,49,93,136,1,85,8,28,63,21,12,95,142,71,46,124,180,44,86,170,5,197,198],
80:[7,51,37,58,35,40,20,75,121,110,80,158,54,69,3,30,41,55,167,83,128,105,73,56,140],
160:[32,2,78,329,138,36,19,144,330,345,16,47,190],
320:[]}
review={int(q['id']):q for q in csv.DictReader((out/'review.csv').open())}
scores={(int(q['id']),int(q['grid'])):q for q in csv.DictReader((out/'scales.csv').open())}
rows=[]
for lo,ids in selected.items():
    for i in ids:
        q=review[i]
        assert lo<=float(q['D'])<2*lo
        for g in [4,8,12,20]:
            a=scores[i,g]
            b=scores[i,4]
            ok=int(a['valid'])>.5*int(a['phases']) and int(b['valid'])==1
            change=float(a['ratio'])/float(b['ratio'])-1 if ok else np.nan
            rows.append([i,lo,q['x'],q['y'],q['D'],q['corr'],g,a['valid'],a['phases'],
                         a['D'],a['depth'],a['ratio'],change])
with (out/'paired.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('id,bin,x,y,seed_D,corr,g,valid,phases,D,depth,ratio,relative_change'.split(','))
    w.writerows(rows)
a=np.array([[r[1],r[6],r[-1]] for r in rows])
a=a[np.repeat(np.isfinite(a[::4,2]),4)]
common=a[:,-1].reshape(-1,4)
print('complete cases',np.median(common[np.isfinite(common).all(axis=1)],axis=0))
fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for lo in [40,80,160,0]:
    data=a[a[:,0]==lo] if lo else a
    for g in [4,8,12,20]:
        v=data[data[:,1]==g,-1]
        n=np.isfinite(v).sum()
        print(lo,g,len(v),n,round(np.nanmedian(v)*100,1),sum(abs(v)<=.1))
    if lo:
        v=data[:,-1].reshape(-1,4)
        for ax,values in zip(axes,[100*np.nanmedian(v,axis=0),100*(abs(v)<=.1).mean(axis=0)]):
            ax.plot([4,8,12,20],values,'o-',label=f'{lo}-{2*lo} m')
for ax,title in zip(axes,['Median d/D change vs 4 m (%)','Within 10% of 4 m, failures included (%)']):
    ax.set(title=title,xlabel='Grid spacing (m)',xticks=[4,8,12,20])
    ax.grid(alpha=.25)
    ax.legend()
fig.savefig(out/'scale.png',dpi=150)

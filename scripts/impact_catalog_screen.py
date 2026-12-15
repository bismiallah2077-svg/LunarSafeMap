# Source https://pds.lroc.im-ldi.com/data/LRO-L-LROC-5-RDR-V1.0/LROLRC_2001/EXTRAS/SHAPEFILE/GLOBAL_NEW_CRATERS/GLOBAL_NEW_CRATERS_180.ZIP
import zipfile,struct
from pathlib import Path
z=zipfile.ZipFile('data/raw/impact/06A/catalog.zip')
b=z.read(z.namelist()[0])
n,h,r=struct.unpack_from('<IHH',b,4)
fields=[(b[i:i+11].split(bytes(1))[0].decode().lower(),b[i+16]) for i in range(32,h-1,32)]
import pandas as pd
assert r==1+sum(x[1] for x in fields)
rows=[]
for i in range(n):
 j=h+i*r
 assert b[j]==32
 j+=1
 row={}
 for key,w in fields:
  v=b[j:j+w].decode().strip()
  row[key]=v if key.endswith('img') else float(v)
  j+=w
 rows.append(row)
d=pd.DataFrame(rows)
import sys, hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(sys.argv[1])
d.insert(0,'record',d.index+1)
assert d[['lat','lon']].duplicated().sum()==0 and d.diam_m.gt(0).all()
old=False
for lat,lon in [(20.7135,-24.3302),(-17.167,-20.401)]:
 old=old|((d.lat-lat).abs()<.1)&((d.lon-lon).abs()<.1)
valid=(d.before_img!=d.after_img)
for k in ['before_img','after_img']:
 valid &= d[k].str.fullmatch(r'M[0-9]{9,10}[LR]')
d['prior_box']=old
d['pair_format']=valid
d['band']=pd.cut(d.diam_m,[0,5,8,12,float('inf')],right=False,labels=['<5','5-<8','8-<12','12+'])
pool=d[valid & ~old & (d.diam_m>=5)].sort_values('record')
q=pool.sample(frac=1,random_state=614).groupby('band',observed=True).head(5).sort_values('band')
assert q.record.is_unique and q.diam_m.min()>=5
counts=pd.DataFrame({k:x.band.value_counts(sort=False) for k,x in [('catalog',d),('pool',pool),('queue',q)]})
print(counts, d.diam_m.min(),old.sum(),valid.sum(),len(q),q.before_img.nunique(),q.after_img.nunique())
out.mkdir(parents=True,exist_ok=False)
for name,x in [('audit',d),('queue',q),('counts',counts.reset_index())]:
 x.to_csv(out/(name+'.csv'),index=False)
ax=counts.plot.bar(rot=0,color=['#26445b','#23887e','#e79836'],figsize=(8,4))
for bars in ax.containers: ax.bar_label(bars)
ax.set(xlabel='Catalog diameter (m)',ylabel='Craters',title='LROC new craters | Metadata screening only',ylim=(0,counts.max().max()*1.2))
plt.tight_layout()
plt.savefig(out/'bands.png',dpi=160)
(out/'source.txt').write_text('https://pds.lroc.im-ldi.com/data/LRO-L-LROC-5-RDR-V1.0/LROLRC_2001/EXTRAS/SHAPEFILE/GLOBAL_NEW_CRATERS/GLOBAL_NEW_CRATERS_180.ZIP\n'+hashlib.sha256(Path(z.filename).read_bytes()).hexdigest())

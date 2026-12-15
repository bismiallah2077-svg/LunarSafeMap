from pathlib import Path
import sys,csv,itertools
import numpy as np
import rasterio as rio
from scipy.ndimage import gaussian_filter
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager
base=Path("outputs/geometry/impact_midas_05C_v1")
run=base/sys.argv[1] if len(sys.argv)>1 else base/'run01'
out=run/'metrics'
out.mkdir()
with rio.open(run/'stack.tif') as ds:
 stack=ds.read()
 years=ds.descriptions
assert years==('2010','2013','2014','2022')
y,x=np.indices(stack.shape[1:],dtype=float)
x-=799.92273;y-=800.42934
r=np.hypot(x,y)
az=np.degrees(np.arctan2(x,-y))%360
assert np.isfinite(stack[:,r<790]).all()
def save(n,rows):
 with (out/n).open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
pairs=[(0,1),(1,2),(0,3),(2,3),(0,2),(1,3)]
regions={s:((az-s+22.5)%360<45)&(r>=15.115)&(r<600) for s in range(0,360,45)}
logs=np.log(np.clip(np.nan_to_num(stack,nan=.06),.001,1))
main=[];checks=[];profiles=[];maps=[]
for i,j in pairs:
 pair=years[i]+'-'+years[j]
 for sigma in [3,2,5]:
  g=gaussian_filter(logs[j]-logs[i],sigma)
  for lo,hi in [(650,760),(620,710),(680,760)]:
   bg=(r>=lo)&(r<hi)
   v=g-np.median(g[bg])
   t=np.percentile(abs(v[bg]),99)
   W,E=[v[regions[k]] for k in [270,90]]
   d=dict(pair=pair,sigma=sigma,bg_min=lo,bg_max=hi,bg_n=int(bg.sum()),threshold=t,west=np.abs(W).mean(),east=np.abs(E).mean(),ratio=np.abs(W).mean()/np.abs(E).mean(),signed_gap=W.mean()-E.mean(),west_fraction=(abs(W)>t).mean(),east_fraction=(abs(E)>t).mean())
   checks.append(d)
   if (sigma,lo)==(3,650):
    print(pair,*[round(float(d[k]),5) for k in ['west','east','ratio','signed_gap','west_fraction','east_fraction','threshold']],flush=True)
    maps.append(v)
    for k,sel in regions.items():
     z=v[sel]
     main.append(dict(pair=pair,az=k,n=z.size,mean_abs=abs(z).mean(),mean_signed=z.mean(),p95=np.percentile(abs(z),95),fraction=(abs(z)>t).mean()))
    for low in range(0,600,25):
     ann=(r>=low)&(r<low+25)
     z0,z1=[v[ann&regions[k]] for k in [270,90]]
     profiles.append(dict(pair=pair,lo=low,west_abs=abs(z0).mean(),east_abs=abs(z1).mean(),gap=z0.mean()-z1.mean()))
 a=[p for p in checks if p['pair']==pair]
 print('range',min(p['ratio'] for p in a),max(p['ratio'] for p in a))
save('directions.csv',main);save('checks.csv',checks);save('profiles.csv',profiles)
print('bg n',checks[0]['bg_n'],main[2]['n'],main[6]['n'])
for k in [0,1,2,3,4,5]:
 for low,hi in [(15.115,100),(100,300),(300,600)]:
  gap=[maps[k][regions[s]&(r>=low)&(r<hi)].mean() for s in [270,90]]
  print(k,low,round(float(gap[0]-gap[1]),5),end=' / ')
 print()
assert np.allclose([checks[i*9]['signed_gap'] for i in [2]],[sum(checks[k*9]['signed_gap'] for k in [0,1,3])],atol=1e-6)
f='/mnt/c/Windows/Fonts/msyh.ttc'
font_manager.fontManager.addfont(f)
mpl.rcParams.update({'font.family':font_manager.FontProperties(fname=f).get_name(),'axes.unicode_minus':False,'font.size':11})
fig=plt.figure(figsize=(15,8),facecolor='#f6f8fa')
fig.text(.04,.92,'2013 年 9 月撞击前后，西侧的亮度变化能否复现？',fontsize=21,color='#183749')
fig.text(.04,.866,'同一坑心，北向上。圆圈半径 600 m。红色为增亮，蓝色为变暗。四幅图均使用相同色标。')
for k,label in enumerate(['撞击前对照','原跨期影像','新增跨期影像','撞击后对照']):
 ax=fig.add_axes([.035+.24*k,.43,.222,.36])
 im=ax.imshow(maps[k][100:1500,100:1500],cmap='RdBu_r',vmin=-.08,vmax=.08,extent=(-700,700,-700,700))
 ax.add_patch(plt.Circle((0,0),600,fill=False,lw=.9,ec='#283948'))
 ax.set_title(label+'   '+checks[k*9]['pair']);ax.axis('off')
fig.colorbar(im,cax=fig.add_axes([.29,.386,.42,.014]),orientation='horizontal',extend='both')
a=fig.add_axes([.07,.085,.40,.21]);q=checks[::9]
for j,k in enumerate(['west','east']):
 a.bar(np.arange(6)+.35*(j-.5),[m[k] for m in q],.35,color=['#176b72','#da803e'][j],label=['西','东'][j])
a.set_xticks(range(6),[m['pair'].replace('-','–') for m in q],fontsize=9)
a.set_title('两侧平均绝对变化（无量纲）');a.legend(ncol=2,fontsize=9)
a=fig.add_axes([.55,.085,.41,.21])
for k,c in enumerate(['#9ba5aa','#19589a','#df6331','#388855']):
 rows=profiles[24*k:24*(k+1)]
 a.plot([m['lo']+12.5 for m in rows],[m['gap'] for m in rows],label=q[k]['pair'],color=c)
a.axhline(0,color='#475764',lw=.7);a.set_title('西减东的有符号变化差（横轴为距坑心米数）');a.legend(fontsize=8,ncol=2)
fig.savefig(out/'comparison.png',dpi=145)
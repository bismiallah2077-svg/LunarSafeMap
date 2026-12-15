"""05-B: fixed MIDAS aperture, separate coverage and absolute log change."""
import csv, json, hashlib, sys
from pathlib import Path
import numpy as np
import rasterio as rio
from scipy.ndimage import gaussian_filter
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager

src=Path("outputs/geometry/impact_midas_v1")
out=Path(sys.argv[1])
out.mkdir(exist_ok=False)
def save(name, rows):
    with (out/name).open("x") as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
def stats(v,t):
    a=np.abs(v.astype(float))
    sel=a>t
    return dict(n=a.size,mean=a.mean(),p95=np.percentile(a,95),signed=v.mean(dtype=float),
                hits=sel.sum(),fraction=sel.mean(),conditional=a[sel].mean() if sel.any() else np.nan)
fit=json.loads((src/"fit.json").read_text())
with rio.open(src/"change.tif") as d:
    g,mask=d.read()
    grid=d.transform
with rio.open(src/"aligned.tif") as d:
    assert d.transform==grid
    before,after,raw=d.read([1,2,3])
y,x=np.indices(g.shape,dtype="f8")
x-=fit["col"]
y-=fit["row"]
r=np.hypot(x,y)
az=np.degrees(np.arctan2(x,-y))%360
sector=((az+22.5)%360//45).astype(int)
valid=(r>=fit["diameter"]/2)&(r<1450)
assert np.isfinite(mask[valid]).all()
t=fit["t"]
assert np.array_equal(abs(g[valid])>t,abs(mask[valid])==1)
with (src/"radial.csv").open() as f:
    prior=list(csv.DictReader(f))
radial=[]
for i,row in enumerate(prior):
    sel=valid&(r>=25*i)&(r<25*(i+1))
    m=stats(g[sel],t)
    assert m["n"]==int(row["area"]) and m["hits"]==int(row["bright"])+int(row["dark"])
    radial.append(dict(start=i*25,end=(i+1)*25,raw_mean=np.abs(raw[sel]).mean(),
                       raw_p95=np.percentile(np.abs(raw[sel]),95),**m))
save("radial.csv",radial)
regions=[]
for lo,hi in [(0,600),(0,100),(100,300),(300,600),(600,1100),(1100,1450)]:
    for s in [-1,*range(8)]:
        sel=valid&(r>=lo)&(r<hi)
        if s>=0:sel &= sector==s
        regions.append(dict(inner=lo,outer=hi,az=s*45 if s>=0 else "all",**stats(g[sel],t)))
save("areas.csv",regions)
for q in regions:
    if q["az"] in [90,270] or (q["az"]=="all" and q["inner"] in (0,1100)):
        print(q["inner"],q["outer"],q["az"],q["n"],q["hits"],*[round(q[k],6) for k in ["mean","p95","fraction","conditional","signed"]])
for i in [3,4,10,28,35,40]:
    print(i*25,*[round(float(radial[i][k]),6) for k in ["mean","p95","fraction","raw_mean"]])
checks=[]
for sigma,dy,dx in [(3,0,0),(0,0,0),(2,0,0),(5,0,0),(3,-1,0),(3,1,0),(3,0,1),(3,0,-1)]:
    u=np.log(np.roll(after,(dy,dx),(0,1))/before) if dx or dy else raw
    v=gaussian_filter(np.nan_to_num(u),sigma)
    bg=(r>=1100)&(r<1450)
    v-=np.median(v[bg])
    if (sigma,dy,dx)==(3,0,0):
        np.testing.assert_allclose(g[valid],v[valid],atol=1e-6)
    for qt in [98,99,99.5]:
        cut=np.percentile(abs(v[bg]),qt)
        pair=[stats(v[valid&(r<600)&(sector==s)],cut) for s in [6,2]]
        checks.append(dict(sigma=sigma,dy=dy,dx=dx,qt=qt,cut=cut,
                           **{k:pair[0][k]/pair[1][k] for k in ["mean","p95","fraction","conditional"]}))
save('checks.csv',checks)
for k in ["mean","p95","fraction","conditional"]:
    a=np.array([q[k] for q in checks])
    print(k,a.min(),a.max(),(a>1).sum())
font="/mnt/c/Windows/Fonts/msyh.ttc"
font_manager.fontManager.addfont(font)
mpl.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),"font.size":11,"axes.unicode_minus":False})
fig,axes=plt.subplots(2,2,figsize=(13,8),facecolor="#f7f9fb")
fig.subplots_adjust(left=.08,right=.97,bottom=.14,top=.83,wspace=.22,hspace=.40)
fig.text(.05,.925,"月表亮度变化有多强，覆盖有多广？",fontsize=21,color="#18374c")
fig.text(.05,.88,"MIDAS   /   2013 年 9 月 11 日     ·     坑外 25 m 环带     ·     方向统计半径 600 m     ·     北为 0°，顺时针分区")
for i,(k,title) in enumerate([("mean","全环平均光学扰动强度"),("fraction","超阈面积占比（%）")]):
    ax=axes[i,0]
    xx=np.arange(58)*25+12.5
    ax.plot(xx,[q[k]*(100 if i else 1) for q in radial],color="#107578",lw=2,label="均值" if not i else "覆盖率")
    if not i:
        ax.plot(xx,[q["p95"] for q in radial],color="#c66632",label="P95")
        ax.set_yscale("log")
        ax.legend()
    ax.axvspan(1100,1450,color="grey",alpha=.15)
    ax.set_title(title+(" 与 P95（对数轴）" if not i else ""),loc="left")
    ax.set_xlabel("距拟合中心 / m")
for i,keys in enumerate([["mean","conditional"],["fraction"]]):
    ax=axes[i,1]
    for j,k in enumerate(keys):
        ax.bar(np.arange(8)+(j-.5)*.36*(1-i),[q[k]*(100 if i else 1) for q in regions[1:9]],width=.36 if not i else .6,color=["#107578","#c66632"][j],label=["全扇区均值","仅超阈像元均值"][j])
    ax.set_xticks(range(8),list("北")+["东北","东","东南","南","西南","西","西北"])
    ax.set_title(["分方向平均光学扰动强度","分方向超阈面积占比（%）"][i],loc="left")
    if not i:ax.legend(fontsize=9,ncol=2,loc="upper center");ax.set_ylim(0,ax.get_ylim()[1]*1.27)
for ax in axes.ravel():
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.18)
fig.text(.05,.045,"强度为平滑、去背景后的对数亮度比绝对值，无量纲。灰带为背景区，覆盖阈值取背景绝对残差 P99。")
fig.savefig(out/"intensity.png",dpi=150)
with (out/"sha256.txt").open("x") as f:
    for p in [Path(__file__),*[src/n for n in ["aligned.tif","change.tif","fit.json","radial.csv"]]]:
        with p.open("rb") as h:print(hashlib.file_digest(h,"sha256").hexdigest(),p,file=f)

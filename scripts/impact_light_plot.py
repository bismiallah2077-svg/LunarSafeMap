"""Plot 02-A held-out residuals and paired window comparisons. Run once per folder."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import matplotlib.font_manager as fm
import numpy as np
import rasterio as rio

from impact_light import METHODS, PAIRS, write_csv


def main(out):
    font = Path("/mnt/c/Windows/Fonts/msyh.ttc")
    if font.exists():
        fm.fontManager.addfont(str(font))
        mpl.rcParams["font.family"] = fm.FontProperties(fname=str(font)).get_name()
    mpl.rcParams.update({"axes.unicode_minus": False, "font.size": 11, "text.color":"#18344b",
                         "axes.labelcolor":"#18344b", "axes.edgecolor":"#9eacb8",
                         "xtick.color":"#486072", "ytick.color":"#486072"})
    with (out/"tiles.csv").open() as f:
        data = [r for r in csv.DictReader(f) if r["split"]=="south"]
    with (out/"metrics.csv").open() as f:
        avg = {(r["pair"], r["method"]):float(r["mae"])*1000 for r in csv.DictReader(f) if r["split"]=="south"}
    names = ["直接差分", "辐射归一化", "地形正演", "地形正演＋增益"]
    colors = ["#8596a3", "#3275a6", "#d49140", "#007865"]
    fig = plt.figure(figsize=(13,7.6), facecolor="#f6f8fa")
    gs = fig.add_gridspec(2,2,left=.145,right=.97,top=.82,bottom=.135,wspace=.2,hspace=.42,width_ratios=[1,1.25])
    fig.text(.04,.925,"地形校正能减少多少亮度残差？",fontsize=21,weight="bold")
    fig.text(.04,.868,"02-A    南块  35 个留出窗口    /    2,292,813 个共同有效像元    /    平均绝对误差（原始亮度 × 1000）",fontsize=12)
    changes = []
    for k,(pair,label) in enumerate(zip(PAIRS,["五月同日","五月至七月"])):
        ax = fig.add_subplot(gs[k,0])
        values = [avg[pair,m] for m in METHODS]
        ax.barh(range(4), values, height=.56, color=colors)
        ax.set_yticks(range(4),names)
        ax.invert_yaxis()
        ax.set_xlim(0,12.95)
        ax.set_title(label+"  ·  留区整体",loc="left",pad=10)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x",alpha=.23)
        for n,v in enumerate(values):
            ax.text(v+.17,n,f"{v:.3f}",va="center")
        ax = fig.add_subplot(gs[k,1])
        def get(m):
            return {(int(r["row"]),int(r["col"])):float(r["mae"]) for r in data if r["pair"]==pair and r["method"]==m}
        a, b = get("gain"),get("terrain_gain")
        assert a.keys()==b.keys() and len(a)==35
        diff = []
        for idx, key in enumerate(sorted(a), 1):
            d = 100*(1-b[key]/a[key])
            diff.append(d)
            changes.append(dict(pair=pair,window=idx,row=key[0],col=key[1],gain_mae=a[key],
                                terrain_gain_mae=b[key],reduction_pct=d))
        d = np.array(diff)
        print(pair,"wins",sum(d>0),"min/q1/median/q3/max",np.percentile(d,[0,25,50,75,100]),
              "total",100*(1-values[-1]/values[1]))
        ax.bar(range(1,36), d, color=np.where(d>0,colors[-1],"#bf5b3f"),width=.8)
        ax.axhline(0,color="#18344b",lw=1)
        ax.set(xlim=(0,36),xticks=[1,5,10,15,20,25,30,35],ylabel="误差降幅（%）")
        ax.grid(axis="y",alpha=.22)
        ax.spines[:].set_visible(False)
        ax.set_title(f"地形加增益相对辐射归一化  ·  {sum(d>0)}/35 窗改善",loc="left",pad=10)
    fig.text(.04,.047,"右图按窗口行、列排序。绿色表示误差降低，红色表示误差升高。整体误差按像元汇总，窗口降幅分别计算。",fontsize=11)
    write_csv(out/"paired.csv",changes)
    fig.savefig(out/"comparison.png",dpi=155)
    plt.close(fig)

    with rio.open(out/"mask.tif") as ds:
        flags, part = ds.read()
    rows, cols = np.where(part==2)
    sl = np.s_[rows.min():rows.max()+1,cols.min():cols.max()+1]
    fig = plt.figure(figsize=(14,8.5),facecolor="#f6f8fa")
    fig.text(.045,.929,"南部留区的残差分布",fontsize=21,weight="bold")
    fig.text(.045,.877,"目标亮度减预测亮度，统一色标。红色表示比预测亮，蓝色表示比预测暗。灰色为掩膜或窗口外区域。",fontsize=12)
    gs = fig.add_gridspec(2,3,top=.82,bottom=.16,left=.045,right=.97,wspace=.09,hspace=.28)
    ax = fig.add_subplot(gs[:,0])
    a = np.where(flags==256,1,0)
    a[(part>0) & (flags==256)] = part[(part>0) & (flags==256)]+1
    ax.imshow(a, cmap=ListedColormap(["#d6dade","#f2efdf","#5486a5","#197a72","#c6ab75"]), interpolation="nearest")
    ax.set_title("南块全图   /   北 ↑",loc="left")
    ax.set_axis_off()
    for s, txt in [(1,"北部估计  40 窗"),(3,"隔离  14 窗"),(2,"南部检核  35 窗")]:
        y,x = np.where(part==s)
        ax.text(np.median(x),np.median(y),txt,color="white",ha="center",va="center",fontsize=13,
                bbox=dict(facecolor="#132f43",alpha=.82,edgecolor="none",pad=4))
    ax.plot([2400,2900],[2950,2950],color="#18344b",lw=3)
    ax.text(2650,2860,"500 m",ha="center")
    cmap = mpl.colormaps["RdBu_r"].copy()
    cmap.set_bad("#d6dade")
    for k, (pair, label) in enumerate(zip(PAIRS,["同日","跨期"])):
        with rio.open(out/(pair+".tif")) as ds:
            for j,band in enumerate([2,4]):
                ax = fig.add_subplot(gs[k,j+1])
                r = ds.read(band)[sl]*1000
                im = ax.imshow(r,vmin=-9,vmax=9,cmap=cmap,interpolation="nearest")
                ax.set_axis_off()
                ax.set_title(label+"  ·  "+names[band-1],loc="left",pad=9)
    fig.colorbar(im,cax=fig.add_axes([.39,.112,.55,.019]),orientation="horizontal",extend="both",
                 ticks=np.arange(-9,10,3),label="残差（原始亮度 × 1000）")
    fig.text(.044,.072,"浅米色为有效域中未入窗部分。\n右侧四图只展示南部检核窗。",fontsize=11)
    fig.savefig(out/"residuals.png",dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main(Path(sys.argv[1]))


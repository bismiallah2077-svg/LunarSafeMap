"""Plot synthetic recovery rates and show the background controls."""
from pathlib import Path
import csv
import sys
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from matplotlib.colors import LinearSegmentedColormap


def main(out):
    f=Path("/mnt/c/Windows/Fonts/msyh.ttc")
    if f.exists():
        font_manager.fontManager.addfont(str(f))
        mpl.rcParams["font.family"]=font_manager.FontProperties(fname=str(f)).get_name()
    mpl.rcParams.update({"axes.unicode_minus":False,"font.size":11,"text.color":"#162d40",
                         "xtick.color":"#324f68","ytick.color":"#324f68"})
    with (out/"recovery.csv").open() as f:
        rows=list(csv.DictReader(f))
    fig,axes=plt.subplots(2,2,figsize=(14,8),facecolor="#f5f8fa")
    fig.subplots_adjust(left=.092,right=.97,top=.81,bottom=.16,wspace=.17,hspace=.54)
    fig.text(.04,.925,"合成亮暗扰动的检出率",fontsize=22)
    fig.text(.04,.865,"03-A    |    每格 105 个配对位置    ·    数值为扣除原有峰后的检出率（%）    ·    深绿色表示达到 80% 目标",fontsize=12)
    cmap=LinearSegmentedColormap.from_list("rate",[(0,"#f0f1f2"),(.01,"#ffdfae"),(.4,"#e69645"),(.7999,"#b9552f"),(.8,"#147868"),(1,"#045044")])
    contrasts=[-60,-40,-20,-10,-5,5,10,20,40,60]
    for i,(pair,title) in enumerate([("same_day","五月同日"),("cross_date","五月至七月")]):
        for j,(method,label) in enumerate([("gain","辐射归一化"),("terrain_gain","地形加增益")]):
            ax=axes[i,j]
            rr={(int(r["diameter_m"]),int(r["contrast_pct"])):float(r["rate"]) for r in rows
                if r["pair"]==pair and r["method"]==method}
            a=np.array([[rr[d,c] for c in contrasts] for d in (4,8,16,24)])
            ax.imshow(a,aspect="auto",vmin=0,vmax=1,cmap=cmap)
            ax.set_title(title+"   /   "+label,loc="left",pad=11,color="#162d40")
            ax.set_yticks(range(4),["4 m","8 m","16 m","24 m"])
            ax.set_xticks(range(10),[f"{c:+d}%" for c in contrasts])
            ax.tick_params(length=0,pad=6)
            ax.spines[:].set_visible(False)
            for y,x in np.ndindex(a.shape):
                ax.text(x,y,format(a[y,x]*100,".1f") if 0<a[y,x]<1 else str(int(a[y,x]*100)),
                        color="white" if a[y,x]>.56 else "#162d40",ha="center",va="center",fontsize=10)
            ax.axvline(4.5,lw=3,color="white")
            print(pair, method, np.round(a*100,1).tolist())
    fig.text(.04,.065,"行表示椭圆扰动的等面积直径，列表示目标亮度变化。负值为变暗，正值为变亮。各场景共用位置，不能当作独立事件合计。",fontsize=11)
    if (out/"recovery.png").exists():
        raise FileExistsError("plot already exists")
    fig.savefig(out/"recovery.png",dpi=145)
    plt.close(fig)


if __name__=="__main__":
    main(Path(sys.argv[1]))


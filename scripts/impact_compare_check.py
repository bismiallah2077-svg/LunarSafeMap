from pathlib import Path
import requests,re,concurrent.futures as cf,json,sys,subprocess
b=Path('outputs/geometry/impact_05DE_v1')
raw=Path('data/raw/impact/05DE')
site='https://data.lroc.im-ldi.com'

keys=['NAC_DTM_SEPTIMPACT_E172S3396','NAC_PHO_E207N3357_M183689789L','NAC_PHO_E207N3357_M1129645568L']
import numpy as np
from scipy.ndimage import gaussian_filter as gf,uniform_filter,map_coordinates
import csv
def load(k):
 a=np.load(raw/(k+'.npz'))
 return a['data'],float(a['x']),float(a['y'])
def save(name,rows):
 with (b/name).open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager
def read(f):
 with (b/f).open() as s:return list(csv.DictReader(s))
p=np.load(b/'panel.npz');rows=read('compare.csv')
assert len(rows)==126 and len(read('correction.csv'))==72
mar,sep=rows[:63],rows[63:]
for a1,a2 in zip(mar,sep):
 assert all(a1[k]==a2[k] for k in ['n','bg_n','bg_inner','bg_outer','sigma','shiftx','shifty','qt'])
for event,rr in zip(['March','September'],[mar,sep]):
 for name in ['sectors.csv','radial.csv']:
  v=[q for q in read(name) if q['event']==event]
  for k in ['n','bright_m2','dark_m2']:assert sum(int(s[k]) for s in v)==int(rr[0][k])
pick=[(u,v) for u,v in zip(mar,sep) if int(u['bg_inner'])>=850]
print('pairs',len(pick),'sep larger mean',sum(float(u['mean'])<float(v['mean']) for u,v in pick),'area',sum(float(u['excess_m2'])<float(v['excess_m2']) for u,v in pick),'march dark',sum(int(u['bright_m2'])<int(u['dark_m2']) for u,v in pick),'sep bright',sum(int(v['bright_m2'])>int(v['dark_m2']) for u,v in pick))
Y,X=np.mgrid[-310:311,-310:311];R=np.hypot(Y,X)*5
same=[]
for label,v in zip(['March','September'],p['changes']):
 for t in [.015,.02,.025,.03,.04]:
  w=v[(R>=20)&(R<400)]
  same.append(dict(event=label,cut=t,bright=int((w>t).sum())*25,dark=int((w< -t).sum())*25))
print(same)
save('fixed.csv',same)
font='/mnt/c/Windows/Fonts/msyh.ttc'
font_manager.fontManager.addfont(font)
mpl.rcParams.update({'font.family':font_manager.FontProperties(fname=font).get_name(),'font.size':11,'axes.unicode_minus':False})
fig,ax=plt.subplots(2,3,figsize=(15,9),facecolor='#f6f8fa')
fig.subplots_adjust(left=.065,right=.96,top=.85,bottom=.1,hspace=.43,wspace=.32)
fig.text(.05,.928,'2013 年两次月球撞击   /   同一量测尺度下的光学变化',fontsize=20,color='#13344a')
for k,label in enumerate(['3 月 17 日','9 月 11 日']):
 q=ax[0,k]
 z=p['changes'][k]
 im=q.imshow(z[224:397,224:397],extent=(-432.5,432.5,-432.5,432.5),vmin=-.065,vmax=.065,cmap='RdBu_r')
 q.add_patch(plt.Circle((0,0),400,fill=False,lw=.8,color='#254054'))
 q.set_title(label+'   /   红增亮，蓝变暗');q.set_xlabel('向东 / m');q.set_ylabel('向北 / m')
 q=ax[1,0]
 sel=[v for v in read('radial.csv') if v['event']==['March','September'][k]]
 q.plot([int(v['lo'])+12.5 for v in sel],[float(v['mean']) for v in sel],label=label,color=['#137976','#c65334'][k])
 q=ax[1,1]
 data=[v for v in same if v['event']==['March','September'][k]]
 q.plot([v['cut'] for v in data],[(v['bright']+v['dark'])/1e6 for v in data],label=label,color=['#137976','#c65334'][k],marker='o')
for q in ax[1,:2]:q.legend()
ax[1,0].set(title='径向平均绝对变化',xlabel='距坑心 / m',ylabel='对数亮度比绝对值')
ax[1,1].set(title='共同阈值下的超阈面积',xlabel='绝对对数比阈值',ylabel='未扣背景 / km²')
q=ax[0,2]
for values,color,lab,off in [([.057075,.221325],'#bc4736','增亮',-.17),([.1041,.0039],'#216d9e','变暗',.17)]:
 q.bar(np.arange(2)+off,values,.34,label=lab,color=color)
q.set_xticks([0,1],['3 月','9 月']);q.legend();q.set(title='各自背景 P99 下的面积',ylabel='未扣背景 / km²')
q=ax[1,2];vals=read('correction.csv')[:4]
for name,dx,c,title in [('raw_ratio',-.17,'#7895aa','校正前'),('corrected_ratio',.17,'#147671','校正后')]:
 q.bar(np.arange(4)+dx,[float(v[name]) for v in vals],.34,color=c,label=title)
q.axhline(1,color='#31393f',ls='--');q.set_xticks(range(4),['前前','原跨期','新跨期','后后']);q.legend(ncol=2,fontsize=9,loc='upper left');q.set_ylim(0,2.3);q.set_title('9 月事件   /   西东平均强度比')
fig.text(.055,.027,'上排两图北向上，色标统一为 ±0.065，圆圈半径 400 m。事件间比较范围 20–400 m。右下角地形检验仅使用 9 月事件 100–600 m。')
fig.savefig(b/'summary.png',dpi=150)

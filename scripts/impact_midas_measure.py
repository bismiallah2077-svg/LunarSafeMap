from pathlib import Path
import os,sys,subprocess,shutil,concurrent.futures as cf,re
asp=Path.home()/'miniconda3/envs/asp'
env=dict(os.environ,ISISROOT=str(asp),ISISDATA=str(asp/'data'),PATH=str(asp/'bin')+':'+os.environ['PATH'],LC_ALL='C.UTF-8')
src=Path('data/interim/impact/MIDAS-20130911')
a=Path('outputs/geometry/impact_camera_04B2_v1')
ids=['M1119014742LE','M1149637354LE']
import rasterio as rio,numpy as np
b=Path('outputs/geometry/impact_midas_v1')
import csv,json
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares
def table(file,rows):
 with (b/file).open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
pts=(np.array([[273,375],[294,316],[345,278],[402,263],[468,285],[501,330],[520,399],[498,451],[448,488],[389,502],[322,478],[283,437]])-4)/8+[1570,1550]
def circle(pts):
 return least_squares(lambda p:np.linalg.norm(pts-p[:2],axis=1)-p[2],[1620,1598,15]).x
x,y,r=circle(pts)
table('rim_v2.csv',[dict(col=u,row=v) for u,v in pts])
print('rim',x,y,r,flush=True)
with rio.open(b/'aligned.tif') as ds:
 p=ds.profile
 z,c,l,s=ds.read()
ok=np.isfinite(l);l=np.where(ok,l,0);z=np.where(ok,z,.06);c=np.where(ok,c,.06)
yy,xx=np.indices(l.shape,dtype='f4')
R=np.hypot(xx-x,yy-y)
assert ok[R<1490].all()
az=np.degrees(np.arctan2(xx-x,y-yy))%360
bg=(R>=1100)&(R<1450)
def classify(l,sig=3,qt=99):
 g=gaussian_filter(l,sig)
 g-=np.median(g[bg])
 t=np.percentile(abs(g[bg]),qt)
 return g,t
g,t=classify(l)
print('threshold',t,'center distance',np.hypot(x-1650,y-1650))
def count(sel,g,t):
 a=g[sel];return dict(area=len(a),bright=int((a>t).sum()),dark=int((a< -t).sum()),median=float(np.median(a)),p10=float(np.percentile(a,10)),p90=float(np.percentile(a,90)))
ref=count(bg,g,t)
def add(row,ref):
 for k in ['bright','dark']:
  row[k+'_excess']=row[k]-row['area']*ref[k]/ref['area']
 row['total_excess']=row['bright_excess']+row['dark_excess']
 row['fraction']=(row['bright']+row['dark'])/row['area']
 return row
ring=[]
for k in range(0,1450,25):
 ring.append(add(dict(inner=k,outer=k+25,**count((R>=max(k,r))&(R<k+25),g,t)),ref))
table('radial.csv',ring)
sectors=[]
for k in range(0,360,45):
 sl=((az-k+22.5)%360<45)
 sectors.append(add(dict(az=k,**count(sl&(R>=r)&(R<600),g,t)),count(sl&bg,g,t)))
table('sectors.csv',sectors)
sens=[]
for sig,qt,di,dj in [(3,99,0,0),(2,99,0,0),(5,99,0,0),(3,98,0,0),(3,99.5,0,0),(3,99,1,0),(3,99,-1,0),(3,99,0,1),(3,99,0,-1)]:
 v,h=classify(l if not di+dj else np.log(np.roll(c,(di,dj),(0,1))/z),sig,qt)
 base=count(bg,v,h)
 for d in (100,300,500,600,800,1000):
  sens.append(add(dict(sigma=sig,qt=qt,di=di,dj=dj,threshold=float(h),radius=d,**count((R>=r)&(R<d),v,h)),base))
table('sensitivity.csv',sens)
print('base',ref,'600m',sens[3],flush=True)
print('sensitivity',[(k['sigma'],k['qt'],round(k['total_excess'])) for k in sens if k['radius']==600])
print('sectors',[(k['az'],round(k['total_excess'])) for k in sectors])
print('rings',[(k['inner'],round(k['fraction']*100,1)) for k in ring])
with rio.open(b/'change.tif','w',**dict(p,count=2)) as ds:
 ds.write(np.where(R<1450,g,np.nan),1);ds.write(np.where((R<r)|(R>=1450),np.nan,np.sign(g)*(abs(g)>t)),2)
(b/'fit.json').write_text(json.dumps(dict(col=x,row=y,diameter=2*r,t=float(t),background=ref),indent=2))
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager
font='/mnt/c/Windows/Fonts/msyh.ttc'
font_manager.fontManager.addfont(font)
mpl.rcParams.update({'font.family':font_manager.FontProperties(fname=font).get_name(),'axes.unicode_minus':False,'font.size':11})
fig,ax=plt.subplots(2,3,figsize=(15,10),facecolor='#f4f7f8')
fig.subplots_adjust(left=.055,right=.975,top=.885,bottom=.10,hspace=.26,wspace=.24)
fig.text(.053,.945,'2013 年 9 月 11 日月球撞击    |    前后影像与光学扰动',fontsize=21,color='#183749')
for a1,im,title in zip(ax[0],[z,c,l],['撞击前   2013-03-27','撞击后   2014-03-16','归一化对数比值   红亮蓝暗']):
 a1.imshow(im[1498:1698,1520:1720],cmap='gray' if im is not l else 'RdBu_r',vmin=.045 if im is not l else -.38,vmax=.102 if im is not l else .38)
 if im is c:
  a1.add_patch(plt.Circle((x-1520,y-1498),r,ec='#ffbf42',fill=False,lw=1.3))
  a1.scatter(pts[:,0]-1520,pts[:,1]-1498,s=6,c='#ffbf42')
 a1.plot([10,60],[187,187],lw=3,color='white' if im is not l else 'black')
 a1.text(12,181,'50 m',color='white' if im is not l else 'black')
 a1.set_title(title);a1.axis('off')
v=ax[1,0];i,j=round(y),round(x)
v.imshow(g[i-800:i+800,j-800:j+800],extent=(-800,800,-800,800),vmin=-.12,vmax=.12,cmap='RdBu_r')
v.add_patch(plt.Circle((0,0),600,fill=False,ls='--',color='#173c46'))
v.set_title('平滑残差   虚线为 600 m 统计圈');v.set_xlabel('向东 / m');v.set_ylabel('向北 / m')
v=ax[1,1]
for key,label,color in [('bright','增亮','#b84734'),('dark','变暗','#16659a')]:
 v.plot([q['inner']+12.5 for q in ring],[100*q[key]/q['area'] for q in ring],color=color,label=label)
v.set_yscale('symlog',linthresh=1);v.set_yticks([0,1,10,100],['0','1','10','100'])
v.axvspan(1100,1450,color='grey',alpha=.18);v.legend();v.set_title('各环超阈面积占比   灰带为背景');v.set_xlabel('距拟合中心 / m');v.set_ylabel('%')
v=ax[1,2]
v.bar(range(8),[k['bright']/1000 for k in sectors],color='#b84734')
v.bar(range(8),[-k['dark']/1000 for k in sectors],color='#16659a')
v.set_xticks(range(8),['北','东北','东','东南','南','西南','西','西北']);v.set_ylabel('千平方米');v.set_title('600 m 内   增亮向上，变暗向下')
fig.text(.052,.028,'北向上。上排两景同灰度范围，黄圈为目视光学边缘拟合。下排为背景绝对残差 P99 阈值统计，未解释为物质沉积范围。')
fig.savefig(b/'result.png',dpi=155)

from pathlib import Path
import csv,numpy as np
root=Path('outputs/geometry/impact_outer09_v1')
def read(p):
 with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
g=Path('outputs/geometry')
s=g/'impact_strengthen_v1' if g.exists() else Path('outputs/supplement')
m=g/'impact_08_v1' if g.exists() else Path('outputs/08')
data=read(s/'sensitivity.csv')
def key(a):return a['ref'],a['common'],a['refit']
scores={key(a):float(a['Power']) for a in read(m/'scores.csv')}
x=np.arange(4.5,13)
rows=[]
for k in sorted(scores,key=lambda h:(-int(h[0]),h[1],h[2])):
 t=sorted([a for a in data if key(a)==k],key=lambda a:int(a['record']))
 ids=np.array([int(a['record']) for a in t])
 test=np.array([a['test']=='True' for a in t])
 Y=np.array([[float(a['r'+str(i)]) for i in range(4,13)] for a in t])
 Y/=Y[:,:3].mean(1)[:,None]
 assert test.sum()==9 and len(t)==14
 for drop in [0,*ids[~test]]:
  train=~test&(ids!=drop)
  beta=np.polyfit(np.log(x),np.log(Y[train]).mean(0),1)[0]
  z=x**beta;z/=z[:3].mean()
  err=np.exp(abs(np.log(z[3:]/Y[test,3:])).mean())
  if not drop:assert abs(err-scores[k])<1e-9
  ratios=z[-1]/Y[test,-1]
  rows.append([*k,drop,beta,err,z[-1],np.median(Y[test,-1]),int(sum(ratios>1)),np.median(ratios),*ratios])
with (root/'outer.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['ref','common','refit','excluded_0_none','beta','error','predicted','observed_median','over_count','median_ratio',*ids[test]]);w.writerows(rows)
for a in rows:
 if a[3]==0 or a[:3]==rows[0][:3]:print(a[:4],np.round(a[4:10],3))
print('min count',min(a[8] for a in rows),'min ratio',min(a[9] for a in rows),ids[test])

from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdf
from PIL import Image
c=Canvas(str(root/'outer.pdf'),pagesize=(758,425))
ink='#182f40'
def box(x,y,w,h,color):
 c.setFillColor(HexColor(color));c.rect(x,425-y-h,w,h,fill=1,stroke=0)
def txt(x,y,s,size=10,col=ink,bold=False,left=False):
 c.setFillColor(HexColor(col));c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
 (c.drawString if left else c.drawCentredString)(x,425-y,str(s))
def shade(v):
 a=np.array([244,245,241]);b=np.array([157,55,18] if v>=1 else [16,96,137])
 t=min(1,abs(np.log2(v))/1.55)
 return '#%02x%02x%02x'%tuple((a+(b-a)*t).astype(int))
txt(10,20,'Outer-ring prediction bias at 12.5 crater diameters',16,ink,True,True)
txt(10,37,'Predicted / observed change     |     1.00 = agreement',10,ink,False,True)
for j,v in enumerate([.5,.75,1,1.5,2,3]):
 box(461+48*j,10,47,26,shade(v));txt(484+48*j,27,f'{v:.2f}',10,'#ffffff' if v>=2 or v==.5 else ink,True)
def head(y,title):
 box(9,y,740,22,ink)
 txt(15,y+15,title,10,'#ffffff',True,True)
 for j,v in enumerate([*ids[test],'Median','High','Slope','Error']):
  txt(175+45*j+(j>=9)*5,y+15,v,9,'#ffffff',True)
def row(y,a,name):
 box(9,y,740,21,'#e8eef1')
 txt(15,y+14,name,10,ink,True,True)
 for j,v in enumerate(a[10:]):
  box(153+j*45,y,44,21,shade(v));txt(175+j*45,y+14,'%.2f'%v,10,'#ffffff' if v>=1.97 or v<=.51 else ink)
 for j,v in enumerate(['%.2f'%a[9],str(a[8])+'/9','%.3f'%a[4],'%.3f'%a[5]]):
  txt(585+j*45,y+14,v,10,ink,j==0)
head(49,'A    Reference (m)')
for j,(a,n) in enumerate(zip(rows[::6],['1100-1450   Original','1100-1450   Refit','850-1200     Original','850-1200     Refit','500-850       Original','500-850       Refit','500-850       Shared'])):row(72+j*22,a,n)
head(232,'B    Fitting set')
for j,a in enumerate(rows[:6]):row(255+j*22,a,'All five' if not j else 'Omit '+str(a[3]))
txt(10,401,'Columns 11-213 identify the nine evaluation sites. High counts predictions above the observed outer ring. Shared uses a common mask.',9,ink,False,True)
txt(10,416,'Panel B uses the original 1100-1450 m reference. Error is the multiplicative error factor across all six outer rings (7-13 diameters).',9,ink,False,True)
c.save()
doc=pdf.PdfDocument(root/'outer.pdf')
im=doc[0].render(scale=4).to_pil();im.save(root/'outer.png');im.thumbnail((940,550));im.save(root/'preview.png')



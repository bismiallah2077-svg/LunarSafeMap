from pathlib import Path
import numpy as np,pandas as pd,cv2 as cv
import matplotlib.pyplot as plt
g=Path('outputs/geometry')
o=g/'impact_strengthen_v1';e=g/'impact_extra_v1'
a=pd.read_csv(o/'events.csv')
a=a[a.test|(a.status=='training')]
y,x=np.mgrid[-1500:1501:5,-1500:1501:5]
r=np.hypot(x,y)
rows=[]
for h in a.itertuples():
 z=np.load(o/f'surface{h.record}.npz')
 bg=z['mask']&(r>=1100)&(r<1450)
 u=abs(z['v']-np.median(z['v'][bg]))
 def profile(i,j):
  patch=u[i-44:i+45,j-44:j+45]
  rr=r[256:345,256:345]/h.D
  vals=[patch[(rr>=k)&(rr<k+1)].mean() for k in range(4,13)]
  return np.polyfit(np.log(np.arange(4.5,13)),np.log(vals),1)[0],np.mean(vals[:3])-np.mean(vals[-3:])
 s,c=profile(300,300)
 assert np.isclose(s,h.radial_slope)
 rows.append([h.record,'event',0,0,s,c])
 root=e if h.test else g/'impact_06C_v1'
 centers=pd.read_csv(root/('centers.csv' if h.test else 'measure.csv')).set_index('record')
 cx,cy=centers.loc[h.record,['x','y']].astype(int)
 pair=np.load(root/f'pair{h.record}.npz')
 w=np.log(np.maximum(pair['b'],1).astype('f')/np.maximum(pair['a'],1))
 good=pair['good']
 w-=np.median(w[good>0])
 score=cv.blur(np.minimum(abs(w),.6),(15,15))
 score[cv.erode(good,np.ones((25,25),'uint8'))==0]=-1
 for angle in np.arange(0,360,60):
  x0=850*np.cos(np.radians(angle));y0=850*np.sin(np.radians(angle))
  j0=int(cx+round(x0));i0=int(cy+round(y0))
  lo=max(0,i0-400);left=max(0,j0-400)
  block=score[lo:i0+401,left:j0+401]
  yy,xx=np.ogrid[lo:lo+block.shape[0],left:left+block.shape[1]]
  disk=(yy-i0)**2+(xx-j0)**2<=400**2
  if ((block>=0)&disk).sum()<.95*np.pi*400**2:continue
  yy,xx=np.unravel_index(np.argmax(np.where(disk,block,-1)),block.shape)
  i=300+round((yy+lo-cy)/5);j=300+round((xx+left-cx)/5)
  if not z['mask'][i-44:i+45,j-44:j+45].all():continue
  rows.append([h.record,'peak',(j-300)*5,(i-300)*5,*profile(i,j)])
df=pd.DataFrame(rows,columns='record kind x y slope contrast'.split())
df.to_csv(o/'wide_placebo.csv',index=False)
summary=[]
for i,t in df.groupby('record'):
 b=t[t.kind=='event'].iloc[0];p=t[t.kind=='peak'];f=t[t.kind=='fixed']
 summary.append([i,len(p),b.slope,np.nan,p.slope.median(),(p.slope<0).mean(),b.contrast,p.contrast.max(),(p.contrast>=b.contrast).sum()])
v=pd.DataFrame(summary,columns='record n beta fixed peak neg delta max_delta exceed'.split())
print(v.round(4).to_string(index=False))
v.to_csv(o/'wide_placebo_summary.csv',index=False)
fig,ax=plt.subplots(1,2,figsize=(11,5))
for i,h in enumerate(v.itertuples()):
 p=df[(df.record==h.record)&(df.kind=='peak')]
 for aa,k,t in zip(ax,['slope','contrast'],[h.beta,h.delta]):
  aa.scatter(p[k],np.full(len(p),i),s=13,color='#819bb3',alpha=.6)
  aa.scatter(t,i,s=44,color='#b64b26',marker='D')
for aa,title in zip(ax,['Log-log slope','Mean inner minus outer strength']):
 aa.set_yticks(range(len(v)),v.record)
 aa.axvline(0,ls=':',color='gray')
 aa.set_title(title)
fig.suptitle('Orange: crater site     Blue: local peaks in peripheral windows')
fig.tight_layout()
fig.savefig(o/'wide_placebo.png',dpi=160)
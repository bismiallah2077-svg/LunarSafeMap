from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import linregress
import matplotlib.pyplot as plt
g=Path('outputs/geometry')
o=g/'impact_strengthen_v1'
e=g/'impact_extra_v1'
group=pd.read_csv(e/'centers.csv').set_index('record')
cat=pd.read_csv(g/'impact_06A_v1/audit.csv').set_index('record')
first=pd.read_csv(g/'impact_06C_v1/measure.csv')
models=pd.read_csv(g/'impact_06_final_v1/models.csv').query('n==5').set_index('metric')
qc=pd.concat([pd.read_csv(f) for f in e.glob('qc*.csv')])
s=pd.read_csv(e/'screen.csv')
s.loc[s.record==87,['fail','max_res']]=['sampling',1.37778805698]
assert len(s)==51 and len(qc)==37
s=s.merge(qc,on='record',how='left')
s.to_csv(o/'screen.csv',index=False)
asp=[pd.read_csv(g/f/'ties.csv').query('check') for f in ['impact_midas_v1','impact_asp_check_v1']]
a=asp[0].merge(asp[1],on=['row','col'],suffixes=['_coarse','_fine'])
assert len(a)==56
a.to_csv(o/'asp.csv',index=False)
print('ASP',sum(a.error_fine<a.error_coarse),a[['error_coarse','error_fine']].quantile(.9).values)
print('QC',sum(qc.local<qc.old),qc.old.median(),qc.local.median())
print(s.assign(band=pd.cut(s.D,[5,8,12,20],right=False)).groupby('band',observed=True).agg(total=('record','size'),pass_geom=('local','count'),pass_qc=('passed','sum')))
res=[]
Y,X=np.mgrid[-1500:1501:5,-1500:1501:5]
r=np.hypot(X,Y)
zone=(r>=20)&(r<400)
for i in list(first.record)+list(group.index):
 new=i in group.index
 path=g/('impact_extra_center_v1' if new else 'impact_recenter_v1')
 t=pd.read_csv(o/f'metrics{i}.csv')
 h=t.iloc[0]
 m=pd.read_csv(path/f'metrics{i}.csv').iloc[0]
 w=pd.read_csv(o/f'windows{i}.csv').query('valid')
 w2=pd.read_csv(path/f'windows{i}.csv').query('valid')
 z=np.load(o/f'surface{i}.npz')
 D=h.D
 v=z['v'];valid=z['mask']
 radii=np.arange(4,13)
 bg=valid&(r>=1100)&(r<1450)
 u=abs(v-np.median(v[bg]))
 vals=np.array([u[(r>=k*D)&(r<(k+1)*D)&valid].mean() for k in radii])
 fit=linregress(np.log(radii+.5),np.log(vals))
 status=group.loc[i,'flag'] if new else 'training'
 test=new and status not in ['wide','shared'] and h.area>=.95 and h.bg>=.5
 q=pd.read_csv(path/'audit.csv').set_index('record').loc[i]
 strict=test and w.residual.quantile(.9)<=1 and w2.residual.quantile(.9)<=1 and q.local<=1 and m.area>=.95 and m.bg>=.5
 info=dict(record=i,D=D,status=status,test=test,strict=strict,area=h.area,bg=h.bg,I=h.I,A=h.A,windows=len(w),p90=w.residual.quantile(.9),recenter_p90=w2.residual.quantile(.9),outer=q.local,inside=q.original_training_inside,I_recenter=m.I,A_recenter=m.A,I_bg=t.I.iloc[1],I_shift_max=max(abs(t.query('low==1100').I/h.I-1)),radial_slope=fit.slope,radial_r2=fit.rvalue**2)
 for k in ['A','I']:
  model=models.loc[k]
  info['pred'+k]=model.k*D**model.slope
 res.append(info)
df=pd.DataFrame(res)
df.to_csv(o/'events.csv',index=False)
print(df[['record','test','strict','bg','I','A','p90','recenter_p90','radial_slope']].round(4).to_string(index=False))
train=df.query("status=='training'")
assert np.allclose(train.I,first['mean']) and np.allclose(train.A,first.net_m2)
stats=[]
for name,sub in [('test',df[df.test]),('strict',df[df.strict]),('range',df[df.test&(df.D>=6.2)]),('clear',df[df.test&(df.status=='clear')])]:
 for k in ['I','A']:
  y=sub[k];pred=sub['pred'+k]
  null=np.exp(np.log(train[k]).mean())
  er=abs(np.log(pred/y));en=abs(np.log(null/y))
  stats.append(dict(group=name,metric=k,n=len(y),positive=sum(y>0),factor=np.exp(er.mean()) if (y>0).all() else np.nan,baseline=np.exp(en.mean()) if (y>0).all() else np.nan,mae=abs(pred-y).mean(),null_mae=abs(null-y).mean(),wins=sum(abs(pred-y)<abs(null-y))))
stats=pd.DataFrame(stats)
stats.to_csv(o/'scores.csv',index=False)
print(stats.round(4).to_string(index=False))
print('slopes')
for f in [train,train[~train.record.isin([68,215])],df[df.test],df[df.test|(df.status=='training')]]:
 print([round(linregress(np.log(f.D),np.log(f[k])).slope,3) for k in ['I','I_recenter','I_bg']])
fig,ax=plt.subplots(1,3,figsize=(14,4))
for aa,k in zip(ax[:2],['I','A']):
 x=np.linspace(5,16,150)
 m=models.loc[k]
 aa.plot(x,m.k*x**m.slope,color='#153b58',label='Frozen model')
 aa.axhline(np.exp(np.log(train[k]).mean()),ls=':',color='gray',label='Training baseline')
 for f,label,col in [(train,'Original','#008274'),(df[df.test],'New','#d36d38')]:
  aa.scatter(f.D,f[k],color=col,label=label)
 aa.set(xlabel='Catalog diameter (m)',title='Mean log change' if k=='I' else 'Net area (m²)')
ax[0].legend(fontsize=8)
ax[2].scatter(a.error_coarse,a.error_fine,color='#008274')
ax[2].plot([0,2],[0,2],ls=':',color='gray')
ax[2].set(xlabel='Coarse DEM residual (m)',ylabel='5 m DTM residual (m)',title='September | matched windows')
fig.tight_layout()
fig.savefig(o/'validation.png',dpi=160)

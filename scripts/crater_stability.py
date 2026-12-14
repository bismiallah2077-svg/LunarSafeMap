"""Predict relative d/D stability on unseen craters in the same strip."""
from pathlib import Path
import csv, json, hashlib
import numpy as np
from scipy.special import expit, logit
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

source = Path('outputs/geometry/crater_strip/paired.csv')
out = source.parent/'model'
out.mkdir(exist_ok=True)
by_id = {}
for row in csv.DictReader(source.open()):
    block = by_id.setdefault(int(row['id']), {})
    g = int(row['g'])
    assert g not in block
    block[g] = row
assert all(set(b)=={4,8,12,20} for b in by_id.values())
rows = []
for key,b in sorted(by_id.items()):
    if int(b[4]['valid']) != 1:
        continue
    for g in (8,12,20):
        r = b[g]
        valid = 2*int(r['valid'])>int(r['phases'])
        change = float(r['relative_change'])
        assert valid == np.isfinite(change)
        if valid:
            assert np.isclose(change,float(r['ratio'])/float(b[4]['ratio'])-1)
        rows.append((key,float(b[4]['y']),float(b[4]['D']),g,valid,abs(change)<=.1))
ids,north,d,grid,valid,y = np.array(rows).T
unique = np.unique(ids)
assert len(unique)==65 and len(y)==195 and y.sum()==78 and valid.sum()==168
n = d/grid
X = np.c_[np.ones(len(n)),np.log(n/10)]
Z = np.c_[X,np.log(grid/12)]


def fit(x,target):
    beta = np.zeros(x.shape[1])
    for _ in range(60):
        p = expit(x@beta)
        step = np.linalg.solve((x.T*(p*(1-p)))@x,x.T@(target-p))
        beta += step
        if np.max(abs(step))<1e-8:
            return beta
    raise RuntimeError('unstable fit')


def cv(groups):
    pred = np.full((len(y),3),np.nan)
    for group in np.unique(groups):
        test = groups==group
        train = ~test
        assert not set(ids[test]).intersection(ids[train])
        for g in (8,12,20):
            pred[test&(grid==g),0] = y[train&(grid==g)].mean()
        for col,x in enumerate([X,Z],1):
            pred[test,col] = expit(x[test]@fit(x[train],y[train]))
    assert np.isfinite(pred).all()
    return pred


def score(target,p):
    pos = target==1
    count = pos.sum()
    auc = (rankdata(p)[pos].sum()-count*(count+1)/2)/(count*(len(p)-count))
    return [float(np.mean((target-p)**2)),float(auc),float(p.mean())]


blocks = np.repeat(np.argsort(np.argsort(north[::3]))//13,3)
loo, spatial = cv(ids),cv(blocks)
beta = fit(X,y)
boot = []
rng = np.random.default_rng(20261214)
for _ in range(2000):
    ix = rng.integers(0,len(unique),len(unique))
    k = (3*ix[:,None]+np.arange(3)).ravel()
    b = fit(X[k],y[k])
    s = score(y[k],loo[k,1])
    boot.append([*b,10*np.exp((logit(.9)-b[0])/b[1]),*s[:2],
                 s[0]-np.mean((loo[k,0]-y[k])**2)])
ci = np.percentile(boot,[2.5,97.5],axis=0).T
cut = 10*np.exp((logit(.9)-beta[0])/beta[1])
result = dict(input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
              coefficients=beta.tolist(),N90=float(cut),range_N=[n.min(),n.max()],
              interval=dict(zip(['a','b','N90','brier','auc','brier_minus_grid'],ci.tolist())))
for label,p in [('loo',loo),('spatial',spatial)]:
    result[label] = dict(zip(['grid','sampling','sampling_plus_grid'],[score(y,q) for q in p.T]))
result['support'] = {}
for g in (8,12,20):
    m = grid==g
    result['support'][g] = [int(y[m].sum()),int(valid[m].sum()),float(loo[m,1].mean()),
                            float(n[m].min()),float(n[m].max()),int((n[m]>=cut).sum())]
result['grid_coefficients'] = fit(Z,y).tolist()
result['high'] = [int((loo[:,1]>=.9).sum()),int(y[loo[:,1]>=.9].sum())]
result['high_unique'] = len(np.unique(ids[loo[:,1]>=.9]))
result['failure_split'] = [int((valid==0).sum()),int(((valid==1)&(y==0)).sum())]
result['N90_support_by_grid'] = {}
for g in [8,12,20]:
    m = (grid==g)&(loo[:,1]>=.9)
    result['N90_support_by_grid'][g] = [int(m.sum()),int(y[m].sum())]
result['bins'] = [[len(k),float(loo[k,1].mean()),float(y[k].mean())]
                  for k in np.array_split(np.argsort(loo[:,1]),6)]
with (out/'predictions.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('id,north_m,D4_m,g,valid,stable,N,block,grid_loo,N_loo,Ng_loo,grid_block,N_block,Ng_block'.split(','))
    w.writerows(np.c_[ids,north,d,grid,valid,y,n,blocks,loo,spatial])
report=json.dumps(result,indent=2,allow_nan=False)
print(report)
(out/'summary.json').write_text(report+'\n')
fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
xx=np.geomspace(n.min(),n.max(),200)
bb=np.array(boot)
q=expit(bb[:,0,None]+bb[:,1,None]*np.log(xx/10))
ax.fill_between(xx,*np.percentile(q,[2.5,97.5],axis=0),color='#b7d8ec')
ax.plot(xx,expit(beta[0]+beta[1]*np.log(xx/10)),color='#124a76',label='Fitted probability')
for k in np.array_split(np.argsort(n),8):
    ax.scatter(np.median(n[k]),y[k].mean(),color='#bd521a',zorder=3)
ax.axhline(.9,ls=':',color='gray')
ax.axvline(cut,ls=':',color='gray')
ax.set(xlabel='Pixels across crater (D4 / grid spacing)',ylabel='Stability probability',title='65 craters | 195 paired measurements',ylim=(-.03,1.04))
ax.legend()
bx.plot([0,1],[0,1],'--',color='gray')
for k in np.array_split(np.argsort(loo[:,1]),6):
    bx.scatter(loo[k,1].mean(),y[k].mean(),s=60,color='#124a76')
bx.set(xlabel='Mean held-out prediction',ylabel='Observed fraction',title='Leave-one-crater-out calibration',xlim=(0,1),ylim=(0,1))
fig.savefig(out/'stability.png',dpi=160)

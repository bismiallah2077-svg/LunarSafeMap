"""Conditional error model for ring mean minus central elevation at fixed D."""
from pathlib import Path
import csv, json
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import ndtr
import rasterio
from scipy.ndimage import map_coordinates

out = Path('outputs/geometry/crater_scale_model')
out.mkdir(exist_ok=True,parents=True)
angles = np.arange(36)*np.pi/18
sites = np.vstack(([0.,0.],np.c_[np.cos(angles),np.sin(angles)]/2))
weights = np.r_[-1.,np.full(36,1/36)]
sub = (np.arange(6)+.5)/6-.5
quad = np.array(np.meshgrid(sub,sub)).reshape(2,-1).T


def kernel(n, phase, offset):
    p = (sites+offset)*n+phase
    ij = np.floor(p).astype(int)
    frac = p-ij
    corners = np.array([[0,0],[1,0],[0,1],[1,1]])
    nodes, inverse = np.unique((ij[:,None]+corners).reshape(-1,2),axis=0,return_inverse=True)
    w = (weights[:,None]*np.prod(np.where(corners,frac[:,None],1-frac[:,None]),axis=2)).ravel()
    a = np.bincount(inverse.ravel(),weights=w)
    assert abs(a.sum())<1e-12
    return (nodes-phase)/n,a


def model(n,shift,length,power,phase,direction):
    nodes,a = kernel(n,phase,shift*direction)
    r = 2*np.linalg.norm(nodes[:,None]+quad/n,axis=2)
    surface = np.where(r<=1,r**power-1,-.15*(1-np.exp(-4*(r-1))))
    bias = a@surface.mean(axis=1)-1
    cov = np.exp(-cdist(nodes,nodes)/length) if length else np.eye(len(a))
    var = a@cov@a
    assert var>=-1e-10
    return bias,max(var,0.)


def summary(b,v):
    sd = np.maximum(np.sqrt(v),1e-12)
    return [b.mean(),np.sqrt(np.mean(b*b+v)),
            np.mean(ndtr((.1-b)/sd)-ndtr((-.1-b)/sd))]


def real_case():
    meta = json.loads(Path('outputs/geometry/nac_crater_pilot/C02.json').read_text())
    x,y = meta['center_xy']
    D = meta['diameter_m']
    folder = Path('outputs/formal_abc_20261203/safety.P9e6PS/results/C')
    with rasterio.open(folder/'dem_4m.tif') as ds:
        i,j = ds.index(x,y)
        win = rasterio.windows.Window(j-40,i-40,80,80)
        z = ds.read(1,window=win).astype(float)
        t = ds.window_transform(win)
    with rasterio.open(folder/'gross_4m.tif') as ds:
        z[ds.read(1,window=win)!=0] = np.nan
    rows = []
    for k in [1,2,3,5]:
        vals = []
        for u in range(k):
            for v in range(k):
                m = 75//k
                a = z[u:u+m*k,v:v+m*k].reshape(m,k,m,k).mean((1,3))
                col,row = (~t)*(x+D*sites[:,0],y+D*sites[:,1])
                h = map_coordinates(a,[(row-u)/k-.5,(col-v)/k-.5],order=1)
                if np.isfinite(h).all():
                    vals.append(weights@h/D)
        assert len(vals)==k*k
        rows.append([4*k,D/(4*k),len(vals),min(vals),np.median(vals),max(vals)])
    return rows


def write(name,header,rows):
    with (out/name).open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(rows)


if __name__=='__main__':
    rng = np.random.default_rng(20261213)
    phases = rng.uniform(-.5,.5,(64,2))
    theta = rng.uniform(0,2*np.pi,len(phases))
    directions = np.c_[np.cos(theta),np.sin(theta)]
    rows = []
    for D in [60,100,160,240]:
        for g in [4,8,12,20]:
            for shift in [0,4.3,16.4]:
                for L in [0,1564.38]:
                    for power in [2,4]:
                        b,v = np.array([model(D/g,shift/D,L/D,power,p,q)
                                        for p,q in zip(phases,directions)]).T
                        for ratio in [.05,.10,.15]:
                            rows.append([D,g,ratio,shift,L,power,D/g,*summary(b,v*(2.609/(D*ratio))**2)])
    write('scenarios.csv','D_m,grid_m,true_d_D,offset_m,L_m,power,pixels,bias_rel,rmse_rel,p_within10',rows)
    real = real_case()
    write('C02.csv','grid_m,pixels,phases,min,median,max',real)
    print(real)
    print([r for r in rows if r[0]==100 and r[2]==.1 and r[3]==0 and r[4]>0 and r[5]==2])
    # Independent draws of noisy grid nodes on a diameter outside the table.
    n = 128/8
    nodes,a = kernel(n,phases[0],np.zeros(2))
    cov = np.exp(-cdist(nodes,nodes)*128/1564.38)
    draws = (a@np.linalg.cholesky(cov))@rng.normal(size=(len(a),20000))
    observed = draws.std()
    predicted = np.sqrt(a@cov@a)
    assert abs(observed/predicted-1)<.03
    print('SD check',observed,predicted)
    checks = []
    for g in [4,8,12,20]:
        estimates, hits = [], []
        for phase in rng.uniform(-.5,.5,(32,2)):
            n = 128/g
            b,var = model(n,0,1564.38/128,2,phase,np.zeros(2))
            nodes,a = kernel(n,phase,np.zeros(2))
            cov = np.exp(-cdist(nodes,nodes)*128/1564.38)
            scale = 2.609/12.8
            estimates.append(summary(np.array([b]),np.array([var*scale**2]))[-1])
            # Finer independent area quadrature plus explicit pixel noise.
            q = (np.arange(12)+.5)/12-.5
            rr = 2*np.linalg.norm(nodes[:,None]+np.array(np.meshgrid(q,q)).reshape(2,-1).T/n,axis=2)
            height = np.where(rr<=1,rr**2,.85+.15*np.exp(-4*(rr-1))).mean(axis=1)
            noise = np.linalg.cholesky(cov)@rng.normal(size=(len(a),500))
            hits.append(np.mean(abs(a@(height[:,None]+scale*noise)-1)<=.1))
        checks.append([g,np.mean(estimates),np.mean(hits)])
    write('check128.csv','grid_m,analytic,simulation',checks)
    print(checks)

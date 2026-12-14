"""Conditional, synthetic crater recovery with per-draw rim measurement."""
from pathlib import Path
import csv
import numpy as np
from scipy.fft import rfft2, irfft2, next_fast_len
from scipy.ndimage import map_coordinates
from scipy.stats import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path('outputs/geometry/crater_joint')
out.mkdir(parents=True,exist_ok=True)
angles = np.arange(36)*np.pi/18
unit = np.stack([np.sin(angles),np.cos(angles)],axis=-1)
diameters = [60,80,100,120,160,200,240,320,400,480,640]
grids = [4,8,12,20]


def noise(n,g,count,rng,L=1564.38,sigma=2.609):
    # Compact covariance plus random plane reproduces exponential increments.
    m = next_fast_len(int(np.ceil(np.sqrt(2)*n)))
    x = np.minimum(np.arange(2*m),2*m-np.arange(2*m))/m
    r = np.hypot(x[:,None],x)
    a = m*g/L
    k = a*np.exp(-a)
    cov = np.where(r<1,np.exp(-a*r)-np.exp(-a)+k*(r*r-1)/2,0.)
    power = rfft2(cov).real
    assert power.min()>-1e-8, power.min()
    field = irfft2(rfft2(rng.normal(size=(count,2*m,2*m)))*np.sqrt(np.maximum(power,0)))[:,:n,:n]
    slope = rng.normal(size=(2,count,1,1))*np.sqrt(k)
    return sigma*(field+slope[0]*x[:n,None]+slope[1]*x[None,:n])


def measure(z,center,r0):
    count = len(z)
    ix = np.arange(count)[:,None]
    def at(pos):
        return map_coordinates(z,[np.broadcast_to(ix,pos.shape[:-1]),pos[...,0],pos[...,1]],order=1,cval=np.nan)
    valid = np.ones(count,bool)
    steps = np.linspace(.55,1.45,37)
    for _ in range(3):
        rays = center[:,None,None,:]+unit[None,:,None,:]*steps[None,None,:,None]*r0[:,None,None,None]
        h = at(rays.reshape(count,-1,2)).reshape(count,36,-1)
        peak = h.argmax(axis=2)
        valid &= np.isfinite(h).all((1,2)) & (((peak==0)|(peak==36)).sum(axis=1)<=9)
        radius = steps[peak]*r0[:,None]
        # First harmonic estimates centre displacement, with clipped outliers.
        med = np.median(radius,axis=1,keepdims=True)
        center = center+np.clip(radius-med,-.25*med,.25*med)@unit/18
    r = np.median(np.linalg.norm(radius[...,None]*unit-(center[:,None,:]-rays[:,:,0,:]+unit*.55*r0[:,None,None]),axis=2),axis=1)
    rim = at(center[:,None,:]+unit*r[:,None,None])
    depth = rim.mean(axis=1)-at(center[:,None,:])[:,0]
    return 2*r,depth,valid & np.isfinite(depth) & (depth>0)


def trial(D,g,ratio,power,offset,seed,N=400):
    rng = np.random.default_rng(seed)
    n = 2*int(np.ceil((1.12*D+offset)/g))+5
    stats = []
    for start in range(0,N,16):
        k = min(16,N-start)
        center = (n-1)/2+rng.uniform(-.5,.5,(k,2))
        y = np.arange(n)[None,:,None]-center[:,0,None,None]
        x = np.arange(n)[None,None,:]-center[:,1,None,None]
        z = np.zeros((k,n,n))
        for a in (-.375,-.125,.125,.375):
            for b in (-.375,-.125,.125,.375):
                r = np.hypot(y+a,x+b)*(2*g/D)
                z += np.where(r<=1,r**power-1,.15*np.expm1(-4*(r-1)))*(D*ratio/16)
        z += noise(n,g,k,rng)
        theta = rng.uniform(0,2*np.pi,k)
        guess = center+offset/g*np.c_[np.sin(theta),np.cos(theta)]
        r0 = D/(2*g)*rng.uniform(.85,1.15,k)
        diameter,depth,ok = measure(z,guess,r0)
        stats.append(np.c_[diameter*g/D-1,depth/(D*ratio)-1,depth/(diameter*g*ratio)-1,ok])
    data = np.vstack(stats)
    ok = data[:,3]>0
    good = abs(data[:,:3])<=.10
    passed = ok & good[:,2]
    both = passed & good[:,0] & good[:,1]
    p = passed.mean()
    q = norm.ppf(.975)
    lower = (p+q*q/(2*N)-q*np.sqrt(p*(1-p)/N+q*q/(4*N*N)))/(1+q*q/N)
    return [D,g,ratio,power,offset,N,int(ok.sum()),p,lower,both.mean(),*np.median(data[ok,:3],axis=0)]


if __name__=='__main__':
    rows = []
    for j,(ratio,power,offset) in enumerate([(.1,2,0),(.1,2,4.3),(.1,4,0),(.05,2,0)]):
        for g in grids:
            for D in diameters:
                rows.append(trial(D,g,ratio,power,offset,20261213+10000*g+D))
            print(j,g,flush=True)
    with (out/'results.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('D_m,g_m,ratio,power,offset_m,N,valid,p_ratio,wilson_low,p_all,median_D_error,median_depth_error,median_ratio_error'.split(','))
        w.writerows(rows)
    fig,axes = plt.subplots(2,2,figsize=(13,6),layout='constrained')
    for ax,block in zip(axes.flat,np.array(rows).reshape(4,4,len(diameters),-1)):
        ratio,power,offset = block[0,0,2:5]
        im = ax.imshow(block[:,:,7],aspect='auto',cmap='viridis',vmin=0,vmax=1)
        for i,line in enumerate(block):
            for k,row in enumerate(line):
                ax.text(k,i,f'{row[7]*100:.1f}'+('*' if row[8]>=.9 else ''),ha='center',va='center',
                        color='white' if row[7]<.52 else 'black',fontsize=8)
        ax.set(xticks=range(len(diameters)),xticklabels=diameters,yticks=range(4),yticklabels=grids,
               xlabel='Diameter (m)',ylabel='Grid (m)',title=f'd/D={ratio:g}   p={power:g}   offset={offset:g} m')
    fig.suptitle('Synthetic recovery | P(relative d/D error within 10%) in % | * Wilson lower bound >= 90%')
    fig.savefig(out/'recovery.png',dpi=150)

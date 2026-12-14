"""South C ortho footprint: terrain candidates, image audit, conditional depth intervals."""
from pathlib import Path
import csv
import numpy as np
import rasterio
from scipy.ndimage import map_coordinates, gaussian_filter, maximum_filter
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

root = Path('outputs/geometry')
out = root/'nac_crater_pilot'
out.mkdir(exist_ok=True)
src = Path('outputs/formal_abc_20261203/safety.P9e6PS/results/C')
with rasterio.open(root/'trn_c_ortho_directionfix_20261208/left_C_1m.tif') as ds:
    image = ds.read(1,masked=True).filled(np.nan)
    it = ds.transform
with rasterio.open(src/'dem_4m.tif') as ds:
    window = ds.window(*rasterio.transform.array_bounds(*image.shape,it)).round_offsets().round_lengths()
    t = ds.window_transform(window)
    z = ds.read(1,window=window).astype(float)
    with rasterio.open(src/'gross_4m.tif') as mask:
        assert mask.transform == ds.transform and mask.crs == ds.crs
        z[mask.read(1,window=window)!=0] = np.nan

angle = np.arange(36)*np.pi/18
unit = np.column_stack((np.cos(angle),np.sin(angle)))


def rays(center,r):
    d = np.arange(0,1.65*r,1.)
    xy = center+unit[:,None,:]*d[None,:,None]
    return d,xy,map_coordinates(z,xy.transpose(2,0,1),order=1)


def fit(center,r):
    original = center.copy()
    for _ in range(3):
        d,xy,h = rays(center,r)
        if not np.isfinite(h).all():
            return
        ring = d>=1.3*r
        a = np.column_stack(((xy[:,ring]-center).reshape(-1,2),np.ones(36*ring.sum())))
        plane = np.linalg.lstsq(a,h[:,ring].ravel(),rcond=None)[0]
        v = h-(xy-center)@plane[:2]
        band = np.flatnonzero((d>=.65*r)&(d<=1.3*r))
        idx = band[v[:,band].argmax(axis=1)]
        points = xy[np.arange(36),idx]
        sol = least_squares(lambda p:np.linalg.norm(points-p[:2],axis=1)-p[2],
                            [*center,r],loss='soft_l1')
        if not sol.success or not 5<=sol.x[2]<=30 or np.linalg.norm(sol.x[:2]-original)>r*.6:
            return
        center,r = sol.x[:2],sol.x[2]
    d,xy,h = rays(center,r)
    if not np.isfinite(h).all():
        return
    v = h-(xy-center)@plane[:2]
    rim = (d>=.8*r)&(d<=1.2*r)
    floor = d<=.25*r
    depth = np.median(v[:,rim],axis=1)-np.median(v[:,floor],axis=1)
    error = np.median(abs(sol.fun))/r
    if error>.16 or (depth>1).sum()<30 or np.median(depth)<2:
        return
    slope = np.degrees(np.arctan(np.abs(np.diff(v[:,(d>=.25*r)&(d<=r)],axis=1))/4))
    return center,r,np.median(depth),error,np.percentile(slope,90),xy,v,rim,floor


filled = np.nan_to_num(z,nan=np.nanmedian(z))
seeds = []
for r in (6,9,14,21,27):
    score = gaussian_filter(filled,r*.72)-gaussian_filter(filled,r*.2)
    for p in np.argwhere((score==maximum_filter(score,r+1))&(score>1)):
        seeds.append((score[tuple(p)]/r,p,r))
kept = []
for _,p,r in sorted(seeds,key=lambda e:-e[0]):
    result = fit(p,r)
    if result is None:
        continue
    center,r,depth,err,slope,*_ = result
    if any(np.linalg.norm(center-k[0])<max(r,k[1]) for k in kept):
        continue
    x,y = t*(center[1]+.5,center[0]+.5)
    col,row = (~it)*(x,y)
    a,b = int(row),int(col)
    n = int(6*r)
    if min(a,b, image.shape[0]-a,image.shape[1]-b)<n or not np.isfinite(image[a-n:a+n,b-n:b+n]).all():
        continue
    kept.append(result)
print('seeds, candidates',len(seeds),len(kept),flush=True)
if not kept:
    raise RuntimeError('no candidates')
fig,axes = plt.subplots(int(np.ceil(len(kept)/4)),4,figsize=(12,3*np.ceil(len(kept)/4)),squeeze=False)
for ax in axes.flat:
    ax.axis('off')
for i,(ax,(center,r,depth,*_)) in enumerate(zip(axes.flat,kept),1):
    x,y = t*(center[1]+.5,center[0]+.5)
    col,row = (~it)*(x,y)
    n = int(6*r)
    a,b = int(row),int(col)
    crop = image[a-n:a+n,b-n:b+n]
    ax.imshow(crop,cmap='gray',vmin=np.percentile(crop,1),vmax=np.percentile(crop,99))
    ax.add_patch(Circle((col-b+n-.5,row-a+n-.5),4*r,fill=False,color='cyan',lw=.85))
    ax.set_title(f'C{i:02}   D={8*r:.0f} m   d={depth:.1f} m')
fig.tight_layout()
fig.savefig(out/'audit.png',dpi=100)
plt.close(fig)
with (out/'candidates.csv').open('w',newline='') as f:
    writer = csv.writer(f,lineterminator='\n')
    writer.writerow('id,x_m,y_m,D_m,depth_m,d_D,radial_slope_p90_deg,relative_circle_mad'.split(','))
    for i,(center,r,depth,err,slope,*_) in enumerate(kept,1):
        writer.writerow([f'C{i:02}',*(t*(center[1]+.5,center[0]+.5)),8*r,depth,depth/(8*r),slope,err])

# Visual selection by location, not by rank. Sample every metre on the 4 m surface.
from scipy.spatial.distance import cdist
import json
center = kept[1][0].copy()
assert np.linalg.norm(np.array(t*(center[1]+.5,center[0]+.5))-[422,282582])<2
d = np.arange(0,81.)
for _ in range(4):
    xy = center+unit[:,None,:]*d[None,:,None]/4
    h = map_coordinates(z,xy.transpose(2,0,1),order=1)
    ring = d>=64
    design = np.column_stack(((xy[:,ring]-center).reshape(-1,2),np.ones(36*ring.sum())))
    plane = np.linalg.lstsq(design,h[:,ring].ravel(),rcond=None)[0]
    v = h-(xy-center)@plane[:2]
    idx = 28+np.argmax(v[:,28:61],axis=1)
    pts = xy[np.arange(36),idx]
    fit_circle = least_squares(lambda p: np.linalg.norm(pts-p[:2],axis=1)-p[2],
                               [*center,11],loss='soft_l1')
    center = fit_circle.x[:2]
radius = fit_circle.x[2]*4
xy = center+unit[:,None,:]*d[None,:,None]/4
grid = np.indices((43,43)).reshape(2,-1).T
origin = np.rint(center).astype(int)-21
coords = (xy-origin).transpose(2,0,1)
tile = z[origin[0]:origin[0]+43,origin[1]:origin[1]+43]
assert np.isfinite(tile).all()
design = np.column_stack(((xy[:,ring]-center).reshape(-1,2),np.ones(36*ring.sum())))
pinv = np.linalg.pinv(design)


def measure(tile):
    h = map_coordinates(tile,coords,order=1)
    trend = pinv@h[:,ring].ravel()
    v = h-(xy-center)@trend[:2]-trend[2]
    rim = (d>=.8*radius)&(d<=1.2*radius)
    depth = np.median(np.median(v[:,rim],axis=1)-np.median(v[:,d<=radius*.25],axis=1))
    wall = v[:,(d>=radius*.25)&(d<=radius)]
    slope = np.percentile(np.degrees(np.arctan(abs(wall[:,4:]-wall[:,:-4])/4)),90)
    return v,[depth,depth/(2*radius),slope]


profile,stats = measure(tile)
assert np.allclose(measure(tile+100)[1],stats)
noise = np.linalg.cholesky(np.exp(-4*cdist(grid,grid)/1564.37848))@np.random.default_rng(20261213).normal(size=(len(grid),500))
samples = np.array([measure(tile+2.60889*n.reshape(tile.shape))[1] for n in noise.T])
result = dict(center_xy=t*(center[1]+.5,center[0]+.5),diameter_m=2*radius,
              rim_search_edge_count=int(np.isin(idx,[28,60]).sum()),
              fields=['depth_m','d_D','radial_slope_p90_deg'],estimate=stats,
              conditional_p025_p975=np.percentile(samples,[2.5,97.5],axis=0).tolist())
print(result)
(out/'C02.json').write_text(json.dumps(result,indent=2,allow_nan=False))
np.savetxt(out/'C02_profiles.csv',np.column_stack([d,profile.T]),delimiter=',',
           header='distance_m,'+','.join(f'az_{i*10}' for i in range(36)),comments='')
fig,(ax,bx) = plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
col,row = (~it)*result['center_xy']
a,b = int(row),int(col)
crop = image[a-80:a+80,b-80:b+80]
ax.imshow(crop,cmap='gray',vmin=np.percentile(crop,1),vmax=np.percentile(crop,99))
ax.add_patch(Circle((col-b+79.5,row-a+79.5),radius,fill=False,color='cyan'))
ax.set_title('C02 | NAC 160 m window')
ax.axis('off')
bx.plot(d,profile.T,color='steelblue',alpha=.16)
bx.plot(d,np.median(profile,axis=0),color='navy',label='Median of 36 rays')
bx.axvline(radius,ls='--',color='darkorange',label='Fitted radius')
bx.set(xlabel='Distance from centre (m)',ylabel='Detrended height (m)',title='C DEM | 4 m grid')
bx.legend()
fig.savefig(out/'C02.png',dpi=150)

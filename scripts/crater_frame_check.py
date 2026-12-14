"""Compare fixed and co-moving B profiles against the same C radial samples."""
import csv
import json
import numpy as np
from scipy.ndimage import map_coordinates
import compare_crater_morphology_abc as m


def shift(x, y, z, matrix):
    r = m.RADIUS_M
    lon = x/r + np.deg2rad(m.CENTRAL_MERIDIAN_DEG)
    lat = y/r
    xyz = (r+z)*np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])
    a, b, c = matrix[:3, :3] @ xyz + matrix[:3, 3:4]
    delta = np.arctan2(b, a) - np.deg2rad(m.CENTRAL_MERIDIAN_DEG)
    return (r*np.arctan2(np.sin(delta), np.cos(delta)),
            r*np.arctan2(c, np.hypot(a, b)), np.hypot(np.hypot(a, b), c)-r)


def run():
    cfg = json.loads((m.ROOT/'configs/geometry_trn_c_ortho_directionfix_bootstrap.json').read_text())
    forward = np.loadtxt(m.ROOT/cfg['alignment_transform'])
    inverse = np.linalg.inv(forward)
    c, valid, grid = m._read_raster(m.ROOT/m.BRANCHES['C'])
    c = np.where(valid, c, np.nan)
    b = m.resample_branch(m.ROOT/m.BRANCHES['B'], grid)
    t = grid['transform']
    rows = []
    for crater in m.projected_catalogue():
        x, y = crater['easting_m'], crater['northing_m']
        i, j = m.rasterio.transform.rowcol(t, x, y)
        if not (0 <= i < len(c) and 0 <= j < c.shape[1] and valid[i, j]):
            continue
        radius = crater['diameter_m']/2
        for count in (8, 36):
            measures = []
            for az in np.arange(count)*360/count:
                d, h = m.sample_profile(c, t, x, y, radius, az, 4)
                _, fixed = m.sample_profile(b, t, x, y, radius, az, 4)
                cx = x+d*np.sin(np.deg2rad(az))
                cy = y+d*np.cos(np.deg2rad(az))
                bx, by, bz = shift(cx, cy, h, inverse)
                xx, yy, _ = shift(bx, by, bz, forward)
                ok = np.isfinite(h)
                np.testing.assert_allclose([xx[ok], yy[ok]], [cx[ok], cy[ok]], atol=1e-6, rtol=0)
                col, row = (~t)*(bx, by)
                z = map_coordinates(b, [row-.5, col-.5], order=1, cval=np.nan)
                _, _, moved = shift(bx, by, z, forward)
                common = np.isfinite(h+fixed+moved)
                stats = [m.profile_morphology(d, np.where(common, a, np.nan), radius, 4)
                         for a in (fixed, moved, h)]
                if all(stats):
                    measures.append([s['depth_m'] for s in stats])
            result = [crater['catalogue_row'], count, len(measures)]
            if len(measures) >= count//2:
                f, a, v = np.median(measures, axis=0)
                result.extend([f, a, v, v-f, v-a])
            else:
                result.extend(['']*5)
            rows.append(result)
    out = m.ROOT/'outputs/geometry/crater_frame_check'
    out.mkdir(exist_ok=True, parents=True)
    with (out/'depth.csv').open('w', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow('catalogue_row,rays,paired_rays,B_fixed_m,B_moved_m,C_m,C_minus_fixed_m,C_minus_moved_m'.split(','))
        writer.writerows(rows)
    print(rows)


if __name__ == '__main__':
    run()

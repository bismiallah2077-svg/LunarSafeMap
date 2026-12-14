"""Third-image registration using terrain-predicted brightness on S1 only."""
from pathlib import Path
import numpy as np
import rasterio
import cv2
from scipy.ndimage import gaussian_filter
import json

root = Path('outputs/geometry/sfs339')


def read(path):
    with rasterio.open(path) as src:
        return src.read(1,masked=True).astype(float).filled(np.nan)


def estimate(prefix='third'):
    def band(kind):
        z = read(root/f'{prefix}-M1412863252LE_cal-{kind}-intensity.tif')
        z = np.where(np.isfinite(z), z, np.nanmedian(z))
        return (gaussian_filter(z,3)-gaussian_filter(z,15)).astype('float32')
    sim, meas = band('sim'), band('meas')
    results = []
    for i in range(3):
        for j in range(3):
            r,c = 88+112*i,88+112*j
            score = cv2.matchTemplate(meas[r-72:r+184,c-72:c+184],
                                      sim[r:r+112,c:c+112],cv2.TM_CCOEFF_NORMED)
            y,x = np.unravel_index(score.argmax(),score.shape)
            results.append([int(x)-72,int(y)-72,float(score[y,x])])
    print(results)
    (root/('registration.json' if prefix=='third' else 'residual.json')).write_text(json.dumps(results,indent=2))


if __name__ == '__main__':
    estimate()

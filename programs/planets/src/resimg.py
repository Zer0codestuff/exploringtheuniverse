"""DR4 RESIDUAL_IMAGE: search for luminous companions within 1.4 arcsec. Images -> data/planets/img/<sid>.fits; results -> out/resimg.parquet
Contrast calibration: stars with a catalogued neighbour at 0.4 to 1.35 arcsec (peak flux in the image against the neighbour's G flux)."""
import sys, os, io, zipfile, numpy as np, pandas as pd, requests, time; sys.path.insert(0, '.')
from astropy.io import fits
D, O = 'data/planets/img/', 'programs/planets/out/'
def get(ids):
    ids = [int(i) for i in dict.fromkeys(ids)]; todo = [i for i in ids if not os.path.exists(D + f'{i}.fits')]
    from concurrent.futures import ThreadPoolExecutor
    def job(part):
        for a in range(3):
            try: r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(ID=','.join(map(str, part)), RETRIEVAL_TYPE='RESIDUAL_IMAGE', DATA_STRUCTURE='DATAMODEL_STANDARD', FORMAT='fits', RELEASE='Gaia DR4', USE_ZIP_ALWAYS='true'), timeout=400); z = zipfile.ZipFile(io.BytesIO(r.content)); break
            except Exception as ex: time.sleep(5 * 2 ** a)
        else: print('fail', part, flush=True); return
        for n in z.namelist():
            if n.endswith('.fits'): open(D + n.split('_')[-1].split('.')[0] + '.fits', 'wb').write(z.read(n))
        print('images', len(os.listdir(D)), len(todo), flush=True)
    with ThreadPoolExecutor(5) as P: list(P.map(job, [todo[k:k + 4] for k in range(0, len(todo), 4)]))
def load(s):
    h = fits.open(D + f'{s}.fits'); f, e = h[1].data.astype(float), h[2].data.astype(float); H = h[1].header; px = abs(H['CDELT1']) * 3.6e6; y, x = np.mgrid[:f.shape[0], :f.shape[1]]; return f, e, (x + 1 - H['CRPIX1']) * px, (y + 1 - H['CRPIX2']) * px, px
RB = [(60, 150), (150, 300), (300, 600), (600, 1000), (1000, 1450)]
def prof(s):
    f, e, dx, dy, px = load(s); r = np.hypot(dx, dy); o = dict(sid=s)
    for a, b in RB:
        k = (r >= a) & (r < b) & np.isfinite(f)
        if not k.any(): continue
        g = np.where(k, f, -np.inf); i = np.argmax(g); med = np.median(f[k]); o[f'pk{a}'] = f.flat[i] - med; o[f'pa{a}'] = np.degrees(np.arctan2(dx.flat[i], dy.flat[i])) % 360; o[f'r{a}'] = r.flat[i]; o[f'mad{a}'] = 1.4826 * np.median(abs(f[k] - med))
    return o

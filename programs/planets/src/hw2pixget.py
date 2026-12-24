"""raw windows (EPOCH_IMAGE) of 1655320150095987968 and of 200 single red dwarfs of the same brightness and colour -> cache; list data/planets/hwd/ref2.csv"""
import sys; sys.path.insert(0, '.'); import os, numpy as np, pandas as pd; from gdr4.tap import tap; from gdr4 import epochs; from concurrent.futures import ThreadPoolExecutor as TP; F = 'data/planets/hwd/ref2.csv'
Q = "select source_id, phot_g_mean_mag as g, phot_bp_mean_mag-phot_rp_mean_mag as c, ruwe, astrometric_matched_transits as n, ipd_frac_multi_peak as mp, ipd_gof_harmonic_amplitude as amp from gaiadr4.gaia_source where random_index between {a} and {b} and phot_g_mean_mag between 18.05 and 18.45 and phot_bp_mean_mag-phot_rp_mean_mag between 2.2 and 2.65 and ruwe between 0.93 and 1.07 and astrometric_matched_transits between 60 and 130"
def one(k):
    for _ in range(4):
        try: return tap(Q.format(a=k * 5000000, b=k * 5000000 + 4999999))
        except Exception as e: print(k, str(e)[:60], flush=True)
if not os.path.exists(F):
    d = pd.read_parquet('data/planets/hv/glow0.parquet').rename(columns={'phot_g_mean_mag': 'g'}); d['c'] = d.phot_bp_mean_mag - d.phot_rp_mean_mag; q = set(pd.read_parquet('data/planets/hv/rdsel.parquet').reset_index().iloc[:, 0]); d = d[d.g.between(18.05, 18.45) & d.c.between(2.2, 2.65) & d.ruwe.between(.93, 1.07) & ~d.source_id.isin(q)]; print(len(d), flush=True); d = d.sample(min(len(d), 220), random_state=1); d.to_csv(F, index=False)
d = pd.read_csv(F); import requests, zipfile, io, time; C = 'data/cache/epoch/EPOCH_IMAGE/'
def get(s):
    p = C + f'{s}.parquet'
    if os.path.exists(p): return 1
    for a in range(5):
        try: z = zipfile.ZipFile(io.BytesIO(requests.post('https://gea.esac.esa.int/data-server/data', data=dict(ID=str(s), RETRIEVAL_TYPE='EPOCH_IMAGE', DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='csv', RELEASE='Gaia DR4', USE_ZIP_ALWAYS='true'), timeout=400).content)); pd.read_csv(io.BytesIO(z.read(z.namelist()[0]))).to_parquet(p); return 1
        except Exception as e: err = repr(e)[:80]; time.sleep(3 * 2 ** a)
    print(s, err, flush=True); return 0
t0 = time.time(); n = 0
with TP(4) as p:
    for r in p.map(get, [1655320150095987968] + d.source_id.tolist()[:120]): n += r; print(n, f'{time.time() - t0:.0f}s', flush=True)
print('HW2PIXGET DONE')

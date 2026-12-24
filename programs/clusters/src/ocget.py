"""Round 11 data: every DR4 star with a radial velocity nearer than 625 pc (bulk GaiaSourceWithRv), stars without parallax kept apart.
Checkpoints: one shard per 60 files in data/clusters/r12/rv/. No counts per tail are looked at here."""
import sys, os, warnings, time; sys.path.insert(0, 'nodes/star-stream-gd1-calm-sideways'); warnings.filterwarnings('ignore'); import bulk, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
C = 'source_id astrometry_origin unreliable_astrometry ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error ruwe phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag radial_velocity_origin radial_velocity radial_velocity_error rv_nb_transits rv_invalid_reason has_systemic_rv grvs_mag'.split()
O = 'data/clusters/r12/rv/'; L = bulk.files('GaiaSourceWithRv/'); print(len(L), flush=True); t = time.time()
def get(z):
    d = bulk.table(*z, C); n = len(d); return n, d[(d.parallax > 1.6) | d.parallax.isna()]
for k in range(0, len(L), 60):
    o = f'{O}s{k:04d}.parquet'
    if os.path.exists(o): continue
    with ThreadPoolExecutor(10) as ex: R = list(ex.map(get, L[k:k + 60]))
    d = pd.concat([r[1] for r in R], ignore_index=True)
    for c in d.columns:
        if d[c].dtype == 'float64' and c not in ('ra', 'dec', 'parallax', 'pmra', 'pmdec'): d[c] = d[c].astype('float32')
    d.to_parquet(o + '.tmp'); os.rename(o + '.tmp', o); print(k, sum(r[0] for r in R), len(d), int(time.time() - t), flush=True)
print('done', flush=True)

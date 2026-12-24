"""Round 11: stars nearer than 400 pc without a speed (G < 16.5), from the bulk GaiaSource; and DR4 parallaxes (AllSourceAstrometry) of the stars with a speed but no parallax. ocget2.py nov | par"""
import sys, os, warnings, time; sys.path.insert(0, 'nodes/star-stream-gd1-calm-sideways'); warnings.filterwarnings('ignore'); import bulk, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
w = sys.argv[1]; O = 'data/clusters/r12/%s/' % w; os.makedirs(O, exist_ok=True); t = time.time()
if w == 'nov':
    P = 'GaiaSource/'; C = 'source_id ra dec parallax parallax_error pmra pmdec phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag radial_velocity'.split(); cut = lambda d: d[(d.phot_g_mean_mag < 16.5) & d.radial_velocity.isna() & ((d.parallax > 2.5) | d.parallax.isna())].drop(columns='radial_velocity')
else:
    import glob; P = 'All-source/AllSourceAstrometry/'; C = 'source_id ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error ruwe'.split(); I = np.sort(np.concatenate([(lambda d: d.source_id[d.parallax.isna()].values)(pd.read_parquet(f, columns=['source_id', 'parallax'])) for f in glob.glob('data/clusters/r12/rv/s*.parquet')])); print(len(I), 'stars without parallax', flush=True); cut = lambda d: d[(d.parallax > 1.6) & np.isin(d.source_id.values, I)]
L = [z for z in bulk.files(P) if 'region' in z[0]]
def get(z): d = bulk.table(*z, C); return len(d), cut(d)
for k in range(0, len(L), 40):
    o = f'{O}s{k:04d}.parquet'
    if os.path.exists(o): continue
    with ThreadPoolExecutor(4) as ex: R = list(ex.map(get, L[k:k + 40]))
    d = pd.concat([r[1] for r in R], ignore_index=True); d.to_parquet(o + '.tmp'); os.rename(o + '.tmp', o); print(k, sum(r[0] for r in R), len(d), int(time.time() - t), flush=True)
print('done', flush=True)

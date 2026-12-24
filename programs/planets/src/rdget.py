"""Raw epochs (bulk G < 16, DataLink fainter) and epoch velocities for the stars of data/planets/hv/rdlist.csv (source_id, phot_g_mean_mag, rv)"""
import sys, os, subprocess, pandas as pd; sys.path[:0] = ['.']; from gdr4 import epochs; L = pd.read_csv('data/planets/hv/rdlist.csv'); h = lambda s: os.path.exists(f'data/planets/raw/{s}.parquet') or os.path.exists(f'data/cache/epoch/EPOCH_ASTROMETRY/{s}.parquet')
b = L[(L.phot_g_mean_mag < 15.95) & ~L.source_id.map(h)]; b[['source_id']].to_csv('data/planets/hv/rdbulk.csv', index=False); print('bulk', len(b), flush=True)
if len(b): subprocess.run([sys.executable, 'programs/planets/src/cdn.py', 'data/planets/hv/rdbulk.csv', '2'])
f = [s for s in L.source_id if not h(s)]; print('datalink', len(f), flush=True)
for i in range(0, len(f), 4):
    try: epochs.fetch(f[i:i + 4], chunk=4); print(i, flush=True)
    except Exception as e: print('ERR', str(e)[:100], flush=True)
v = [s for s in L.source_id[L.rv > 0] if not os.path.exists(f'data/cache/epoch/EPOCH_PARAMETERS_RVS_SINGLE/{s}.parquet')]; print('velocities', len(v), flush=True)
for i in range(0, len(v), 5):
    try: epochs.fetch(v[i:i + 5], 'EPOCH_PARAMETERS_RVS_SINGLE', chunk=5); print(i, flush=True)
    except Exception as e: print('ERR', str(e)[:100], flush=True)
print('missing', sum(not h(s) for s in L.source_id)); print('RDGET DONE')

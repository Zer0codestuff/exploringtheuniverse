"""all GALEX sources of every survey within 3 arcmin (MAST) for HEAVY, LIGHT (and list_bin when present) -> data/planets/uv/mast.parquet; restartable"""
import requests, json, os, time, sys, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; D = 'data/planets/uv/'; f = D + 'mast.parquet'
S = pd.read_parquet(D + 'list.parquet'); S = S[S.grp.isin(['HEAVY', 'LIGHT'])]
if os.path.exists(D + 'list_bin.parquet'): S = pd.concat([S, pd.read_parquet(D + 'list_bin.parquet')])
S = S.reset_index(drop=True); t = 2008 - 2017.5; S['r0'] = S.ra + t * S.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(S.dec)); S['d0'] = S.dec + t * S.pmdec.fillna(0) / 3.6e6; K = ['objID', 'survey', 'ra', 'dec', 'fuv_mag', 'fuv_magerr', 'nuv_mag', 'nuv_magerr', 'fuv_exptime', 'nuv_exptime', 'fuv_artifact', 'nuv_artifact', 'fov_radius', 'photoextractid']
def go(r):
    q = dict(service='Mast.Galex.Catalog', params=dict(ra=float(r.r0), dec=float(r.d0), radius=.05), format='json', pagesize=3000, page=1)
    for k in range(6):
        try:
            j = requests.post('https://mast.stsci.edu/api/v0/invoke', data={'request': json.dumps(q)}, timeout=90).json()
            if j.get('status') == 'EXECUTING': time.sleep(4); continue
            if j.get('status') != 'COMPLETE': raise IOError(j.get('msg'))
            o = pd.DataFrame(j['data']).reindex(columns=K) if j['data'] else pd.DataFrame({c: [np.nan] for c in K}); o['survey'] = o.survey.astype(str)
            for c in K:
                if c != 'survey': o[c] = pd.to_numeric(o[c], errors='coerce').astype(float)
            o['source_id'] = r.source_id; o['sep'] = 3600 * np.hypot((o.ra - r.r0) * np.cos(np.radians(r.d0)), o.dec - r.d0); return o
        except Exception as e: err = str(e)[:80]; time.sleep(3 * 2 ** k)
    print('failed', r.source_id, flush=True)
old = [pd.read_parquet(f)] if os.path.exists(f) else []; done = set(old[0].source_id) if old else set(); J = [r for r in S.itertuples() if r.source_id not in done]; O = old; t0 = time.time()
with ThreadPoolExecutor(3) as p:
    for i, o in enumerate(p.map(go, J)):
        if o is not None: O.append(o)
        if i % 100 == 99: pd.concat(O).to_parquet(f); print(i + 1, 'of', len(J), f'{time.time() - t0:.0f}s', flush=True)
pd.concat(O).to_parquet(f); print('UVMAST DONE')

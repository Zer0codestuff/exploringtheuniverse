"""Goal J (LOG, frozen 24 Dec): GALEX sources around HEAVY, LIGHT and QUIET stars -> data/planets/uv/{list,galex}.parquet"""
import os, io, time, requests, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; from scipy.spatial import cKDTree; D = 'data/planets/uv/'; os.makedirs(D, exist_ok=True); N = 'nodes/light-test-dark-companions-dr4/'
g = pd.read_csv(N + 'gams_light.csv.gz', low_memory=False).rename(columns=dict(parallax_corrected='parallax')); q = pd.read_csv(N + 'quiet_light.csv.gz', low_memory=False); K = ['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'parallax', 'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag', 'azero_gspphot', 'b']
H = g[g.m2 >= .9].assign(grp='HEAVY'); L = g[g.m2.between(.5, .7) & (g.p_dark_A > .8)]; F = lambda d: np.column_stack([(d.phot_bp_mean_mag - d.phot_rp_mean_mag) / .05, d.phot_g_mean_mag / .3])
def match(P, n):
    P = P[np.isfinite(F(P)).all(1)].reset_index(drop=True); i = cKDTree(F(P)).query(F(H[np.isfinite(F(H)).all(1)]), k=400)[1]; used = []; s = set(); j = 0
    while len(used) < n and j < 400 * 5:
        for r in i:
            for c in r:
                if c not in s: s.add(c); used.append(c); break
            if len(used) >= n: break
        j += 1
    return P.iloc[used]
S = pd.concat([H, match(L, 500).assign(grp='LIGHT'), match(q[~q.source_id.isin(g.source_id)], 1000).assign(grp='QUIET')]); S = S[K + ['grp', 'm1', 'm2', 'eccentricity', 'period', 'p_dark_A', 'p_dark_B']].reset_index(drop=True); S.to_parquet(D + 'list.parquet'); print(S.grp.value_counts().to_dict(), S.groupby('grp')[['phot_g_mean_mag', 'parallax']].median(), flush=True)
t = 2008 - 2017.5; S['r0'] = S.ra + t * S.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(S.dec)); S['d0'] = S.dec + t * S.pmdec.fillna(0) / 3.6e6
def go(r):
    err = ''
    for k in range(6):
        try:
            x = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': 'II/335/galex_ais', '-c': f'{r.r0:.6f} {r.d0:+.6f}', '-c.rm': '3', '-out.max': '2000', '-out': 'RAJ2000,DEJ2000,NUVmag,e_NUVmag,FUVmag,e_FUVmag,Nafl,Fafl,r.fov'}, timeout=60); x.raise_for_status(); t = [y for y in x.text.split('\n') if y and y[0] != '#']
            if 'INFO' not in x.text: raise IOError('no header')
            o = pd.DataFrame([[pd.to_numeric(y.strip(), errors='coerce') for y in z.split('\t')] for z in t[3:]], columns=t[0].split('\t')) if len(t) > 3 else pd.DataFrame(dict(RAJ2000=[np.nan], DEJ2000=[np.nan])); o['source_id'] = r.source_id; o['sep'] = 3600 * np.hypot((o.RAJ2000 - r.r0) * np.cos(np.radians(r.d0)), o.DEJ2000 - r.d0); return o
        except Exception as e: err = str(e)[:80]; time.sleep(2 * 2 ** k)
    print('failed', r.source_id, err, flush=True)
O = []; t0 = time.time(); f = D + 'galex.parquet'; old = pd.read_parquet(f) if os.path.exists(f) else None; done = set(old.source_id) if old is not None else set(); J = [r for r in S.itertuples() if r.source_id not in done]
with ThreadPoolExecutor(3) as p:
    for i, o in enumerate(p.map(go, J)):
        if o is not None: O.append(o)
        if i % 100 == 99: pd.concat(([old] if old is not None else []) + O).to_parquet(f); print(i + 1, 'of', len(J), f'{time.time() - t0:.0f}s', flush=True)
pd.concat(([old] if old is not None else []) + O).to_parquet(f); print('UVGET DONE')

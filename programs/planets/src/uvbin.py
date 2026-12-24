"""BINARY control of Goal J: matched ordinary DR4 orbits -> data/planets/uv/list_bin.parquet, then GALEX with uvget's go() -> galex_bin.parquet"""
import sys; sys.path.insert(0, '.'); import re, os, time, requests, numpy as np, pandas as pd; from scipy.spatial import cKDTree; from concurrent.futures import ThreadPoolExecutor; from gdr4 import tap; D = 'data/planets/uv/'
fl = D + 'list_bin.parquet'
if not os.path.exists(fl):
    o = pd.read_parquet('data/planets/orb/orb.parquet', columns=['source_id', 'solution_type', 'period', 'eccentricity', 'parallax', 'pmra', 'pmdec', 'significance', 'ra', 'dec']); o = o[~o.solution_type.str.contains('Alternative|Poorly') & o.parallax.gt(.4) & o.period.between(30, 2000)].drop_duplicates('source_id'); print(len(o), o.solution_type.value_counts().to_dict(), flush=True)
    g = pd.read_csv('nodes/light-test-dark-companions-dr4/gams_light.csv.gz', low_memory=False); o = o[~o.source_id.isin(g.source_id)].sample(60000, random_state=1); L = np.array_split(o.source_id.values, 30)
    def ask(i):
        s = ','.join(map(str, i)); return tap.tap(f'select source_id, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, b from gaiadr4.gaia_source where source_id in ({s})').merge(tap.tap(f'select source_id, azero_gspphot, mh_gspphot from gaiadr4.ap_xp where source_id in ({s})'), on='source_id', how='left')
    with ThreadPoolExecutor(2) as p: x = pd.concat(list(p.map(ask, L)))
    x = o.merge(x, on='source_id'); print(len(x), x.notna().mean().round(2).to_dict(), flush=True); H = pd.read_parquet(D + 'list.parquet'); H = H[(H.grp == 'HEAVY') & (H.period > 30)].merge(g[['source_id', 'mh_gspphot']], on='source_id')
    F = lambda d: np.column_stack([(d.phot_bp_mean_mag - d.phot_rp_mean_mag) / .05, d.phot_g_mean_mag / .3, np.log(d.parallax) / .2, d.mh_gspphot.fillna(0).astype(float) / .3]); x = x[np.isfinite(F(x)).all(1)].reset_index(drop=True); H = H[np.isfinite(F(H)).all(1)]; dd, ii = cKDTree(F(x)).query(F(H), k=60); used = []; s = set()
    for j in range(3):
        for r, q in zip(ii, dd):
            for c, e in zip(r, q):
                if c not in s and e < 5: s.add(c); used.append(c); break
    S = x.iloc[used[:1200]].assign(grp='BINARY', m1=np.nan, m2=np.nan); S.to_parquet(fl); print(len(S), S[['phot_g_mean_mag', 'parallax']].median().to_dict(), H[['phot_g_mean_mag', 'parallax']].median().to_dict(), flush=True)
S = pd.read_parquet(fl).reset_index(drop=True); t = 2008 - 2017.5; S['r0'] = S.ra + t * S.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(S.dec)); S['d0'] = S.dec + t * S.pmdec.fillna(0) / 3.6e6
src = open('programs/planets/src/uvget.py').read(); a = src.index('def go(r):'); b = src.index('O = []; t0'); exec(src[a:b]); tail = src[b:].replace("'galex.parquet'", "'galex_bin.parquet'"); exec(tail)
